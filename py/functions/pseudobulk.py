from __future__ import annotations

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import sparse


def aggregate_counts(adata, group_cols: list[str], min_cells: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    counts = adata.layers["counts"] if "counts" in adata.layers else adata.X
    obs = adata.obs[group_cols].copy()
    obs["__cell__"] = np.arange(adata.n_obs)
    records = []
    mats = []
    for keys, sub in obs.groupby(group_cols, observed=True):
        if not isinstance(keys, tuple):
            keys = (keys,)
        if len(sub) < min_cells:
            continue
        idx = sub["__cell__"].to_numpy()
        block = counts[idx]
        summed = np.asarray(block.sum(axis=0)).ravel() if sparse.issparse(block) else np.asarray(block).sum(axis=0)
        mats.append(summed)
        rec = {col: key for col, key in zip(group_cols, keys)}
        rec["n_cells"] = len(sub)
        rec["sample_key"] = "|".join(map(str, keys))
        records.append(rec)
    meta = pd.DataFrame(records)
    if meta.empty:
        return pd.DataFrame(), meta
    mat = pd.DataFrame(np.vstack(mats), index=meta["sample_key"], columns=adata.var_names)
    return mat, meta.set_index("sample_key")


def run_deseq(
    counts: pd.DataFrame,
    meta: pd.DataFrame,
    design_factors: list[str],
    contrast: tuple[str, str, str],
    continuous: list[str] | None = None,
) -> pd.DataFrame:
    continuous = continuous or []
    keep_genes = (counts > 0).sum(axis=0) >= 2
    counts = counts.loc[:, keep_genes]
    meta = meta.loc[counts.index].copy()
    for col in design_factors:
        if col not in continuous:
            meta[col] = meta[col].astype(str)
    for col in continuous:
        values = pd.to_numeric(meta[col], errors="coerce")
        sd = float(values.std(ddof=0))
        if sd > 0:
            meta[col] = (values - float(values.mean())) / sd
        else:
            meta[col] = 0.0
    dds = DeseqDataSet(
        counts=counts.round().astype(int),
        metadata=meta,
        design_factors=design_factors,
        continuous_factors=continuous or None,
        refit_cooks=True,
        quiet=True,
    )
    dds.deseq2()
    stat = DeseqStats(dds, contrast=list(contrast), quiet=True)
    stat.summary()
    res = stat.results_df.reset_index().rename(columns={"index": "gene"})
    if "gene" not in res.columns:
        res = res.rename(columns={res.columns[0]: "gene"})
    return res


def patient_level_module_score(adata, genes: list[str], patient_col: str = "patient_id") -> pd.DataFrame:
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return pd.DataFrame()
    values = adata[:, present].X
    arr = np.asarray(values.todense()) if sparse.issparse(values) else np.asarray(values)
    score = arr.mean(axis=1)
    tmp = adata.obs[[patient_col, "condition"]].copy()
    tmp["score"] = score
    return tmp.groupby([patient_col, "condition"], observed=True)["score"].mean().reset_index()
