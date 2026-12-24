"""Ligand-receptor communication with LIANA+ on both diseases."""
from __future__ import annotations

import sys
from pathlib import Path

import liana as li
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger
from functions.paths import ensure_dirs, load_config, resolve

CONDITIONS = {
    "ICANS": ("ICANS", "IIH"),
    "AD": ("MCI/AD", "Healthy"),
}


def downsample(adata, label_col: str, n: int, seed: int):
    rng = np.random.default_rng(seed)
    keep = []
    for _, sub in adata.obs.groupby(label_col, observed=True):
        idx = sub.index.to_numpy()
        if len(idx) > n:
            idx = rng.choice(idx, size=n, replace=False)
        keep.extend(idx.tolist())
    return adata[keep].copy()


def run_liana(adata, cfg, logger, tag: str) -> pd.DataFrame:
    work = adata[adata.obs["shared_label"].isin(cfg["shared_labels"])].copy()
    work = downsample(
        work,
        "shared_label",
        cfg["thresholds"]["communication_downsample_per_label"],
        cfg["project"]["seed"],
    )
    counts = work.obs["shared_label"].value_counts()
    keep_labels = counts[counts >= cfg["thresholds"]["min_cells_communication"]].index
    work = work[work.obs["shared_label"].isin(keep_labels)].copy()
    logger.info("%s communication cells=%s labels=%s", tag, work.n_obs, list(keep_labels))
    li.mt.rank_aggregate(
        work,
        groupby="shared_label",
        resource_name="consensus",
        expr_prop=cfg["thresholds"]["min_pct_expressed"],
        use_raw=False,
        verbose=False,
        seed=cfg["project"]["seed"],
    )
    res = work.uns["liana_res"].copy()
    res["run"] = tag
    res["method"] = "rank_aggregate"
    try:
        li.mt.cellchat(
            work,
            groupby="shared_label",
            resource_name="consensus",
            expr_prop=cfg["thresholds"]["min_pct_expressed"],
            use_raw=False,
            verbose=False,
            n_perms=200,
            seed=cfg["project"]["seed"],
            key_added="liana_cellchat",
        )
        chat = work.uns["liana_cellchat"].copy()
        chat["run"] = tag
        chat["method"] = "cellchat"
        res = pd.concat([res, chat], ignore_index=True)
    except Exception as exc:
        logger.warning("%s LIANA CellChat scorer failed: %s", tag, exc)
    return res


def axis_rank(res: pd.DataFrame) -> pd.DataFrame:
    ligand_col = "ligand_complex" if "ligand_complex" in res.columns else "ligand"
    receptor_col = "receptor_complex" if "receptor_complex" in res.columns else "receptor"
    mag = "magnitude_rank" if "magnitude_rank" in res.columns else res.columns[-1]
    work = res.copy()
    work["pair"] = work[ligand_col].astype(str) + "-" + work[receptor_col].astype(str)
    focus = work[
        work["pair"].str.contains("CXCL16", case=False)
        | work["pair"].str.contains("CXCR6", case=False)
        | work["pair"].str.contains("IL16", case=False)
        | work["pair"].str.contains("CD40LG", case=False)
    ].copy()
    focus["rank_within_run"] = focus.groupby("run")[mag].rank(method="min")
    return focus.sort_values(["run", mag])


def expression_dotplot(adata, cfg, dataset: str) -> None:
    genes = [g for g in ["CXCL16", "CXCR6", "IL16", "CD4", "CD40LG"] if g in adata.var_names]
    if not genes:
        return
    fig = sc.pl.dotplot(
        adata[adata.obs["shared_label"].isin(cfg["shared_labels"])],
        genes,
        groupby="shared_label",
        standard_scale="var",
        show=False,
        return_fig=True,
    )
    out = resolve("figures", cfg) / f"dotplot_ligands_{dataset.lower()}"
    fig.savefig(f"{out}.png", dpi=cfg["figures"]["dpi"], bbox_inches="tight")
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    plt.close("all")


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("communication", resolve("logs", cfg) / "05_communication.log")
    processed = resolve("processed", cfg)
    tables = resolve("tables", cfg)

    frames = []
    for dataset, fname, conditions in [
        ("ICANS", "icans_annotated.h5ad", ["ICANS", "IIH"]),
        ("AD", "ad_annotated.h5ad", ["MCI/AD", "Healthy"]),
    ]:
        adata = sc.read_h5ad(processed / fname)
        expression_dotplot(adata, cfg, dataset)
        for cond in conditions:
            sub = adata[adata.obs["condition"] == cond].copy()
            if sub.n_obs < 50:
                logger.warning("%s %s has too few cells", dataset, cond)
                continue
            res = run_liana(sub, cfg, logger, tag=f"{dataset}_{cond}")
            frames.append(res)
            res.to_csv(tables / f"liana_{dataset}_{cond.replace('/', '_')}.csv", index=False)

    all_res = pd.concat(frames, ignore_index=True)
    all_res.to_csv(tables / "liana_all_runs.csv", index=False)
    rank_res = all_res[all_res["method"] == "rank_aggregate"].copy() if "method" in all_res.columns else all_res
    focus = axis_rank(rank_res)
    focus.to_csv(tables / "liana_focus_pairs.csv", index=False)
    if "method" in all_res.columns and (all_res["method"] == "cellchat").any():
        chat = all_res[all_res["method"] == "cellchat"].copy()
        ligand_col = "ligand_complex" if "ligand_complex" in chat.columns else "ligand"
        receptor_col = "receptor_complex" if "receptor_complex" in chat.columns else "receptor"
        chat["pair"] = chat[ligand_col].astype(str) + "-" + chat[receptor_col].astype(str)
        chat_focus = chat[
            chat["pair"].str.contains("CXCL16", case=False)
            | chat["pair"].str.contains("CXCR6", case=False)
            | chat["pair"].str.contains("IL16", case=False)
            | chat["pair"].str.contains("CD40LG", case=False)
        ].copy()
        chat_focus["rank_within_run"] = chat_focus.groupby("run")["lr_probs"].rank(ascending=False, method="min")
        chat_focus.to_csv(tables / "liana_cellchat_focus_pairs.csv", index=False)
        cx = chat_focus[chat_focus["pair"] == "CXCL16-CXCR6"]
        summary = (
            cx.groupby("run")
            .agg(best_lr_probs=("lr_probs", "max"), best_pval=("cellchat_pvals", "min"), n_pairs=("pair", "size"))
            .reset_index()
        )
        summary.to_csv(tables / "liana_cellchat_cxcl16_cxcr6.csv", index=False)

    # disease-specific incoming signals to T cells
    tcells = {"CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"}
    target_col = "target" if "target" in all_res.columns else None
    mag = "magnitude_rank" if "magnitude_rank" in all_res.columns else None
    if target_col and mag:
        incoming = all_res[all_res[target_col].isin(tcells)].copy()
        incoming.to_csv(tables / "liana_incoming_tcells.csv", index=False)
    logger.info("communication step complete")


if __name__ == "__main__":
    main()
