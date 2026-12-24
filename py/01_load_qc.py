"""Load processed matrices, attach metadata, apply light QC, write AnnData."""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.genes import find_car_feature
from functions.io_utils import read_csv_maybe_gz, setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

SAMPLE_MAP = {
    "GSM8314112_IIH_pool1.h5": {"sample_id": "IIH_pool1", "timepoint": "control"},
    "GSM8314113_IIH_pool2.h5": {"sample_id": "IIH4", "patient_id": "IIH4", "condition": "IIH", "timepoint": "control"},
    "GSM8314114_ICANS1-1.h5": {"sample_id": "ICANS1-1", "patient_id": "ICANS1", "condition": "pre-ICANS", "timepoint": "pre"},
    "GSM8314115_ICANS1-2.h5": {"sample_id": "ICANS1-2", "patient_id": "ICANS1", "condition": "ICANS", "timepoint": "onset"},
    "GSM8314116_ICANS1-3.h5": {"sample_id": "ICANS1-3", "patient_id": "ICANS1", "condition": "post-ICANS", "timepoint": "remission"},
    "GSM8314117_ICANS2.h5": {"sample_id": "ICANS2", "patient_id": "ICANS2", "condition": "ICANS", "timepoint": "onset"},
    "GSM8314118_ICANS3.h5": {"sample_id": "ICANS3", "patient_id": "ICANS3", "condition": "ICANS", "timepoint": "onset"},
    "GSM8314119_ICANS4.h5": {"sample_id": "ICANS4", "patient_id": "ICANS4", "condition": "ICANS", "timepoint": "onset"},
    "GSM8314120_ICANS5.h5": {"sample_id": "ICANS5", "patient_id": "ICANS5", "condition": "ICANS", "timepoint": "onset"},
}


def _decode(values) -> list[str]:
    out = []
    for value in values:
        out.append(value.decode() if isinstance(value, (bytes, np.bytes_)) else str(value))
    return out


def _read_molecule_info_h5(path: Path) -> ad.AnnData:
    with h5py.File(path, "r") as handle:
        barcodes = _decode(handle["barcodes"][:])
        names = _decode(handle["features"]["name"][:])
        ids = _decode(handle["features"]["id"][:])
        pass_idx = handle["barcode_info"]["pass_filter"][:, 0].astype(int)
        barcode_idx = handle["barcode_idx"][:].astype(int)
        feature_idx = handle["feature_idx"][:].astype(int)
    keep = np.zeros(len(barcodes), dtype=bool)
    keep[pass_idx] = True
    mask = keep[barcode_idx]
    barcode_idx = barcode_idx[mask]
    feature_idx = feature_idx[mask]
    remap = -np.ones(len(barcodes), dtype=int)
    remap[pass_idx] = np.arange(len(pass_idx))
    rows = remap[barcode_idx]
    cols = feature_idx
    data = np.ones(len(rows), dtype=np.float32)
    matrix = sparse.coo_matrix((data, (rows, cols)), shape=(len(pass_idx), len(names))).tocsr()
    obs_names = [f"{barcodes[i]}-1" for i in pass_idx]
    adata = ad.AnnData(X=matrix, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame({"gene_ids": ids}, index=names))
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return adata


def _read_10x_h5(path: Path) -> ad.AnnData:
    with h5py.File(path, "r") as handle:
        keys = set(handle.keys())
    if "matrix" in keys:
        adata = sc.read_10x_h5(path)
        adata.var_names_make_unique()
        adata.obs_names_make_unique()
        return adata
    if {"barcodes", "features", "barcode_idx", "feature_idx"}.issubset(keys):
        return _read_molecule_info_h5(path)
    raise RuntimeError(f"Unrecognised h5 layout: {path}")


def _parse_pool_map(path: Path) -> pd.DataFrame:
    df = read_csv_maybe_gz(path, sep=None, engine="python")
    if df.shape[1] == 1:
        split = df.iloc[:, 0].astype(str).str.split("\t", expand=True)
        split.columns = ["cell", "donor_id"]
        return split
    cols = [c.lower() for c in df.columns]
    df.columns = cols
    cell_col = "cell" if "cell" in df.columns else df.columns[0]
    donor_col = "donor_id" if "donor_id" in df.columns else df.columns[1]
    return df.rename(columns={cell_col: "cell", donor_col: "donor_id"})[["cell", "donor_id"]]


def load_icans(cfg: dict, logger) -> ad.AnnData:
    raw = resolve("raw_icans", cfg)
    meta = read_csv_maybe_gz(raw / "GSE269379_metadata.csv.gz")
    meta = meta.rename(columns={meta.columns[0]: "barcode"})
    meta["barcode"] = meta["barcode"].astype(str)
    pool1 = _parse_pool_map(raw / "GSE269379_IIH_pool1_sample_ID.csv.gz")
    pool2_path = raw / "GSE269379_IIH_pool2_sample_ID.csv.gz"
    pool2 = _parse_pool_map(pool2_path) if pool2_path.exists() else pd.DataFrame(columns=["cell", "donor_id"])

    pieces = []
    for fname, info in SAMPLE_MAP.items():
        path = raw / fname
        if not path.exists():
            raise FileNotFoundError(path)
        adata = _read_10x_h5(path)
        adata.obs["sample_file"] = fname
        for key, value in info.items():
            adata.obs[key] = value
        if fname.endswith("IIH_pool1.h5"):
            mapper = dict(zip(pool1["cell"].astype(str), pool1["donor_id"].astype(str)))
            # barcodes in h5 may or may not include the -1 suffix
            mapped = []
            for bc in adata.obs_names.astype(str):
                mapped.append(mapper.get(bc) or mapper.get(bc.replace("-1", "")) or mapper.get(bc + "-1"))
            adata.obs["patient_id"] = mapped
            adata.obs["condition"] = "IIH"
            adata.obs["sample_id"] = adata.obs["patient_id"]
        pieces.append(adata)
        logger.info("loaded %s cells=%s genes=%s", fname, adata.n_obs, adata.n_vars)

    icans = ad.concat(pieces, join="outer", merge="same", index_unique="-")
    icans.obs_names_make_unique()
    icans.var_names_make_unique()

    # Author metadata barcodes look like ICANS1_AAGGAGCTCCGTCATC-1
    meta = meta.set_index("barcode")
    joined = []
    for obs_name, sample_file, patient_id in zip(
        icans.obs_names.astype(str),
        icans.obs["sample_file"].astype(str),
        icans.obs.get("patient_id", pd.Series(index=icans.obs_names, dtype=object)).astype(str),
    ):
        core = obs_name.split("-")[0] if obs_name.count("-") else obs_name
        candidates = [
            obs_name,
            f"{patient_id}_{obs_name}",
            f"{patient_id}_{core}-1",
            f"{patient_id}_{core}",
        ]
        hit = next((c for c in candidates if c in meta.index), None)
        joined.append(hit)
    icans.obs["author_barcode"] = joined
    matched = icans.obs["author_barcode"].notna()
    logger.info("author metadata matched %s / %s cells", int(matched.sum()), icans.n_obs)
    if matched.sum() == 0:
        raise RuntimeError("Could not match ICANS barcodes to author metadata")

    icans = icans[matched].copy()
    author = meta.loc[icans.obs["author_barcode"].values]
    icans.obs["author_cell_type"] = author["cell_type"].values
    icans.obs["author_cxcr6"] = author["CXCR6"].values
    icans.obs["author_car"] = author["CAR"].values
    icans.obs["author_disease"] = author["disease"].values
    icans.obs["patient_id"] = author["donor_id"].values
    icans.obs["sample_id"] = icans.obs["patient_id"].astype(str)
    icans.obs["dataset"] = "ICANS"
    icans.obs["disease_group"] = np.where(icans.obs["condition"].eq("IIH"), "IIH", icans.obs["condition"])
    return icans


def _ad_sample_table(soft_path: Path) -> pd.DataFrame:
    with gzip.open(soft_path, "rt", encoding="utf-8", errors="replace") as handle:
        text = handle.read()
    rows = []
    for block in text.split("^SAMPLE = ")[1:]:
        row = {"gsm": block.splitlines()[0].strip()}
        for line in block.splitlines():
            if line.startswith("!Sample_title"):
                row["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_description"):
                row["sample_id"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1"):
                val = line.split("=", 1)[1].strip()
                if ":" in val:
                    key, value = val.split(":", 1)
                    row[key.strip().lower()] = value.strip()
        rows.append(row)
    df = pd.DataFrame(rows)
    df["age"] = pd.to_numeric(df["age"], errors="coerce")
    df["condition"] = np.where(df["diagnosis"].eq("MCI/AD"), "MCI/AD", "Healthy")
    df["patient_id"] = df["sample_id"]
    return df


def load_ad(cfg: dict, logger) -> ad.AnnData:
    raw = resolve("raw_ad", cfg)
    counts_path = raw / "GSE200164_counts.csv.gz"
    samples = _ad_sample_table(raw / "GSE200164_family.soft.gz")
    samples.to_csv(resolve("tables", cfg) / "ad_sample_metadata.csv", index=False)

    logger.info("streaming AD counts from %s", counts_path)
    with gzip.open(counts_path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split(",")
    logger.info("AD header fields=%s first=%s", len(header), header[:8])

    # Detect layout: genes x cells or cells x genes, with optional metadata columns.
    # Piehl deposit is typically genes as rows, cells as columns, sometimes with leading metadata.
    preview = pd.read_csv(counts_path, nrows=5)
    logger.info("AD preview columns: %s", list(preview.columns[:12]))

    annotation_cols = {"chromosome", "start", "end", "width", "strand", "gene", "symbol", "genes"}
    gene_col = preview.columns[0]
    cell_cols = [c for c in preview.columns[1:] if str(c).lower() not in annotation_cols]
    if len(cell_cols) < 100:
        raise RuntimeError("Unexpected AD counts layout; inspect GSE200164_counts.csv.gz header")
    logger.info("AD layout genes-as-rows, n_cells_header=%s", len(cell_cols))

    chunks = []
    genes = []
    usecols = [gene_col] + cell_cols
    reader = pd.read_csv(counts_path, usecols=usecols, chunksize=400)
    for i, chunk in enumerate(reader):
        gene_names = chunk[gene_col].astype(str).tolist()
        mat = chunk[cell_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
        chunks.append(sparse.csr_matrix(mat.to_numpy(dtype=np.float32)))
        genes.extend(gene_names)
        if i % 20 == 0:
            logger.info("AD chunk %s genes_so_far=%s", i, len(genes))
    matrix = sparse.vstack(chunks).T.tocsr()  # cells x genes
    adata = ad.AnnData(X=matrix, obs=pd.DataFrame(index=cell_cols), var=pd.DataFrame(index=genes))

    adata.var_names_make_unique()
    adata.obs_names_make_unique()

    # Cell barcodes often look like A1_BARCODE or BARCODE-A1. Recover sample_id.
    sample_ids = []
    known = set(samples["sample_id"].astype(str))
    for name in adata.obs_names.astype(str):
        hit = None
        for token in [name.split("_")[0], name.split("-")[-1], name.split("_")[-1]]:
            if token in known:
                hit = token
                break
        if hit is None:
            for sid in known:
                if name.startswith(sid + "_") or name.endswith("_" + sid) or name.endswith("-" + sid):
                    hit = sid
                    break
        sample_ids.append(hit)
    adata.obs["sample_id"] = sample_ids
    matched = adata.obs["sample_id"].notna()
    logger.info("AD sample IDs matched %s / %s cells", int(matched.sum()), adata.n_obs)
    if matched.mean() < 0.5:
        # fallback: some deposits encode sample in a prefix before the barcode
        logger.warning("low AD sample match; writing barcode examples")
        pd.Series(adata.obs_names[:20]).to_csv(resolve("tables", cfg) / "ad_barcode_examples.csv", index=False)
        raise RuntimeError("Could not map AD cell barcodes to sample IDs")
    adata = adata[matched].copy()
    meta = samples.set_index("sample_id")
    for col in ["patient_id", "condition", "age", "sex", "diagnosis", "gsm"]:
        adata.obs[col] = meta.loc[adata.obs["sample_id"], col].values
    adata.obs["dataset"] = "AD"
    adata.obs["timepoint"] = "csf"
    return adata


def light_qc(adata: ad.AnnData, cfg: dict, logger) -> ad.AnnData:
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    before = adata.n_obs
    keep = (adata.obs["n_genes_by_counts"] >= cfg["qc"]["min_genes"]) & (
        adata.obs["pct_counts_mt"] <= cfg["qc"]["max_pct_mt"]
    )
    adata = adata[keep].copy()
    logger.info("light QC kept %s / %s cells", adata.n_obs, before)
    adata.layers["counts"] = adata.X.copy()
    return adata


def add_cxcr6_flags(adata: ad.AnnData, cfg: dict) -> ad.AnnData:
    if "CXCR6" not in adata.var_names:
        raise RuntimeError("CXCR6 missing from matrix")
    cx = adata[:, "CXCR6"].layers["counts"] if "counts" in adata.layers else adata[:, "CXCR6"].X
    values = np.asarray(cx.todense()).ravel() if sparse.issparse(cx) else np.asarray(cx).ravel()
    adata.obs["cxcr6_count"] = values
    adata.obs["cxcr6_pos"] = values > cfg["thresholds"]["cxcr6_count_threshold"]
    return adata


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("load_qc", resolve("logs", cfg) / "01_load_qc.log")
    processed = resolve("processed", cfg)

    icans = load_icans(cfg, logger)
    icans = light_qc(icans, cfg, logger)
    icans = add_cxcr6_flags(icans, cfg)
    car = find_car_feature(icans.var_names, cfg)
    logger.info("ICANS CAR feature: %s", car)
    icans.uns["car_feature"] = "" if car is None else car
    icans_path = processed / "icans_qc.h5ad"
    icans.write_h5ad(str(icans_path) + ".tmp")
    Path(str(icans_path) + ".tmp").replace(icans_path)

    ad_path = processed / "ad_qc.h5ad"
    if ad_path.exists() and ad_path.stat().st_size > 0:
        logger.info("reusing existing AD QC object %s", ad_path)
        ad_adata = sc.read_h5ad(ad_path)
    else:
        ad_adata = load_ad(cfg, logger)
        ad_adata = light_qc(ad_adata, cfg, logger)
        ad_adata = add_cxcr6_flags(ad_adata, cfg)
        ad_adata.write_h5ad(str(ad_path) + ".tmp")
        Path(str(ad_path) + ".tmp").replace(ad_path)

    summary = {
        "icans_cells": int(icans.n_obs),
        "icans_genes": int(icans.n_vars),
        "icans_patients": icans.obs.groupby(["condition", "patient_id"]).size().reset_index(name="n").to_dict(orient="records"),
        "ad_cells": int(ad_adata.n_obs),
        "ad_genes": int(ad_adata.n_vars),
        "ad_patients": ad_adata.obs.groupby(["condition", "patient_id"]).size().reset_index(name="n").to_dict(orient="records"),
        "car_feature": car,
        "cxcl16_in_icans": "CXCL16" in icans.var_names,
        "cxcl16_in_ad": "CXCL16" in ad_adata.var_names,
        "cxcr6_in_icans": "CXCR6" in icans.var_names,
        "cxcr6_in_ad": "CXCR6" in ad_adata.var_names,
    }
    write_json(resolve("tables", cfg) / "01_load_qc_summary.json", summary)
    icans.obs.groupby(["dataset", "condition", "patient_id"]).size().rename("n_cells").reset_index().to_csv(
        resolve("tables", cfg) / "icans_patient_cell_counts.csv", index=False
    )
    ad_adata.obs.groupby(["dataset", "condition", "patient_id", "age", "sex"]).size().rename("n_cells").reset_index().to_csv(
        resolve("tables", cfg) / "ad_patient_cell_counts.csv", index=False
    )
    logger.info("wrote processed QC objects")


if __name__ == "__main__":
    main()
