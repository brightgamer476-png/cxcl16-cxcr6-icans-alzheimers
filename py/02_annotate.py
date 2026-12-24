"""Shared CellTypist annotation and CXCR6/CXCL16 sanity checks."""
from __future__ import annotations

import sys
from pathlib import Path

import celltypist
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from celltypist import models

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.labels import MARKER_GENES, collapse_label
from functions.paths import ensure_dirs, load_config, resolve


def normalize_for_annotation(adata):
    adata = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    return adata


def annotate(adata, cfg, logger, dataset_name: str):
    model_name = cfg["celltypist"]["model"]
    logger.info("downloading/loading CellTypist model %s", model_name)
    model = models.Model.load(model=model_name)
    query = normalize_for_annotation(adata)
    pred = celltypist.annotate(
        query,
        model=model,
        majority_voting=cfg["celltypist"]["majority_voting"],
    )
    labels = pred.predicted_labels
    fine = labels["majority_voting"] if "majority_voting" in labels.columns else labels["predicted_labels"]
    adata.obs["fine_label"] = fine.astype(str).values
    adata.obs["shared_label"] = [collapse_label(x) for x in adata.obs["fine_label"]]
    unmapped = adata.obs["shared_label"].isna().mean()
    logger.info("%s unmapped fraction=%.3f", dataset_name, unmapped)
    adata.obs["shared_label"] = adata.obs["shared_label"].fillna("other")
    return adata


def localisation_table(adata, dataset_name: str) -> pd.DataFrame:
    rows = []
    for gene in ["CXCL16", "CXCR6"]:
        if gene not in adata.var_names:
            continue
        values = adata.raw[:, gene].X if adata.raw is not None else adata[:, gene].X
        arr = np.asarray(values.todense()).ravel() if hasattr(values, "todense") else np.asarray(values).ravel()
        tmp = adata.obs[["shared_label"]].copy()
        tmp["expr"] = arr
        tmp["pos"] = arr > 0
        grouped = tmp.groupby("shared_label").agg(mean_expr=("expr", "mean"), pct_pos=("pos", "mean"), n=("expr", "size"))
        grouped = grouped.reset_index()
        grouped["gene"] = gene
        grouped["dataset"] = dataset_name
        rows.append(grouped)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def sanity_pass(table: pd.DataFrame) -> dict:
    out = {}
    for dataset, sub in table.groupby("dataset"):
        cxcl = sub[sub["gene"] == "CXCL16"].sort_values("mean_expr", ascending=False)
        cxcr = sub[sub["gene"] == "CXCR6"].sort_values("mean_expr", ascending=False)
        myeloid = {"classical monocyte", "non-classical monocyte", "dendritic cell"}
        tcells = {"CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"}
        top_cxcl = set(cxcl.head(3)["shared_label"])
        top_cxcr = set(cxcr.head(3)["shared_label"])
        out[dataset] = {
            "cxcl16_top3": cxcl.head(3)[["shared_label", "mean_expr", "pct_pos"]].to_dict(orient="records"),
            "cxcr6_top3": cxcr.head(3)[["shared_label", "mean_expr", "pct_pos"]].to_dict(orient="records"),
            "cxcl16_myeloid_restricted": len(top_cxcl & myeloid) >= 1,
            "cxcr6_tcell": len(top_cxcr & tcells) >= 1,
        }
        out[dataset]["pass"] = bool(out[dataset]["cxcl16_myeloid_restricted"] and out[dataset]["cxcr6_tcell"])
    return out


def plot_umap(adata, dataset_name: str, cfg) -> None:
    work = adata.copy()
    sc.pp.highly_variable_genes(work, n_top_genes=2000, flavor="seurat")
    work = work[:, work.var["highly_variable"]].copy()
    sc.pp.scale(work, max_value=10)
    sc.tl.pca(work, svd_solver="arpack", random_state=cfg["project"]["seed"])
    sc.pp.neighbors(work, random_state=cfg["project"]["seed"])
    sc.tl.umap(work, random_state=cfg["project"]["seed"])
    adata.obsm["X_umap"] = work.obsm["X_umap"]

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    sc.pl.umap(adata, color="shared_label", ax=axes[0], show=False, frameon=False, title=f"{dataset_name} labels")
    sc.pl.umap(adata, color="CXCL16", ax=axes[1], show=False, frameon=False, title="CXCL16")
    sc.pl.umap(adata, color="CXCR6", ax=axes[2], show=False, frameon=False, title="CXCR6")
    fig.tight_layout()
    out = resolve("figures", cfg) / f"umap_{dataset_name.lower()}"
    for ext in cfg["figures"]["formats"]:
        fig.savefig(f"{out}.{ext}", dpi=cfg["figures"]["dpi"], bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("annotate", resolve("logs", cfg) / "02_annotate.log")
    processed = resolve("processed", cfg)

    tables = []
    sanity = {}
    for name, fname in [("ICANS", "icans_qc.h5ad"), ("AD", "ad_qc.h5ad")]:
        adata = sc.read_h5ad(processed / fname)
        adata = annotate(adata, cfg, logger, name)
        # keep log-normalised values in X for later scoring/communication
        normed = normalize_for_annotation(sc.read_h5ad(processed / fname))
        adata.X = normed.X
        adata.raw = normed
        plot_umap(adata, name, cfg)
        loc = localisation_table(adata, name)
        tables.append(loc)
        adata.write_h5ad(processed / f"{name.lower()}_annotated.h5ad")
        adata.obs["shared_label"].value_counts().rename("n").to_csv(
            resolve("tables", cfg) / f"{name.lower()}_shared_label_counts.csv"
        )
        logger.info("%s annotated cells=%s", name, adata.n_obs)

    loc_table = pd.concat(tables, ignore_index=True)
    loc_table.to_csv(resolve("tables", cfg) / "cxcl16_cxcr6_localisation.csv", index=False)
    sanity = sanity_pass(loc_table)
    write_json(resolve("tables", cfg) / "02_sanity_gate.json", sanity)
    if not all(v["pass"] for v in sanity.values()):
        raise RuntimeError(f"Sanity gate failed: {sanity}")
    logger.info("sanity gate passed: %s", sanity)


if __name__ == "__main__":
    main()
