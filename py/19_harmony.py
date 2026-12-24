"""Harmony merged embedding, for visualisation only.

Decision 2 says the two diseases are analysed separately and compared on effect
sizes, because disease and batch are perfectly confounded here; a merged
embedding is for looking at, never for testing. An earlier run dropped this
step because Harmony "failed to build". harmonypy installs cleanly, so the
figure is produced here, with the warning attached to it.

Inputs : data/processed/{icans,ad}_annotated.h5ad
Outputs: results/tables/19_harmony_summary.json
         results/figures/figure_harmony.png / .pdf
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

MAX_CELLS_PER_DATASET = 20000
N_HVG = 2000
N_PCS = 30


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("19_harmony", resolve("logs", cfg) / "19_harmony.log")
    seed = int(cfg["project"]["seed"])
    rng = np.random.default_rng(seed)
    processed = resolve("processed", cfg)

    parts = []
    for tag, fname in (("ICANS", "icans_annotated.h5ad"), ("AD", "ad_annotated.h5ad")):
        adata = sc.read_h5ad(processed / fname)
        if adata.n_obs > MAX_CELLS_PER_DATASET:
            idx = rng.choice(adata.n_obs, MAX_CELLS_PER_DATASET, replace=False)
            adata = adata[np.sort(idx)].copy()
        adata.obs["dataset"] = tag
        keep = [c for c in ("dataset", "condition", "shared_label", "patient_id",
                            "sample_id", "cxcr6_pos") if c in adata.obs.columns]
        adata.obs = adata.obs[keep]
        adata.var_names_make_unique()
        parts.append(adata)
        logger.info("%s: %d cells kept for the merged embedding", tag, adata.n_obs)

    shared_genes = sorted(set(parts[0].var_names) & set(parts[1].var_names))
    logger.info("shared genes between deposits: %d", len(shared_genes))
    parts = [p[:, shared_genes].copy() for p in parts]
    merged = parts[0].concatenate(parts[1], batch_key="batch", index_unique="-") \
        if hasattr(parts[0], "concatenate") else None
    if merged is None:
        import anndata as ad_mod
        merged = ad_mod.concat(parts, label="batch", index_unique="-")
    logger.info("merged: %s", merged.shape)

    sc.pp.highly_variable_genes(merged, n_top_genes=N_HVG, batch_key="dataset")
    merged.raw = merged
    hv = merged[:, merged.var["highly_variable"]].copy()
    sc.pp.scale(hv, max_value=10)
    sc.tl.pca(hv, n_comps=N_PCS, random_state=seed)

    import harmonypy
    ho = harmonypy.run_harmony(hv.obsm["X_pca"], hv.obs, ["dataset"], max_iter_harmony=20,
                               random_state=seed)
    corrected = np.asarray(ho.Z_corr).T
    hv.obsm["X_pca_harmony"] = corrected
    logger.info("harmony converged in %d iterations", len(ho.objective_harmony))

    # UMAP before and after, so the correction is visible rather than asserted.
    sc.pp.neighbors(hv, n_pcs=N_PCS, random_state=seed)
    sc.tl.umap(hv, random_state=seed)
    before = hv.obsm["X_umap"].copy()
    sc.pp.neighbors(hv, use_rep="X_pca_harmony", random_state=seed)
    sc.tl.umap(hv, random_state=seed)
    after = hv.obsm["X_umap"].copy()

    # A crude mixing score: among each cell's neighbours, how many come from the other dataset?
    from sklearn.neighbors import NearestNeighbors
    ds = (hv.obs["dataset"] == "AD").to_numpy()
    mixing = {}
    for name, emb in (("before_harmony", before), ("after_harmony", after)):
        nn = NearestNeighbors(n_neighbors=21).fit(emb)
        _, idx = nn.kneighbors(emb)
        same = (ds[idx[:, 1:]] == ds[:, None]).mean()
        mixing[name] = float(1 - same)
    logger.info("cross-dataset neighbour fraction: %s", mixing)

    coords = pd.DataFrame({"umap1_before": before[:, 0], "umap2_before": before[:, 1],
                           "umap1_after": after[:, 0], "umap2_after": after[:, 1]},
                          index=hv.obs_names)
    coords = pd.concat([coords, hv.obs[["dataset", "condition", "shared_label"]]], axis=1)
    coords.to_csv(tables / "19_harmony_umap_coords.csv")

    write_json(tables / "19_harmony_summary.json", {
        "purpose": "visualisation only; Decision 2 forbids testing disease on a merged embedding",
        "n_cells": int(hv.n_obs),
        "cells_per_dataset": hv.obs["dataset"].value_counts().to_dict(),
        "n_shared_genes": len(shared_genes),
        "n_hvg": int(hv.n_vars),
        "n_pcs": N_PCS,
        "harmony_iterations": int(len(ho.objective_harmony)),
        "cross_dataset_neighbour_fraction": mixing,
        "interpretation": ("the fraction rising towards 0.5 after Harmony means the two deposits "
                           "overlap in the embedding; that is batch removal, not evidence that "
                           "the diseases are alike"),
        "warning": ("ICANS and AD differ by hospital, protocol, year and sequencer, so disease "
                    "and batch are perfectly confounded. Harmony removes that difference by "
                    "design and can remove real disease signal with it. No statistic in this "
                    "project is computed on these coordinates."),
        "seed": seed,
    })

    # ---------------- figure ----------------
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    palette_ds = {"ICANS": "#D55E00", "AD": "#0072B2"}
    labels = sorted(hv.obs["shared_label"].astype(str).unique())
    cmap = plt.get_cmap("tab20")
    palette_lab = {l: cmap(i % 20) for i, l in enumerate(labels)}

    for col, (emb, title) in enumerate([(before, "Before Harmony"), (after, "After Harmony")]):
        ax = axes[0, col]
        for tag, color in palette_ds.items():
            m = (hv.obs["dataset"] == tag).to_numpy()
            ax.scatter(emb[m, 0], emb[m, 1], s=1.5, c=color, label=tag, alpha=0.5,
                       linewidths=0, rasterized=True)
        ax.set_title(f"{title} - by dataset\ncross-dataset neighbours: "
                     f"{mixing['before_harmony' if col == 0 else 'after_harmony']:.2f}",
                     fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        ax.legend(markerscale=8, fontsize=8)

        ax = axes[1, col]
        for lab in labels:
            m = (hv.obs["shared_label"].astype(str) == lab).to_numpy()
            ax.scatter(emb[m, 0], emb[m, 1], s=1.5, c=[palette_lab[lab]], label=lab,
                       alpha=0.6, linewidths=0, rasterized=True)
        ax.set_title(f"{title} - by shared label", fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        if col == 1:
            ax.legend(markerscale=6, fontsize=7, loc="center left", bbox_to_anchor=(1.01, 0.5))

    fig.suptitle(
        f"Harmony merged embedding, visualisation only (n={hv.n_obs:,} cells, "
        f"{len(shared_genes):,} shared genes).\nDisease and batch are perfectly confounded in "
        "these two deposits, so no statistic in this project is computed on these coordinates.",
        fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_harmony.{ext}", dpi=cfg["figures"]["dpi"],
                    bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 19_harmony_* and figure_harmony")


if __name__ == "__main__":
    main()
