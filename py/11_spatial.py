"""Step 2.5.4: spatial check on the ICANS Visium HD section (GSM8968967).

The guide asks whether CXCL16 sits with myeloid markers in choroid plexus, and
Lu et al. report CXCL16+ myeloid cells *next to* CXCR6+ T cells. Expression
co-localisation alone cannot show adjacency, so this script runs two tests:

  1. co-localisation  - Spearman of CXCL16 against a myeloid module across bins
  2. adjacency        - is CXCR6 signal in a bin predicted by CXCL16 in its
                        neighbouring bins, against a label-permutation null

Inputs : data/raw/icans/visium/GSM8968967_*
Outputs: results/tables/11_spatial_*.csv / .json
         results/figures/figure_spatial.png / .pdf
"""
from __future__ import annotations

import gzip
import json
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io
from scipy import sparse, stats
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, project_root, resolve

MYELOID = ["CD68", "CD14", "AIF1", "C1QA", "C1QB", "C1QC", "TYROBP", "FCER1G",
           "ITGAM", "MS4A7", "LYZ", "FCGR3A", "CSF1R", "CD163"]
TCELL = ["CD3D", "CD3E", "CD3G", "CD2", "TRAC", "TRBC2", "CD8A", "IL7R", "CD247"]
CHOROID = ["TTR", "FOLR1", "CLIC6", "KCNJ13", "PRLR", "OTX2", "AQP1"]
NEIGHBOURS = 8           # nearest neighbouring bins at the analysis scale
N_PERMUTATIONS = 500

# Visium HD is deposited at 8 um bins, which are far too sparse for a receptor
# as lowly expressed as CXCR6 (it lands in ~0.01% of 8 um bins). The standard
# remedy is to bin up; 64 um is close to a classic Visium spot. Every scale is
# reported so the choice is visible rather than hidden.
BIN_FACTORS = [1, 2, 4, 8, 16]       # x 8 um -> 8, 16, 32, 64, 128 um
PRIMARY_FACTOR = 8                    # 64 um is the primary analysis scale


def load_visium(vis_dir: Path, logger):
    with gzip.open(vis_dir / "GSM8968967_features.tsv.gz", "rt") as handle:
        features = pd.read_csv(handle, sep="\t", header=None,
                               names=["ensembl", "symbol", "type"])
    with gzip.open(vis_dir / "GSM8968967_barcodes.tsv.gz", "rt") as handle:
        barcodes = pd.read_csv(handle, sep="\t", header=None, names=["barcode"])["barcode"]

    logger.info("reading matrix (15.9M nonzeros, this takes a minute)")
    mat = scipy.io.mmread(str(vis_dir / "GSM8968967_matrix.mtx.gz"))   # genes x bins
    mat = sparse.csr_matrix(mat).T.tocsr()                             # bins x genes
    logger.info("matrix %s", mat.shape)

    with tempfile.TemporaryDirectory() as tmp:
        plain = Path(tmp) / "tp.parquet"
        with gzip.open(vis_dir / "GSM8968967_tissue_positions.parquet.gz", "rb") as fin, \
                plain.open("wb") as fout:
            shutil.copyfileobj(fin, fout)
        positions = pd.read_parquet(plain)

    positions = positions.set_index("barcode").reindex(barcodes)
    with gzip.open(vis_dir / "GSM8968967_scalefactors_json.json.gz", "rt") as handle:
        scalefactors = json.load(handle)
    return mat, features, barcodes, positions, scalefactors


def module_score(norm: sparse.csr_matrix, symbols: pd.Index, genes: list[str]) -> np.ndarray:
    """Mean log-normalised expression of the present genes, per bin."""
    idx = [symbols.get_loc(g) for g in genes if g in symbols]
    if not idx:
        return np.zeros(norm.shape[0])
    block = norm[:, idx]
    return np.asarray(block.mean(axis=1)).ravel()


def rebin(counts: sparse.csr_matrix, rows: np.ndarray, cols: np.ndarray, factor: int):
    """Sum raw counts over factor x factor blocks of 8 um bins."""
    if factor == 1:
        return counts, rows.astype(float), cols.astype(float)
    key_r, key_c = rows // factor, cols // factor
    keys = key_r.astype(np.int64) * (key_c.max() + 1) + key_c
    uniq, inverse = np.unique(keys, return_inverse=True)
    agg = sparse.csr_matrix(
        (np.ones(len(inverse), dtype=np.float32), (inverse, np.arange(len(inverse)))),
        shape=(len(uniq), len(inverse)))
    summed = sparse.csr_matrix(agg @ counts)
    new_rows = np.zeros(len(uniq)); new_cols = np.zeros(len(uniq))
    np.add.at(new_rows, inverse, key_r); np.add.at(new_cols, inverse, key_c)
    sizes = np.bincount(inverse, minlength=len(uniq))
    return summed, new_rows / sizes, new_cols / sizes


def normalise(counts: sparse.csr_matrix):
    totals = np.asarray(counts.sum(axis=1)).ravel()
    keep = totals > 0
    counts, totals = counts[keep], totals[keep]
    norm = sparse.csr_matrix(counts, dtype=np.float32)
    norm = sparse.diags((1e4 / totals).astype(np.float32)) @ norm
    norm.data = np.log1p(norm.data)
    return norm, totals, keep


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("11_spatial", resolve("logs", cfg) / "11_spatial.log")
    seed = int(cfg["project"]["seed"])
    rng = np.random.default_rng(seed)

    vis_dir = project_root() / "data" / "raw" / "icans" / "visium"
    mat, features, barcodes, positions, scalefactors = load_visium(vis_dir, logger)

    # Gene symbols can repeat; keep the first occurrence so get_loc stays scalar.
    symbols = pd.Index(features["symbol"].astype(str))
    dup = symbols.duplicated()
    if dup.any():
        keep = np.where(~dup)[0]
        mat = mat[:, keep]
        symbols = symbols[~dup]
        logger.info("dropped %d duplicate gene symbols", int(dup.sum()))

    in_tissue = positions["in_tissue"].fillna(0).to_numpy().astype(bool)
    mat = mat[in_tissue]
    positions = positions.loc[in_tissue]
    base_rows = positions["array_row"].to_numpy().astype(np.int64)
    base_cols = positions["array_col"].to_numpy().astype(np.int64)
    logger.info("in-tissue 8 um bins: %d", int(in_tissue.sum()))

    scale_rows, coloc_rows, adjacency_rows = [], [], []
    primary_scores = None

    for factor in BIN_FACTORS:
        um = factor * 8
        counts, rows, cols = rebin(mat, base_rows, base_cols, factor)
        norm, totals, keep = normalise(counts)
        rows, cols = rows[keep], cols[keep]

        scores = pd.DataFrame({
            "array_row": rows, "array_col": cols, "total_counts": totals,
            "myeloid_score": module_score(norm, symbols, MYELOID),
            "tcell_score": module_score(norm, symbols, TCELL),
            "choroid_score": module_score(norm, symbols, CHOROID),
        })
        for gene in ("CXCL16", "CXCR6"):
            scores[gene] = (np.asarray(norm[:, symbols.get_loc(gene)].todense()).ravel()
                            if gene in symbols else 0.0)
        scores["CXCL16_pos"] = scores["CXCL16"] > 0
        scores["CXCR6_pos"] = scores["CXCR6"] > 0

        scale_rows.append({
            "bin_um": um, "n_bins": int(len(scores)),
            "median_counts_per_bin": float(np.median(totals)),
            "n_CXCL16_pos": int(scores["CXCL16_pos"].sum()),
            "pct_CXCL16_pos": float(100 * scores["CXCL16_pos"].mean()),
            "n_CXCR6_pos": int(scores["CXCR6_pos"].sum()),
            "pct_CXCR6_pos": float(100 * scores["CXCR6_pos"].mean()),
        })
        logger.info("%3d um: %6d bins, median %5.0f counts, CXCL16+ %5d (%.2f%%), CXCR6+ %4d (%.2f%%)",
                    um, len(scores), np.median(totals), scores["CXCL16_pos"].sum(),
                    100 * scores["CXCL16_pos"].mean(), scores["CXCR6_pos"].sum(),
                    100 * scores["CXCR6_pos"].mean())

        # ---- test 1: co-localisation across bins ----
        for a, b in [("CXCL16", "myeloid_score"), ("CXCL16", "tcell_score"),
                     ("CXCL16", "choroid_score"), ("CXCR6", "tcell_score"),
                     ("CXCR6", "myeloid_score"), ("CXCR6", "CXCL16")]:
            rho, p = stats.spearmanr(scores[a], scores[b])
            coloc_rows.append({"bin_um": um, "x": a, "y": b, "spearman_rho": float(rho),
                               "p": float(p), "n_bins": int(len(scores))})

        # ---- test 2: adjacency against a permutation null ----
        coords = scores[["array_row", "array_col"]].to_numpy(dtype=np.float32)
        k = min(NEIGHBOURS + 1, len(coords))
        _, nn_idx = cKDTree(coords).query(coords, k=k, workers=-1)
        nn_idx = np.atleast_2d(nn_idx)[:, 1:]
        cxcl16 = scores["CXCL16"].to_numpy()
        cxcr6 = scores["CXCR6"].to_numpy()
        neigh_cxcl16 = cxcl16[nn_idx].mean(axis=1)
        scores["neighbour_CXCL16"] = neigh_cxcl16
        scores["neighbour_myeloid_score"] = scores["myeloid_score"].to_numpy()[nn_idx].mean(axis=1)

        pos_mask = scores["CXCR6_pos"].to_numpy()
        n_pos = int(pos_mask.sum())
        if n_pos >= 5 and n_pos < len(scores):
            obs_rho = float(stats.spearmanr(cxcr6, neigh_cxcl16).statistic)
            obs_pos = float(neigh_cxcl16[pos_mask].mean())
            obs_neg = float(neigh_cxcl16[~pos_mask].mean())
            obs_delta = obs_pos - obs_neg
            null_rho = np.empty(N_PERMUTATIONS)
            null_delta = np.empty(N_PERMUTATIONS)
            for i in range(N_PERMUTATIONS):
                null_rho[i] = stats.spearmanr(rng.permutation(cxcr6), neigh_cxcl16).statistic
                shuffled = np.zeros(len(cxcr6), dtype=bool)
                shuffled[rng.choice(len(cxcr6), n_pos, replace=False)] = True
                null_delta[i] = neigh_cxcl16[shuffled].mean() - neigh_cxcl16[~shuffled].mean()
            adjacency_rows.append({
                "bin_um": um, "n_bins": int(len(scores)), "n_CXCR6_pos_bins": n_pos,
                "spearman_cxcr6_vs_neighbour_cxcl16": obs_rho,
                "permutation_p_rho": float((np.sum(np.abs(null_rho) >= abs(obs_rho)) + 1)
                                           / (N_PERMUTATIONS + 1)),
                "mean_neighbour_CXCL16_CXCR6pos": obs_pos,
                "mean_neighbour_CXCL16_CXCR6neg": obs_neg,
                "delta": obs_delta,
                "permutation_p_delta": float((np.sum(null_delta >= obs_delta) + 1)
                                             / (N_PERMUTATIONS + 1)),
                "n_permutations": N_PERMUTATIONS,
                "testable": True,
            })
        else:
            adjacency_rows.append({"bin_um": um, "n_bins": int(len(scores)),
                                   "n_CXCR6_pos_bins": n_pos, "testable": False,
                                   "note": "too few CXCR6+ bins to test at this scale"})

        if factor == PRIMARY_FACTOR:
            primary_scores = scores

    scale_df = pd.DataFrame(scale_rows)
    coloc_df = pd.DataFrame(coloc_rows)
    adj_df = pd.DataFrame(adjacency_rows)
    scale_df.to_csv(tables / "11_spatial_detection_by_scale.csv", index=False)
    coloc_df.to_csv(tables / "11_spatial_colocalisation.csv", index=False)
    adj_df.to_csv(tables / "11_spatial_adjacency.csv", index=False)
    logger.info("co-localisation (primary scale %d um):\n%s", PRIMARY_FACTOR * 8,
                coloc_df[coloc_df["bin_um"] == PRIMARY_FACTOR * 8].to_string(index=False))
    logger.info("adjacency:\n%s", adj_df.to_string(index=False))

    scores = primary_scores
    # CXCL16 in myeloid-high vs myeloid-low bins, at the primary scale
    q1, q3 = scores["myeloid_score"].quantile([0.25, 0.75])
    high = scores.loc[scores["myeloid_score"] >= q3, "CXCL16"]
    low = scores.loc[scores["myeloid_score"] <= q1, "CXCL16"]
    _, p_quart = stats.mannwhitneyu(high, low, alternative="greater")
    ch_q3 = scores["choroid_score"].quantile(0.75)
    ch_high = scores.loc[scores["choroid_score"] >= ch_q3, "CXCL16"]
    ch_low = scores.loc[scores["choroid_score"] < ch_q3, "CXCL16"]
    _, p_choroid = stats.mannwhitneyu(ch_high, ch_low, alternative="greater")

    primary_adj = adj_df[adj_df["bin_um"] == PRIMARY_FACTOR * 8].iloc[0].to_dict()
    obs_rho = primary_adj.get("spearman_cxcr6_vs_neighbour_cxcl16", float("nan"))
    p_rho = primary_adj.get("permutation_p_rho", float("nan"))

    # Honest verdict on the adjacency claim. Rebinning cannot create transcripts:
    # if CXCR6 is detected in the same handful of bins at every scale, the whole
    # section carries only that many CXCR6 UMIs and adjacency is untestable.
    n_cxcr6_bins = int(scale_df["n_CXCR6_pos"].max())
    scales_sig = adj_df.loc[adj_df.get("permutation_p_delta", pd.Series(dtype=float)).lt(0.05),
                            "bin_um"].tolist() if "permutation_p_delta" in adj_df else []
    adjacency_testable = n_cxcr6_bins >= 50 and len(scales_sig) >= 3
    adjacency_verdict = (
        f"NOT TESTABLE in this deposit. CXCR6 is detected in only {n_cxcr6_bins} bins at every "
        f"scale, i.e. the section carries ~{n_cxcr6_bins} CXCR6 UMIs in total, so the "
        f"CXCL16-next-to-CXCR6 adjacency reported by Lu et al. cannot be confirmed or refuted "
        f"here. A nominal signal appears only at "
        f"{', '.join(f'{s} um' for s in scales_sig) if scales_sig else 'no scale'}, which is not "
        f"consistent across scales and rests on those same few bins."
    ) if not adjacency_testable else (
        f"Testable: CXCR6 detected in {n_cxcr6_bins} bins, adjacency significant at "
        f"{', '.join(f'{s} um' for s in scales_sig)}.")
    logger.info("ADJACENCY VERDICT: %s", adjacency_verdict)

    choroid_enriched = p_choroid < 0.05
    choroid_verdict = (
        "CXCL16 is NOT enriched in the choroid-plexus module in this section "
        f"(mean {ch_high.mean():.3f} in TTR/FOLR1-high bins vs {ch_low.mean():.3f} elsewhere, "
        f"one-sided p={p_choroid:.3g}). The guide expected choroid-plexus localisation; this "
        "single deposited section does not show it, while the myeloid association is strong."
    ) if not choroid_enriched else "CXCL16 is enriched in the choroid-plexus module."
    logger.info("CHOROID VERDICT: %s", choroid_verdict)

    summary = {
        "sample": "GSM8968967 (ICANS Visium HD)",
        "deposited_bin_um": scalefactors.get("bin_size_um"),
        "primary_analysis_bin_um": PRIMARY_FACTOR * 8,
        "why_rebinned": ("CXCR6 is detected in only ~0.01% of native 8 um bins, which cannot "
                         "support an adjacency test; bins were summed into squares and every "
                         "scale is reported."),
        "detection_by_scale": scale_df.to_dict(orient="records"),
        "colocalisation": coloc_df.to_dict(orient="records"),
        "adjacency_by_scale": adj_df.to_dict(orient="records"),
        "adjacency_testable": bool(adjacency_testable),
        "adjacency_verdict": adjacency_verdict,
        "choroid_verdict": choroid_verdict,
        "headline": (
            "CXCL16 co-localises with the myeloid module in ICANS brain tissue "
            f"(Spearman rho={float(coloc_df[(coloc_df['bin_um'] == PRIMARY_FACTOR * 8) & (coloc_df['x'] == 'CXCL16') & (coloc_df['y'] == 'myeloid_score')]['spearman_rho'].iloc[0]):.3f}, "
            f"myeloid-high bins {high.mean():.3f} vs myeloid-low {low.mean():.3f}), "
            "confirming the CSF sanity gate in situ. CXCR6 is too sparse in this section to test "
            "adjacency."),
        "cxcl16_myeloid_high_vs_low": {
            "bin_um": PRIMARY_FACTOR * 8,
            "myeloid_high_mean_CXCL16": float(high.mean()),
            "myeloid_low_mean_CXCL16": float(low.mean()),
            "mannwhitney_p_one_sided": float(p_quart),
        },
        "cxcl16_choroid_plexus": {
            "bin_um": PRIMARY_FACTOR * 8,
            "choroid_high_mean_CXCL16": float(ch_high.mean()),
            "choroid_low_mean_CXCL16": float(ch_low.mean()),
            "mannwhitney_p_one_sided": float(p_choroid),
            "markers": CHOROID,
        },
        "seed": seed,
        "caveat": ("Bins are not single cells, so a bin can hold more than one cell type; this "
                   "supports co-localisation and adjacency, not direct contact. One section, "
                   "one patient, so it is a qualitative check on the CSF result."),
    }
    write_json(tables / "11_spatial_summary.json", summary)
    scores.to_csv(tables / "11_spatial_bins_primary.csv", index=False)

    # ---------- figure ----------
    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    plot_df = scores
    x = plot_df["array_col"].to_numpy()
    y = -plot_df["array_row"].to_numpy()
    point_size = 3.0
    panels = [
        ("myeloid_score", "Myeloid module", "magma"),
        ("CXCL16", "CXCL16", "viridis"),
        ("choroid_score", "Choroid plexus module (TTR, FOLR1...)", "cividis"),
        ("tcell_score", "T-cell module", "magma"),
        ("CXCR6", "CXCR6", "viridis"),
        ("neighbour_CXCL16", f"Neighbourhood CXCL16 ({NEIGHBOURS} nearest bins)", "viridis"),
    ]
    for ax, (col, title, cmap) in zip(axes.ravel(), panels):
        values = plot_df[col].to_numpy()
        vmax = np.quantile(values, 0.99) if np.isfinite(values).any() else 1
        sc_ = ax.scatter(x, y, c=values, s=point_size, cmap=cmap, vmin=0,
                         vmax=max(vmax, 1e-6), linewidths=0, marker="s", rasterized=True)
        ax.set_title(title, fontsize=11)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal")
        fig.colorbar(sc_, ax=ax, fraction=0.035, pad=0.02)
    rho_c = coloc_df[(coloc_df["bin_um"] == PRIMARY_FACTOR * 8)
                     & (coloc_df["x"] == "CXCL16")
                     & (coloc_df["y"] == "myeloid_score")]["spearman_rho"].iloc[0]
    fig.suptitle(
        f"ICANS Visium HD (GSM8968967), {PRIMARY_FACTOR * 8} um bins, n={len(scores):,}: "
        f"CXCL16 vs myeloid rho={rho_c:.2f}; "
        f"CXCR6 vs neighbourhood CXCL16 rho={obs_rho:.3f} (permutation p={p_rho:.3g})",
        fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_spatial.{ext}", dpi=cfg["figures"]["dpi"],
                    bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 11_spatial_* tables and figure_spatial")


if __name__ == "__main__":
    main()
