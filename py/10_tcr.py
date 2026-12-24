"""Step 1.6: TCR repertoire / clonality in ICANS CSF.

The guide calls this one of the clearest *distinct* mechanisms:
Lu et al. report proliferating CD4 cells WITHOUT strong clonal expansion and
higher TCR diversity (Chao1) at ICANS onset, whereas Piehl/Su report clonally
expanded CD8 cells in AD. scRepertoire is the R tool; this is the same logic in
Python (clonotype by CDR3 amino acid sequence, clonal size classes, per-sample
diversity).

Inputs : data/raw/icans/tcr/*_TCR.csv.gz (10x filtered_contig_annotations)
         data/processed/icans_annotated.h5ad
Outputs: results/tables/10_tcr_*.csv / .json
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from functions.io_utils import bh_fdr, setup_logger, write_json
from functions.paths import ensure_dirs, load_config, project_root, resolve

# TCR deposit -> count-matrix sample_file. IIH pool2 has no TCR library.
TCR_TO_SAMPLE_FILE = {
    "GSM8314112_IIH_pool_TCR.csv.gz": "GSM8314112_IIH_pool1.h5",
    "GSM8314114_ICANS1-1_TCR.csv.gz": "GSM8314114_ICANS1-1.h5",
    "GSM8314115_ICANS1-2_TCR.csv.gz": "GSM8314115_ICANS1-2.h5",
    "GSM8314116_ICANS1-3_TCR.csv.gz": "GSM8314116_ICANS1-3.h5",
    "GSM8314117_ICANS2_TCR.csv.gz": "GSM8314117_ICANS2.h5",
    "GSM8314118_ICANS3_TCR.csv.gz": "GSM8314118_ICANS3.h5",
    "GSM8314119_ICANS4_TCR.csv.gz": "GSM8314119_ICANS4.h5",
    "GSM8314120_ICANS5_TCR.csv.gz": "GSM8314120_ICANS5.h5",
}

T_LABELS = ["CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"]

# scRepertoire's default clonal size classes.
SIZE_BINS = [0, 1, 5, 20, 100, np.inf]
SIZE_LABELS = ["Single (1)", "Small (2-5)", "Medium (6-20)", "Large (21-100)", "Hyperexpanded (>100)"]


def load_contigs(tcr_dir: Path, logger) -> pd.DataFrame:
    """One row per cell barcode: paired CDR3 amino acid clonotype."""
    frames = []
    for fname, sample_file in TCR_TO_SAMPLE_FILE.items():
        path = tcr_dir / fname
        if not path.exists():
            logger.warning("missing TCR file %s", fname)
            continue
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            df = pd.read_csv(handle, low_memory=False)
        for col, want in (("is_cell", True), ("high_confidence", True), ("productive", True),
                          ("full_length", True)):
            if col in df.columns:
                vals = df[col]
                if vals.dtype == object:
                    vals = vals.astype(str).str.lower().isin(["true", "t", "yes", "1"])
                df = df[vals.fillna(False).astype(bool) == want]
        df = df[df["chain"].isin(["TRA", "TRB"])]
        df = df[df["cdr3"].notna() & (df["cdr3"] != "None")]
        df["sample_file"] = sample_file
        frames.append(df)
        logger.info("%s: %d productive TRA/TRB contigs, %d barcodes",
                    fname, len(df), df["barcode"].nunique())
    if not frames:
        raise SystemExit("no TCR contigs found")
    contigs = pd.concat(frames, ignore_index=True)

    # Keep the dominant contig per chain per cell (highest UMI), as scRepertoire does.
    contigs = contigs.sort_values("umis", ascending=False)
    top = contigs.drop_duplicates(subset=["sample_file", "barcode", "chain"], keep="first")
    wide = top.pivot_table(index=["sample_file", "barcode"], columns="chain",
                           values="cdr3", aggfunc="first").reset_index()
    for chain in ("TRA", "TRB"):
        if chain not in wide.columns:
            wide[chain] = np.nan
    wide["ctaa"] = wide["TRA"].fillna("NA") + "_" + wide["TRB"].fillna("NA")
    wide = wide[~((wide["TRA"].isna()) & (wide["TRB"].isna()))]
    wide["chain_status"] = np.where(wide["TRA"].notna() & wide["TRB"].notna(), "paired", "single")
    return wide


def chao1(counts: np.ndarray) -> float:
    s_obs = int((counts > 0).sum())
    f1 = int((counts == 1).sum())
    f2 = int((counts == 2).sum())
    if f2 > 0:
        return s_obs + (f1 ** 2) / (2 * f2)
    return s_obs + f1 * (f1 - 1) / 2


def diversity_stats(sizes: pd.Series) -> dict:
    counts = sizes.to_numpy(dtype=float)
    n = counts.sum()
    if n == 0:
        return {}
    p = counts / n
    shannon = float(-(p * np.log(p)).sum())
    s_obs = int(len(counts))
    evenness = shannon / np.log(s_obs) if s_obs > 1 else np.nan
    return {
        "n_cells_with_tcr": int(n),
        "n_clonotypes": s_obs,
        "chao1": float(chao1(counts)),
        "shannon": shannon,
        "normalised_shannon_evenness": float(evenness) if evenness == evenness else np.nan,
        "clonality_1_minus_evenness": float(1 - evenness) if evenness == evenness else np.nan,
        "inverse_simpson": float(1.0 / (p ** 2).sum()),
        "pct_cells_in_expanded_clones": float(100 * counts[counts >= 2].sum() / n),
        "pct_cells_in_large_clones": float(100 * counts[counts >= 6].sum() / n),
        "max_clone_size": int(counts.max()),
    }


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables = resolve("tables", cfg)
    logger = setup_logger("10_tcr", resolve("logs", cfg) / "10_tcr.log")
    rng = np.random.default_rng(cfg["project"]["seed"])

    import anndata as ad

    tcr_dir = project_root() / "data" / "raw" / "icans" / "tcr"
    contigs = load_contigs(tcr_dir, logger)
    logger.info("barcodes with a TCR: %d", len(contigs))

    adata = ad.read_h5ad(resolve("processed", cfg) / "icans_annotated.h5ad", backed="r")
    obs = adata.obs.copy()
    # obs_names look like AAACCTGAGCACCGTC-1-0; the raw 10x barcode is the first two fields.
    obs["barcode"] = ["-".join(str(name).split("-")[:2]) for name in obs.index]
    obs = obs.reset_index(names="cell_id")

    merged = obs.merge(contigs, on=["sample_file", "barcode"], how="left", validate="many_to_one")
    merged["has_tcr"] = merged["ctaa"].notna()
    logger.info("cells matched to a TCR: %d / %d (%.1f%%)",
                int(merged["has_tcr"].sum()), len(merged),
                100 * merged["has_tcr"].mean())

    t_cells = merged[merged["shared_label"].isin(T_LABELS)].copy()
    logger.info("T-lineage cells: %d, with TCR: %d (%.1f%%)",
                len(t_cells), int(t_cells["has_tcr"].sum()),
                100 * t_cells["has_tcr"].mean())

    # ---- clone sizes, computed within each sample (scRepertoire default) ----
    tcr_cells = t_cells[t_cells["has_tcr"]].copy()
    tcr_cells["clone_size"] = tcr_cells.groupby(["sample_id", "ctaa"], observed=True)["ctaa"].transform("size")
    tcr_cells["clone_size_class"] = pd.cut(tcr_cells["clone_size"], bins=SIZE_BINS, labels=SIZE_LABELS)
    tcr_cells["expanded"] = tcr_cells["clone_size"] >= 2

    cell_cols = ["cell_id", "sample_id", "patient_id", "condition", "timepoint", "shared_label",
                 "fine_label", "cxcr6_pos", "cxcr6_count", "TRA", "TRB", "ctaa", "chain_status",
                 "clone_size", "clone_size_class", "expanded"]
    tcr_cells[cell_cols].to_csv(tables / "10_tcr_cells.csv", index=False)

    # ---- per-sample repertoire summary ----
    rows = []
    for (sample, patient, condition, timepoint), sub in tcr_cells.groupby(
            ["sample_id", "patient_id", "condition", "timepoint"], observed=True):
        if sub.empty:
            continue
        sizes = sub.groupby("ctaa", observed=True).size()
        rec = {"sample_id": sample, "patient_id": patient, "condition": condition,
               "timepoint": timepoint, "n_T_cells": int(
                   (t_cells["sample_id"] == sample).sum()),
               "pct_T_cells_with_tcr": float(
                   100 * sub.shape[0] / max((t_cells["sample_id"] == sample).sum(), 1))}
        rec.update(diversity_stats(sizes))
        rows.append(rec)
    per_sample = pd.DataFrame(rows).sort_values(["condition", "sample_id"])
    per_sample.to_csv(tables / "10_tcr_per_sample.csv", index=False)
    logger.info("per-sample repertoire table:\n%s", per_sample.to_string(index=False))

    # ---- per-sample per-cell-type ----
    rows = []
    for (sample, condition, label), sub in tcr_cells.groupby(
            ["sample_id", "condition", "shared_label"], observed=True):
        if len(sub) < 10:
            continue
        sizes = sub.groupby("ctaa", observed=True).size()
        rec = {"sample_id": sample, "condition": condition, "shared_label": label}
        rec.update(diversity_stats(sizes))
        rows.append(rec)
    per_type = pd.DataFrame(rows)
    per_type.to_csv(tables / "10_tcr_per_sample_celltype.csv", index=False)

    # ---- onset vs control, sample level (Lu et al. compared Chao1 at onset) ----
    onset = per_sample[per_sample["timepoint"] == "onset"]
    control = per_sample[per_sample["timepoint"] == "control"]
    comparisons = []
    for metric in ["chao1", "shannon", "normalised_shannon_evenness", "clonality_1_minus_evenness",
                   "inverse_simpson", "pct_cells_in_expanded_clones", "pct_cells_in_large_clones",
                   "n_clonotypes", "max_clone_size"]:
        a = onset[metric].dropna().to_numpy(dtype=float)
        b = control[metric].dropna().to_numpy(dtype=float)
        if len(a) < 2 or len(b) < 2:
            continue
        try:
            u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        except ValueError:
            u, p = np.nan, np.nan
        comparisons.append({
            "metric": metric, "n_onset": len(a), "n_control": len(b),
            "onset_mean": float(a.mean()), "control_mean": float(b.mean()),
            "onset_median": float(np.median(a)), "control_median": float(np.median(b)),
            "delta_onset_minus_control": float(a.mean() - b.mean()),
            "mannwhitney_u": float(u), "p": float(p),
        })
    comp = pd.DataFrame(comparisons)
    if not comp.empty:
        comp["fdr"] = bh_fdr(comp["p"]).to_numpy()
    comp.to_csv(tables / "10_tcr_onset_vs_control.csv", index=False)
    logger.info("onset vs control:\n%s", comp.to_string(index=False))

    # ---- CXCR6+ vs CXCR6- within ICANS onset T cells, paired by patient ----
    onset_cells = tcr_cells[tcr_cells["timepoint"] == "onset"].copy()
    paired_rows = []
    for patient, sub in onset_cells.groupby("patient_id", observed=True):
        pos = sub[sub["cxcr6_pos"].astype(str).isin(["True", "1", "1.0"])]
        neg = sub[~sub["cxcr6_pos"].astype(str).isin(["True", "1", "1.0"])]
        if len(pos) < cfg["thresholds"]["min_cxcr6_cells_per_patient"] or len(neg) < 10:
            logger.info("patient %s dropped from paired CXCR6 TCR test (pos=%d neg=%d)",
                        patient, len(pos), len(neg))
            continue
        rec = {"patient_id": patient, "n_cxcr6_pos": len(pos), "n_cxcr6_neg": len(neg)}
        for arm, frame in (("pos", pos), ("neg", neg)):
            sizes = frame.groupby("ctaa", observed=True).size()
            stats_d = diversity_stats(sizes)
            for key in ("pct_cells_in_expanded_clones", "clonality_1_minus_evenness",
                        "chao1", "shannon", "inverse_simpson"):
                rec[f"{arm}_{key}"] = stats_d.get(key, np.nan)
        paired_rows.append(rec)
    paired = pd.DataFrame(paired_rows)
    paired.to_csv(tables / "10_tcr_cxcr6_paired.csv", index=False)

    paired_tests = []
    for key in ("pct_cells_in_expanded_clones", "clonality_1_minus_evenness", "chao1",
                "shannon", "inverse_simpson"):
        if paired.empty or f"pos_{key}" not in paired.columns:
            continue
        a = paired[f"pos_{key}"].astype(float)
        b = paired[f"neg_{key}"].astype(float)
        ok = a.notna() & b.notna()
        if ok.sum() < 3:
            continue
        try:
            w, p = stats.wilcoxon(a[ok], b[ok])
        except ValueError:
            w, p = np.nan, np.nan
        diff = (a[ok] - b[ok])
        n_pat = int(ok.sum())
        # With n patients the smallest attainable two-sided Wilcoxon p is 2/2**n.
        paired_tests.append({
            "metric": key, "n_patients": n_pat,
            "cxcr6_pos_mean": float(a[ok].mean()), "cxcr6_neg_mean": float(b[ok].mean()),
            "delta_pos_minus_neg": float(diff.mean()),
            "n_patients_lower_in_cxcr6_pos": int((diff < 0).sum()),
            "n_patients_higher_in_cxcr6_pos": int((diff > 0).sum()),
            "wilcoxon_stat": float(w), "p": float(p),
            "min_attainable_p_at_this_n": float(2 / (2 ** n_pat)),
        })
    paired_test_df = pd.DataFrame(paired_tests)
    paired_test_df.to_csv(tables / "10_tcr_cxcr6_paired_tests.csv", index=False)
    logger.info("CXCR6+ vs CXCR6- paired TCR tests:\n%s", paired_test_df.to_string(index=False))

    # ---- clonal size-class composition, for the figure ----
    comp_rows = []
    for (condition, label), sub in tcr_cells.groupby(["condition", "shared_label"], observed=True):
        if len(sub) < 20:
            continue
        frac = sub["clone_size_class"].value_counts(normalize=True)
        for cls in SIZE_LABELS:
            comp_rows.append({"condition": condition, "shared_label": label,
                              "clone_size_class": cls, "fraction": float(frac.get(cls, 0.0)),
                              "n_cells": int(len(sub))})
    pd.DataFrame(comp_rows).to_csv(tables / "10_tcr_size_class_composition.csv", index=False)

    summary = {
        "n_cells_total": int(len(merged)),
        "n_T_cells": int(len(t_cells)),
        "n_T_cells_with_tcr": int(len(tcr_cells)),
        "pct_T_cells_with_tcr": float(100 * len(tcr_cells) / max(len(t_cells), 1)),
        "samples_with_tcr": sorted(tcr_cells["sample_id"].astype(str).unique().tolist()),
        "note_iih_pool2": "GSE269379 has no TCR library for IIH pool2 (IIH4); it is absent here.",
        "onset_vs_control": comp.to_dict(orient="records"),
        "cxcr6_paired_tests": paired_test_df.to_dict(orient="records"),
        "per_sample": per_sample.to_dict(orient="records"),
        "clonotype_definition": "paired CDR3 amino acid sequence (TRA_TRB), dominant contig per chain per cell",
        "seed": int(cfg["project"]["seed"]),
    }
    write_json(tables / "10_tcr_summary.json", summary)
    logger.info("wrote 10_tcr_* tables")


if __name__ == "__main__":
    main()
