"""Section 11.5: stability of the ICANS results under leave-one-patient-out and bootstrap.

With 5 ICANS and 4 IIH patients, a result that rests on one donor is the main
risk. This script refits the same pseudobulk models with (a) each patient
dropped in turn and (b) patients resampled with replacement, and reports how
often each gene and each signature member survives.

Inputs : data/processed/icans_annotated.h5ad
Outputs: results/tables/12_stability_*.csv / .json
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve
from functions.pseudobulk import aggregate_counts, run_deseq

warnings.filterwarnings("ignore")

T_LABELS = ["CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"]
DE_LABELS = ["CD4 TEM", "CD8 TEM", "Treg", "classical monocyte"]
N_BOOTSTRAP = 50
TOP_N = 100


def _sig(df: pd.DataFrame, fdr: float, lfc: float) -> set[str]:
    if df.empty:
        return set()
    ok = (df["padj"].fillna(1) <= fdr) & (df["log2FoldChange"].abs() >= lfc)
    return set(df.loc[ok, "gene"])


def _top(df: pd.DataFrame, n: int) -> set[str]:
    if df.empty:
        return set()
    return set(df.nsmallest(n, "pvalue")["gene"])


def disease_de_subset(adata, cfg, label: str, keep_patients, logger):
    """ICANS vs IIH DE for one cell type, restricted to the given patients."""
    sub = adata[(adata.obs["shared_label"] == label)
                & (adata.obs["condition"].isin(["ICANS", "IIH"]))
                & (adata.obs["patient_id"].isin(list(keep_patients)))].copy()
    if sub.n_obs == 0:
        return pd.DataFrame()
    counts, meta = aggregate_counts(sub, ["patient_id", "condition"],
                                    min_cells=cfg["thresholds"]["min_cells_per_group"])
    if meta.empty:
        return pd.DataFrame()
    if int((meta["condition"] == "ICANS").sum()) < 2 or int((meta["condition"] == "IIH").sum()) < 2:
        return pd.DataFrame()
    pct = np.asarray((sub.layers["counts"] > 0).mean(axis=0)).ravel()
    counts = counts.loc[:, pct >= cfg["thresholds"]["min_pct_expressed"]]
    try:
        return run_deseq(counts, meta, design_factors=["condition"],
                         contrast=("condition", "ICANS", "IIH"))
    except Exception as exc:
        logger.warning("DE failed for %s: %s", label, exc)
        return pd.DataFrame()


def cxcr6_contrast_subset(adata, cfg, patients, logger, relabel=None):
    """Paired CXCR6+ vs CXCR6- DE across the given patients (resampling allowed)."""
    onset = adata[(adata.obs["condition"] == "ICANS")
                  & (adata.obs["shared_label"].isin(T_LABELS))].copy()
    onset.obs["cxcr6_status"] = np.where(onset.obs["cxcr6_pos"], "CXCR6pos", "CXCR6neg")
    min_pos = cfg["thresholds"]["min_cxcr6_cells_per_patient"]

    blocks, metas = [], []
    for draw_i, patient in enumerate(patients):
        part = onset[onset.obs["patient_id"] == patient]
        if part.n_obs == 0:
            continue
        counts, meta = aggregate_counts(part, ["patient_id", "cxcr6_status"], min_cells=min_pos)
        if meta.empty or meta["cxcr6_status"].nunique() < 2:
            continue
        tag = f"{patient}_r{draw_i}" if relabel else str(patient)
        meta = meta.copy()
        meta["patient_id"] = tag
        meta.index = [f"{tag}|{s}" for s in meta["cxcr6_status"]]
        counts.index = meta.index
        blocks.append(counts)
        metas.append(meta)
    if len(metas) < 2:
        return pd.DataFrame()
    counts = pd.concat(blocks)
    meta = pd.concat(metas)
    if meta["patient_id"].nunique() < 2:
        return pd.DataFrame()
    try:
        return run_deseq(counts, meta, design_factors=["patient_id", "cxcr6_status"],
                         contrast=("cxcr6_status", "CXCR6pos", "CXCR6neg"))
    except Exception as exc:
        logger.warning("CXCR6 contrast failed for %s: %s", list(patients), exc)
        return pd.DataFrame()


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables = resolve("tables", cfg)
    logger = setup_logger("12_stability", resolve("logs", cfg) / "12_stability.log")
    rng = np.random.default_rng(cfg["project"]["seed"])
    fdr_t = cfg["thresholds"]["fdr"]
    lfc_t = cfg["thresholds"]["log2fc"]

    icans = sc.read_h5ad(resolve("processed", cfg) / "icans_annotated.h5ad")
    core = pd.read_json(tables / "signatures.json", typ="series")["core"]
    activation = pd.read_json(tables / "signatures.json", typ="series")["activation"]
    signature_genes = list(core) + list(activation)
    logger.info("signature under test: %s", signature_genes)

    # =================== 1. leave-one-patient-out, disease DE ===================
    all_patients = sorted(icans.obs.loc[icans.obs["condition"].isin(["ICANS", "IIH"]),
                                        "patient_id"].astype(str).unique())
    logger.info("patients: %s", all_patients)

    lopo_rows, gene_counts = [], {}
    for label in DE_LABELS:
        full = disease_de_subset(icans, cfg, label, all_patients, logger)
        if full.empty:
            logger.info("%s: no full-cohort DE, skipped", label)
            continue
        full_sig, full_top = _sig(full, fdr_t, lfc_t), _top(full, TOP_N)
        gene_counts[label] = {g: 0 for g in full_sig}
        n_runs = 0
        for drop in all_patients:
            keep = [p for p in all_patients if p != drop]
            res = disease_de_subset(icans, cfg, label, keep, logger)
            if res.empty:
                lopo_rows.append({"analysis": "disease_de", "shared_label": label,
                                  "dropped_patient": drop, "ran": False})
                continue
            n_runs += 1
            sig, top = _sig(res, fdr_t, lfc_t), _top(res, TOP_N)
            for g in sig & full_sig:
                gene_counts[label][g] += 1
            merged = full[["gene", "log2FoldChange"]].merge(
                res[["gene", "log2FoldChange"]], on="gene", suffixes=("_full", "_lopo"))
            rho = merged["log2FoldChange_full"].corr(merged["log2FoldChange_lopo"], method="spearman")
            lopo_rows.append({
                "analysis": "disease_de", "shared_label": label, "dropped_patient": drop,
                "ran": True, "n_sig_full": len(full_sig), "n_sig_lopo": len(sig),
                "jaccard_sig": len(sig & full_sig) / max(len(sig | full_sig), 1),
                "top100_retained_frac": len(top & full_top) / max(len(full_top), 1),
                "spearman_log2fc_vs_full": float(rho) if rho == rho else np.nan,
            })
        logger.info("%s: %d/%d LOPO runs, %d full-cohort FDR genes",
                    label, n_runs, len(all_patients), len(full_sig))
        if n_runs:
            rates = pd.DataFrame({
                "shared_label": label,
                "gene": list(gene_counts[label].keys()),
                "n_lopo_runs": n_runs,
                "n_runs_retained": list(gene_counts[label].values()),
            })
            rates["retention_rate"] = rates["n_runs_retained"] / rates["n_lopo_runs"]
            rates.to_csv(tables / f"12_stability_lopo_genes_{label.replace(' ', '_')}.csv",
                         index=False)

    lopo_df = pd.DataFrame(lopo_rows)
    lopo_df.to_csv(tables / "12_stability_lopo_disease_de.csv", index=False)
    if not lopo_df.empty and "top100_retained_frac" in lopo_df:
        logger.info("LOPO disease DE summary:\n%s",
                    lopo_df.groupby("shared_label")[
                        ["top100_retained_frac", "spearman_log2fc_vs_full", "jaccard_sig"]
                    ].mean().to_string())

    # =================== 2. leave-one-patient-out, CXCR6 signature ===================
    onset_patients = sorted(icans.obs.loc[icans.obs["condition"] == "ICANS",
                                          "patient_id"].astype(str).unique())
    full_cx = cxcr6_contrast_subset(icans, cfg, onset_patients, logger)
    full_cx_sig = _sig(full_cx, fdr_t, lfc_t)
    logger.info("full CXCR6 contrast: %d patients, %d FDR genes",
                len(onset_patients), len(full_cx_sig))

    sig_rows = []
    sig_hits = {g: 0 for g in signature_genes}
    n_sig_runs = 0
    for drop in onset_patients:
        keep = [p for p in onset_patients if p != drop]
        res = cxcr6_contrast_subset(icans, cfg, keep, logger)
        if res.empty:
            sig_rows.append({"dropped_patient": drop, "ran": False})
            continue
        n_sig_runs += 1
        sig = _sig(res, fdr_t, lfc_t)
        for g in signature_genes:
            if g in sig:
                sig_hits[g] += 1
        row = {"dropped_patient": drop, "ran": True, "n_patients": len(keep),
               "n_sig_genes": len(sig),
               "jaccard_vs_full": len(sig & full_cx_sig) / max(len(sig | full_cx_sig), 1),
               "n_signature_genes_retained": sum(1 for g in signature_genes if g in sig)}
        for g in signature_genes:
            sub = res[res["gene"] == g]
            row[f"{g}_log2FC"] = float(sub["log2FoldChange"].iloc[0]) if len(sub) else np.nan
            row[f"{g}_padj"] = float(sub["padj"].iloc[0]) if len(sub) else np.nan
        sig_rows.append(row)
    lopo_sig = pd.DataFrame(sig_rows)
    lopo_sig.to_csv(tables / "12_stability_lopo_signature.csv", index=False)

    # =================== 3. bootstrap the CXCR6 contrast ===================
    boot_hits = {g: 0 for g in signature_genes}
    boot_rows = []
    n_boot_ok = 0
    for b in range(N_BOOTSTRAP):
        draw = rng.choice(onset_patients, size=len(onset_patients), replace=True)
        res = cxcr6_contrast_subset(icans, cfg, draw, logger, relabel=True)
        if res.empty:
            continue
        n_boot_ok += 1
        sig = _sig(res, fdr_t, lfc_t)
        for g in signature_genes:
            if g in sig:
                boot_hits[g] += 1
        rec = {"bootstrap": b, "patients": "|".join(map(str, draw)), "n_sig_genes": len(sig),
               "n_signature_genes_retained": sum(1 for g in signature_genes if g in sig)}
        for g in signature_genes:
            sub = res[res["gene"] == g]
            rec[f"{g}_log2FC"] = float(sub["log2FoldChange"].iloc[0]) if len(sub) else np.nan
        boot_rows.append(rec)
        if (b + 1) % 10 == 0:
            logger.info("bootstrap %d/%d done", b + 1, N_BOOTSTRAP)
    boot_df = pd.DataFrame(boot_rows)
    boot_df.to_csv(tables / "12_stability_bootstrap_signature.csv", index=False)

    # =================== 4. per-gene stability table ===================
    rows = []
    for g in signature_genes:
        lfc_col = f"{g}_log2FC"
        boot_lfc = boot_df[lfc_col].dropna() if lfc_col in boot_df else pd.Series(dtype=float)
        rows.append({
            "gene": g,
            "signature": "core" if g in list(core) else "activation",
            "in_full_cohort_fdr_set": g in full_cx_sig,
            "lopo_runs": n_sig_runs,
            "lopo_retained": sig_hits[g],
            "lopo_retention_rate": sig_hits[g] / n_sig_runs if n_sig_runs else np.nan,
            "bootstrap_runs": n_boot_ok,
            "bootstrap_retained": boot_hits[g],
            "bootstrap_selection_frequency": boot_hits[g] / n_boot_ok if n_boot_ok else np.nan,
            "bootstrap_log2FC_mean": float(boot_lfc.mean()) if len(boot_lfc) else np.nan,
            "bootstrap_log2FC_ci_low": float(np.percentile(boot_lfc, 2.5)) if len(boot_lfc) > 3 else np.nan,
            "bootstrap_log2FC_ci_high": float(np.percentile(boot_lfc, 97.5)) if len(boot_lfc) > 3 else np.nan,
            "bootstrap_frac_same_sign": float((boot_lfc > 0).mean()) if len(boot_lfc) else np.nan,
        })
    gene_stab = pd.DataFrame(rows).sort_values(
        ["signature", "bootstrap_selection_frequency"], ascending=[True, False])
    gene_stab.to_csv(tables / "12_stability_signature_genes.csv", index=False)
    logger.info("signature gene stability:\n%s", gene_stab.to_string(index=False))

    summary = {
        "n_bootstrap_requested": N_BOOTSTRAP,
        "n_bootstrap_converged": n_boot_ok,
        "n_lopo_signature_runs": n_sig_runs,
        "icans_onset_patients": onset_patients,
        "all_patients": all_patients,
        "full_cohort_cxcr6_fdr_genes": len(full_cx_sig),
        "signature_genes": signature_genes,
        "gene_stability": gene_stab.to_dict(orient="records"),
        "disease_de_lopo_mean": (
            lopo_df.groupby("shared_label")[
                ["top100_retained_frac", "spearman_log2fc_vs_full", "jaccard_sig"]
            ].mean().reset_index().to_dict(orient="records")
            if not lopo_df.empty and "top100_retained_frac" in lopo_df else []),
        "interpretation": (
            "retention_rate is the fraction of leave-one-patient-out refits in which the gene "
            "stays FDR-significant; bootstrap_selection_frequency is the same over patient "
            "resamples. Values well below 1 mean the gene depends on particular donors."),
        "seed": int(cfg["project"]["seed"]),
    }
    write_json(tables / "12_stability_summary.json", summary)
    logger.info("wrote 12_stability_* tables")


if __name__ == "__main__":
    main()
