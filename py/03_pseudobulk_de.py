"""Pseudobulk differential expression and differential abundance."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import bh_fdr, setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve
from functions.pseudobulk import aggregate_counts, run_deseq


def abundance_table(adata, condition_a: str, condition_b: str) -> pd.DataFrame:
    obs = adata.obs[adata.obs["condition"].isin([condition_a, condition_b])].copy()
    counts = obs.groupby(["patient_id", "condition", "shared_label"], observed=True).size().rename("n").reset_index()
    totals = obs.groupby(["patient_id", "condition"], observed=True).size().rename("total").reset_index()
    merged = counts.merge(totals, on=["patient_id", "condition"])
    merged["prop"] = merged["n"] / merged["total"]
    rows = []
    for label, sub in merged.groupby("shared_label"):
        a = sub.loc[sub["condition"] == condition_a, "prop"]
        b = sub.loc[sub["condition"] == condition_b, "prop"]
        if len(a) < 2 or len(b) < 2:
            continue
        stat = stats.mannwhitneyu(a, b, alternative="two-sided")
        rows.append(
            {
                "shared_label": label,
                "mean_prop_case": float(a.mean()),
                "mean_prop_control": float(b.mean()),
                "log2fc": float(np.log2((a.mean() + 1e-6) / (b.mean() + 1e-6))),
                "pvalue": float(stat.pvalue),
                "n_case": int(len(a)),
                "n_control": int(len(b)),
            }
        )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["fdr"] = bh_fdr(out["pvalue"])
    return out


def de_by_label(adata, cfg, case: str, control: str, covariates: bool, logger, tag: str) -> pd.DataFrame:
    work = adata[adata.obs["condition"].isin([case, control])].copy()
    work = work[work.obs["shared_label"].isin(cfg["shared_labels"])].copy()
    results = []
    min_cells = cfg["thresholds"]["min_cells_per_group"]
    min_pct = cfg["thresholds"]["min_pct_expressed"]
    for label in cfg["shared_labels"]:
        sub = work[work.obs["shared_label"] == label].copy()
        if sub.n_obs == 0:
            continue
        counts, meta = aggregate_counts(sub, ["patient_id", "condition"], min_cells=min_cells)
        if meta.empty:
            logger.info("%s %s: no pseudobulk groups", tag, label)
            continue
        n_case = int((meta["condition"] == case).sum())
        n_ctrl = int((meta["condition"] == control).sum())
        if n_case < 2 or n_ctrl < 2:
            logger.info("%s %s: too few patients case=%s control=%s", tag, label, n_case, n_ctrl)
            continue
        # gene filter: expressed in >= min_pct of cells of this type
        x = sub.layers["counts"]
        pct = np.asarray((x > 0).mean(axis=0)).ravel()
        keep = pct >= min_pct
        counts = counts.loc[:, keep]
        design = ["condition"]
        continuous = []
        contrast_meta = meta.copy()
        if covariates:
            # attach patient-level age/sex
            patient_meta = (
                sub.obs.groupby("patient_id")[["age", "sex"]].first()
            )
            contrast_meta = contrast_meta.join(patient_meta, on="patient_id")
            if contrast_meta["age"].notna().all() and contrast_meta["sex"].nunique() > 1:
                design = ["condition", "sex", "age"]
                continuous = ["age"]
        logger.info("%s %s design=%s continuous=%s case=%s control=%s", tag, label, design, continuous, n_case, n_ctrl)
        try:
            res = run_deseq(
                counts,
                contrast_meta,
                design_factors=design,
                continuous=continuous,
                contrast=("condition", case, control),
            )
        except Exception as exc:
            logger.warning("%s %s DE failed: %s", tag, label, exc)
            continue
        res["shared_label"] = label
        res["dataset"] = tag
        res["n_case_patients"] = n_case
        res["n_control_patients"] = n_ctrl
        res["design"] = "+".join(design)
        if "lfcSE" in res.columns:
            res["ci_low"] = res["log2FoldChange"] - 1.96 * res["lfcSE"]
            res["ci_high"] = res["log2FoldChange"] + 1.96 * res["lfcSE"]
        results.append(res)
        logger.info("%s %s DE genes=%s", tag, label, len(res))
    if not results:
        return pd.DataFrame()
    out = pd.concat(results, ignore_index=True)
    # BH across genes and cell types
    out["padj_global"] = bh_fdr(out["pvalue"])
    return out


MODULE_GENES = ["CXCR6", "ITGAE", "CD69", "ITGA1", "CXCR3", "CCR5", "ZNF683", "RGS1"]


def add_cxcr6_module(adata) -> None:
    present = [g for g in MODULE_GENES if g in adata.var_names]
    if not present:
        adata.obs["cxcr6_module"] = 0.0
        return
    sc.tl.score_genes(adata, present, score_name="cxcr6_module", random_state=42)


def cxcr6_contrast(adata, cfg, logger, status_col: str = "cxcr6_status", contrast_name: str = "CXCR6pos_vs_CXCR6neg") -> tuple[pd.DataFrame, pd.DataFrame]:
    onset = adata[adata.obs["condition"] == "ICANS"].copy()
    tlabels = ["CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"]
    onset = onset[onset.obs["shared_label"].isin(tlabels)].copy()
    if status_col == "cxcr6_status":
        onset.obs["cxcr6_status"] = np.where(onset.obs["cxcr6_pos"], "CXCR6pos", "CXCR6neg")
        pos_name, neg_name = "CXCR6pos", "CXCR6neg"
    else:
        add_cxcr6_module(onset)
        med = onset.obs.groupby("patient_id")["cxcr6_module"].transform("median")
        onset.obs[status_col] = np.where(onset.obs["cxcr6_module"] >= med, "MODULEhigh", "MODULElow")
        pos_name, neg_name = "MODULEhigh", "MODULElow"
    min_pos = cfg["thresholds"]["min_cxcr6_cells_per_patient"]
    keep_patients = (
        onset.obs[onset.obs[status_col] == pos_name]
        .groupby("patient_id")
        .size()
    )
    keep_patients = keep_patients[keep_patients >= min_pos].index
    dropped = sorted(set(onset.obs["patient_id"]) - set(keep_patients))
    logger.info("%s kept patients=%s dropped=%s", contrast_name, list(keep_patients), dropped)
    onset = onset[onset.obs["patient_id"].isin(keep_patients)].copy()
    counts, meta = aggregate_counts(onset, ["patient_id", status_col], min_cells=min_pos)
    both = meta.groupby("patient_id")[status_col].nunique()
    both = both[both == 2].index
    meta = meta[meta["patient_id"].isin(both)]
    counts = counts.loc[meta.index]
    report = pd.DataFrame(
        {
            "patient_id": list(keep_patients),
            "n_positive": [int(((onset.obs["patient_id"] == p) & (onset.obs[status_col] == pos_name)).sum()) for p in keep_patients],
            "contrast": contrast_name,
        }
    )
    if len(both) < 2:
        logger.warning("%s has fewer than 2 paired patients", contrast_name)
        return pd.DataFrame(), report
    res = run_deseq(
        counts,
        meta,
        design_factors=["patient_id", status_col],
        contrast=(status_col, pos_name, neg_name),
    )
    res["contrast"] = contrast_name
    if "lfcSE" in res.columns:
        res["ci_low"] = res["log2FoldChange"] - 1.96 * res["lfcSE"]
        res["ci_high"] = res["log2FoldChange"] + 1.96 * res["lfcSE"]
    return res, report


def dysregulation_rank(de: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for label, sub in de.groupby("shared_label"):
        rows.append(
            {
                "shared_label": label,
                "n_genes": int(len(sub)),
                "n_nominal_p05": int((sub["pvalue"] < 0.05).sum()),
                "n_fdr": int(((sub["padj"].fillna(1) <= 0.05) & (sub["log2FoldChange"].abs() >= 0.25)).sum()),
                "median_abs_log2fc": float(sub["log2FoldChange"].abs().median()),
            }
        )
    out = pd.DataFrame(rows).sort_values(["n_nominal_p05", "median_abs_log2fc"], ascending=False)
    out["rank_nominal"] = np.arange(1, len(out) + 1)
    return out


def patient_gene_test(adata, gene: str, label: str, case: str, control: str) -> dict:
    if gene not in adata.var_names:
        return {"gene": gene, "shared_label": label, "missing": True}
    sub = adata[(adata.obs["shared_label"] == label) & (adata.obs["condition"].isin([case, control]))].copy()
    values = sub[:, gene].X
    arr = np.asarray(values.todense()).ravel() if hasattr(values, "todense") else np.asarray(values).ravel()
    tmp = sub.obs[["patient_id", "condition"]].copy()
    tmp["expr"] = arr
    pt = tmp.groupby(["patient_id", "condition"], observed=True)["expr"].mean().reset_index()
    a = pt.loc[pt["condition"] == case, "expr"]
    b = pt.loc[pt["condition"] == control, "expr"]
    if len(a) < 2 or len(b) < 2:
        return {"gene": gene, "shared_label": label, "n_case": int(len(a)), "n_control": int(len(b)), "pvalue": np.nan}
    stat = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "gene": gene,
        "shared_label": label,
        "n_case": int(len(a)),
        "n_control": int(len(b)),
        "mean_case": float(a.mean()),
        "mean_control": float(b.mean()),
        "delta": float(a.mean() - b.mean()),
        "pvalue": float(stat.pvalue),
        "test": "patient-level Mann-Whitney on mean log-normalised expression",
    }


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("de", resolve("logs", cfg) / "03_pseudobulk_de.log")
    processed = resolve("processed", cfg)
    tables = resolve("tables", cfg)

    icans = sc.read_h5ad(processed / "icans_annotated.h5ad")
    ad = sc.read_h5ad(processed / "ad_annotated.h5ad")

    icans_de = de_by_label(icans, cfg, case="ICANS", control="IIH", covariates=False, logger=logger, tag="ICANS")
    ad_de = de_by_label(ad, cfg, case="MCI/AD", control="Healthy", covariates=True, logger=logger, tag="AD")
    icans_de.to_csv(tables / "icans_pseudobulk_de.csv", index=False)
    ad_de.to_csv(tables / "ad_pseudobulk_de.csv", index=False)

    icans_ab = abundance_table(icans[icans.obs["condition"].isin(["ICANS", "IIH"])], "ICANS", "IIH")
    ad_ab = abundance_table(ad, "MCI/AD", "Healthy")
    icans_ab.to_csv(tables / "icans_abundance.csv", index=False)
    ad_ab.to_csv(tables / "ad_abundance.csv", index=False)

    cx_de, cx_report = cxcr6_contrast(icans, cfg, logger)
    cx_de.to_csv(tables / "icans_cxcr6pos_vs_neg_de.csv", index=False)
    cx_report.to_csv(tables / "icans_cxcr6_patient_counts.csv", index=False)

    cx_mod, cx_mod_report = cxcr6_contrast(
        icans,
        cfg,
        logger,
        status_col="cxcr6_module_status",
        contrast_name="CXCR6module_high_vs_low",
    )
    cx_mod.to_csv(tables / "icans_cxcr6_module_high_vs_low_de.csv", index=False)
    cx_mod_report.to_csv(tables / "icans_cxcr6_module_patient_counts.csv", index=False)

    ad_rank = dysregulation_rank(ad_de) if not ad_de.empty else pd.DataFrame()
    icans_rank = dysregulation_rank(icans_de) if not icans_de.empty else pd.DataFrame()
    if not ad_rank.empty:
        ad_rank.to_csv(tables / "ad_dysregulation_rank.csv", index=False)
    if not icans_rank.empty:
        icans_rank.to_csv(tables / "icans_dysregulation_rank.csv", index=False)

    patient_checks = []
    for gene, label in [
        ("CXCR6", "CD8 TEM"),
        ("CXCR6", "Treg"),
        ("FOXP3", "Treg"),
        ("IL32", "Treg"),
        ("APOC1", "classical monocyte"),
        ("CXCL16", "classical monocyte"),
    ]:
        patient_checks.append(patient_gene_test(ad, gene, label, "MCI/AD", "Healthy"))
    pd.DataFrame(patient_checks).to_csv(tables / "ad_patient_gene_checks.csv", index=False)

    repro = {
        "icans_design": "~ condition",
        "ad_design": "~ condition + sex + age, age centered and scaled",
        "icans_covariates_available": False,
        "ad_counts_rounded_to_integer": True,
        "ad_nonclassical_monocytes_recovered": bool((ad.obs["shared_label"] == "non-classical monocyte").any()),
    }
    if not icans_de.empty and "CXCR6" in set(icans_de["gene"]):
        hit = icans_de[icans_de["gene"] == "CXCR6"][["shared_label", "log2FoldChange", "padj", "padj_global"]]
        repro["icans_cxcr6"] = hit.to_dict(orient="records")
        repro["icans_cxcr6_up_in_tem"] = bool((hit.loc[hit["shared_label"].isin(["CD4 TEM", "CD8 TEM"]), "log2FoldChange"] > 0).any())
    if not ad_de.empty and "CXCR6" in set(ad_de["gene"]):
        cols = [c for c in ["shared_label", "log2FoldChange", "pvalue", "padj", "padj_global", "ci_low", "ci_high"] if c in ad_de.columns]
        hit = ad_de[ad_de["gene"] == "CXCR6"][cols]
        repro["ad_cxcr6"] = hit.to_dict(orient="records")
        cd8 = hit[hit["shared_label"].isin(["CD8 T", "CD8 TEM"])]
        repro["ad_cxcr6_up_in_cd8"] = bool((cd8["log2FoldChange"] > 0).any()) if not cd8.empty else False
        repro["ad_n_fdr_hits"] = int(((ad_de["padj"].fillna(1) <= 0.05) & (ad_de["log2FoldChange"].abs() >= 0.25)).sum())
    if not ad_rank.empty:
        top = set(ad_rank.head(3)["shared_label"])
        repro["ad_top3_nominal_types"] = ad_rank.head(3)["shared_label"].tolist()
        repro["ad_treg_or_monocyte_in_top3"] = bool(top & {"Treg", "classical monocyte", "non-classical monocyte"})
        repro["ad_reproduction_fdr_pass"] = bool(repro.get("ad_n_fdr_hits", 0) > 1 and repro.get("ad_cxcr6_up_in_cd8"))
        repro["ad_reproduction_note"] = (
            "Patient-level PyDESeq2 is more conservative than Piehl cell-level MAST. "
            "Directional CXCR6 recovery is required; FDR recovery of the published cell-level hits is not expected at this sample size."
        )
    write_json(tables / "03_reproduction_checks.json", repro)
    logger.info("DE step complete")


if __name__ == "__main__":
    main()
