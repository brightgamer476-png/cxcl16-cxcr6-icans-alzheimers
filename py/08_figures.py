"""Assemble the three show figures from saved tables."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger
from functions.paths import ensure_dirs, load_config, resolve


def save(fig, path: Path, cfg) -> None:
    for ext in cfg["figures"]["formats"]:
        fig.savefig(path.with_suffix(f".{ext}"), dpi=cfg["figures"]["dpi"], bbox_inches="tight")
    plt.close(fig)


def cohort_caption(cfg) -> str:
    tables = resolve("tables", cfg)
    icans = pd.read_csv(tables / "icans_patient_cell_counts.csv")
    ad = pd.read_csv(tables / "ad_patient_cell_counts.csv")
    icans_onset = icans[icans["condition"].isin(["ICANS", "IIH"])] if "condition" in icans.columns else icans
    n_icans_p = icans_onset["patient_id"].nunique() if "patient_id" in icans_onset.columns else "NA"
    n_ad_p = ad["patient_id"].nunique() if "patient_id" in ad.columns else "NA"
    n_icans_c = int(icans_onset["n_cells"].sum()) if "n_cells" in icans_onset.columns else "NA"
    n_ad_c = int(ad["n_cells"].sum()) if "n_cells" in ad.columns else "NA"
    return (
        f"ICANS patients n={n_icans_p}, cells n={n_icans_c}; "
        f"AD patients n={n_ad_p}, cells n={n_ad_c}. "
        "DE: patient-level PyDESeq2. Transfer: patient-level Mann-Whitney on AUCell scores."
    )


def figure1(cfg) -> None:
    tables = resolve("tables", cfg)
    processed = resolve("processed", cfg)
    loc = pd.read_csv(tables / "cxcl16_cxcr6_localisation.csv")
    de = pd.read_csv(tables / "icans_pseudobulk_de.csv")
    icans = sc.read_h5ad(processed / "icans_annotated.h5ad")
    ad = sc.read_h5ad(processed / "ad_annotated.h5ad")

    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    for ax, adata, title in [(axes[0, 0], icans, "ICANS labels"), (axes[0, 1], ad, "AD labels")]:
        if "X_umap" in adata.obsm:
            sc.pl.umap(adata, color="shared_label", ax=ax, show=False, frameon=False, title=title)
        else:
            ax.set_axis_off()
    sc.pl.umap(icans, color="CXCR6", ax=axes[0, 2], show=False, frameon=False, title="ICANS CXCR6") if "X_umap" in icans.obsm else axes[0, 2].set_axis_off()

    pivot = loc.pivot_table(index="shared_label", columns=["dataset", "gene"], values="mean_expr")
    sns.heatmap(pivot, ax=axes[1, 0], cmap="mako")
    axes[1, 0].set_title("CXCL16 / CXCR6 by cell type")

    vol = de[de["shared_label"].isin(["CD4 TEM", "CD8 TEM", "CD4 T", "CD8 T"])].copy()
    if not vol.empty:
        vol["sig"] = (vol["padj"] <= cfg["thresholds"]["fdr"]) & (vol["log2FoldChange"].abs() >= cfg["thresholds"]["log2fc"])
        axes[1, 1].scatter(vol["log2FoldChange"], -np.log10(vol["pvalue"].clip(lower=1e-300)), c=np.where(vol["sig"], "#D55E00", "#999999"), s=8, alpha=0.7)
        axes[1, 1].axvline(cfg["thresholds"]["log2fc"], ls="--", c="black", lw=0.8)
        axes[1, 1].axvline(-cfg["thresholds"]["log2fc"], ls="--", c="black", lw=0.8)
        axes[1, 1].set_xlabel("log2FC ICANS vs IIH")
        axes[1, 1].set_ylabel("-log10 p")
        n_case = int(de["n_case_patients"].max()) if "n_case_patients" in de.columns else "NA"
        n_ctrl = int(de["n_control_patients"].max()) if "n_control_patients" in de.columns else "NA"
        axes[1, 1].set_title(f"ICANS T-cell DE\nPyDESeq2, patients {n_case} vs {n_ctrl}")
    gsea_path = tables / "gsea_results.csv"
    if gsea_path.exists():
        gsea = pd.read_csv(gsea_path)
        col = "NES" if "NES" in gsea.columns else gsea.columns[0]
        top = gsea.sort_values(col, ascending=False).head(12)
        name_col = "Term" if "Term" in top.columns else top.columns[0]
        axes[1, 2].barh(top[name_col].astype(str)[::-1], top[col][::-1], color="#0072B2")
        axes[1, 2].set_title("GSEA NES")
    else:
        axes[1, 2].set_axis_off()
    fig.suptitle("Figure 1. Setup and ICANS CXCR6 signature", fontsize=14)
    fig.text(0.01, 0.01, cohort_caption(cfg), fontsize=8)
    fig.tight_layout()
    save(fig, resolve("figures", cfg) / "figure1_setup_signature", cfg)


def figure2(cfg) -> None:
    tables = resolve("tables", cfg)
    figures = resolve("figures", cfg)
    focus = pd.read_csv(tables / "liana_focus_pairs.csv") if (tables / "liana_focus_pairs.csv").exists() else pd.DataFrame()
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    if not focus.empty:
        cx = focus[focus["pair"] == "CXCL16-CXCR6"].copy()
        cx = cx[cx["target"].isin(["CD8 TEM", "CD4 TEM", "Treg", "CD4 T"])]
        if not cx.empty:
            sns.barplot(data=cx, x="lrscore", y="source", hue="run", ax=axes[0, 0])
            axes[0, 0].set_title("CXCL16-CXCR6 to T cells\nLIANA+ rank aggregate, 400 cells/label")
            axes[0, 0].set_xlabel("LIANA lrscore")
        mag = "magnitude_rank" if "magnitude_rank" in focus.columns else focus.columns[-1]
        top = (
            focus[focus["pair"].isin(["CXCL16-CXCR6", "IL16-CD4", "CD40LG-ITGAM_ITGB2", "CD40LG-CD40"])]
            .sort_values(mag)
            .groupby(["run", "pair"], as_index=False)
            .first()
        )
        if not top.empty:
            top["score"] = -np.log10(top[mag].clip(lower=1e-6))
            sns.barplot(data=top, x="score", y="pair", hue="run", ax=axes[0, 1])
            axes[0, 1].set_title("Focus pairs, best rank per run")
            axes[0, 1].set_xlabel("-log10 magnitude rank")
    for ax, name, title in [
        (axes[1, 0], "dotplot_ligands_icans.png", "ICANS ligand/receptor expression"),
        (axes[1, 1], "dotplot_ligands_ad.png", "AD ligand/receptor expression"),
    ]:
        path = figures / name
        if path.exists():
            ax.imshow(plt.imread(path))
            ax.set_title(title)
        ax.set_axis_off()
    fig.suptitle("Figure 2. Communication", fontsize=14)
    fig.text(0.01, 0.01, cohort_caption(cfg) + " Dot plots: sender/receiver expression check.", fontsize=8)
    fig.tight_layout()
    save(fig, figures / "figure2_communication", cfg)


def figure3(cfg) -> None:
    tables = resolve("tables", cfg)
    scores = pd.read_csv(tables / "ad_signature_scores_patient.csv")
    if "method" in scores.columns:
        scores = scores[scores["method"] == "aucell"].copy()
    scores = scores[scores["signature"].isin(["core", "activation"])].copy()
    scatter = pd.read_csv(tables / "crossdisease_log2fc_scatter.csv") if (tables / "crossdisease_log2fc_scatter.csv").exists() else pd.DataFrame()
    deliverable = pd.read_csv(tables / "shared_distinct_deliverable.csv") if (tables / "shared_distinct_deliverable.csv").exists() else pd.DataFrame()

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    sns.boxplot(data=scores[scores["shared_label"] == "CD8 TEM"], x="condition", y="score", hue="signature", ax=axes[0])
    sns.stripplot(data=scores[scores["shared_label"] == "CD8 TEM"], x="condition", y="score", hue="signature", dodge=True, ax=axes[0], palette="dark:black", alpha=0.6, legend=False)
    n_cd8 = scores[scores["shared_label"] == "CD8 TEM"]["patient_id"].nunique()
    axes[0].set_title(f"AD CD8 TEM AUCell scores\npatients n={n_cd8}; Mann-Whitney")

    if not scatter.empty:
        sub = scatter[scatter["shared_label"].isin(["CD8 TEM", "CD8 T", "CD4 TEM"])]
        sns.scatterplot(data=sub, x="log2fc_icans", y="log2fc_ad", hue="shared_label", ax=axes[1], s=12, alpha=0.6)
        axes[1].axhline(0, c="black", lw=0.6)
        axes[1].axvline(0, c="black", lw=0.6)
        axes[1].set_title("ICANS vs AD log2FC\npatient-level PyDESeq2")
    else:
        axes[1].set_axis_off()

    if not deliverable.empty:
        counts = deliverable.groupby(["category", "feature_type"]).size().unstack(fill_value=0)
        counts.plot(kind="bar", ax=axes[2], color=["#009E73", "#0072B2"])
        axes[2].set_title("Shared / distinct counts")
        axes[2].tick_params(axis="x", rotation=20)
    else:
        axes[2].set_axis_off()
    fig.suptitle("Figure 3. Cross-disease transfer", fontsize=14)
    fig.text(0.01, 0.01, cohort_caption(cfg), fontsize=8)
    fig.tight_layout()
    save(fig, resolve("figures", cfg) / "figure3_crossdisease", cfg)


def write_show_sheet(cfg) -> None:
    tables = resolve("tables", cfg)
    transfer = json.loads((tables / "06_expected_vs_observed.json").read_text(encoding="utf-8"))
    cross = json.loads((tables / "07_crossdisease_summary.json").read_text(encoding="utf-8"))
    repro = json.loads((tables / "03_reproduction_checks.json").read_text(encoding="utf-8"))
    tier = json.loads((tables / "09_tier_a_summary.json").read_text(encoding="utf-8")) if (tables / "09_tier_a_summary.json").exists() else {}
    text = f"""# What to show

Open these files in VS Code or any image viewer.

## Figures

1. `results/figures/figure1_setup_signature.png`
2. `results/figures/figure2_communication.png`
3. `results/figures/figure3_crossdisease.png`
4. Companion confirmation plots: `dotplot_ligands_icans.png`, `dotplot_ligands_ad.png`

## Deliverable table

`results/tables/shared_distinct_deliverable.csv`

## What the run recovered

- Sanity gate passed: CXCL16 is myeloid in both datasets. CXCR6 is highest on T-lineage cells; AD also has high CXCR6 in unmapped MAIT/ILC/gdT cells.
- ICANS reproduction: CXCR6 is up in CD4 TEM and CD8 TEM.
- AD reproduction: CXCR6 is directionally up in CD8 TEM (log2FC {repro.get("ad_cxcr6", [{}])[0].get("log2FoldChange")}), without FDR significance.
- AD model: {repro.get("ad_design")}. ICANS model: {repro.get("icans_design")}.
- Transfer scoring: {transfer.get("scoring_method")}
- Transfer core delta in AD CD8 TEM: {transfer.get("core_delta_cd8_tem")}
- Transfer activation delta in AD CD8 TEM: {transfer.get("activation_delta_cd8_tem")}
- Core patient-level p: {transfer.get("core_patient_pvalue")}
- Module-score core delta: {transfer.get("module_core_delta_cd8_tem")}; p: {transfer.get("module_core_pvalue")}
- Shared genes: {cross.get("n_shared_genes")}; ICANS-only: {cross.get("n_icans_only")}; AD-only: {cross.get("n_ad_only")}
- Shared pathways: {cross.get("n_shared_pathways")}; shared ligand-receptor pairs: {cross.get("n_shared_lr")}
- Tier A median Spearman vs Piehl S4: {tier.get("median_spearman_s4")}
- Tier A CD8 TEM Spearman vs Piehl S5: {tier.get("cd8_tem_s5_spearman")}

## Expected vs observed

Expected before looking: core signature replicates in AD CD8 TEM; activation signature does not.

Observed: AUCell directions match that expectation. The patient-level p-values do not. The continuous module-score signature does not transfer. Report this as a pilot result.

## Limitations to say out loud

- This is a pilot / scoping analysis.
- Public ICANS files do not include per-patient age or sex.
- Communication uses LIANA+ on both diseases, including the CellChat scorer. R CellChat was not run.
- The count-threshold core signature has 7 genes and the activation signature has 1 gene. The module-score signature disagrees.
- AD patient-level DE recovered 1 FDR gene. Piehl used cell-level MAST.
- CellTypist recovered no non-classical monocytes in AD.
- No leave-one-out, bootstrap, Visium, NicheNet, or protein CXCL16.
"""
    (resolve("results", cfg) / "SHOW.md").write_text(text, encoding="utf-8")


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("figures", resolve("logs", cfg) / "08_figures.log")
    figure1(cfg)
    figure2(cfg)
    figure3(cfg)
    write_show_sheet(cfg)
    logger.info("figures written")


if __name__ == "__main__":
    main()
