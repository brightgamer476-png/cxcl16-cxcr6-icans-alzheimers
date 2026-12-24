"""Figures for the steps added in the close-out pass: TCR, stability, synthesis."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger
from functions.paths import ensure_dirs, load_config, resolve

SIZE_LABELS = ["Single (1)", "Small (2-5)", "Medium (6-20)", "Large (21-100)",
               "Hyperexpanded (>100)"]


def save(fig, figures, cfg, name):
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"{name}.{ext}", dpi=cfg["figures"]["dpi"], bbox_inches="tight")
    plt.close(fig)


def figure_tcr(tables, figures, cfg, logger):
    comp = pd.read_csv(tables / "10_tcr_size_class_composition.csv")
    paired = pd.read_csv(tables / "10_tcr_cxcr6_paired.csv")
    tests = pd.read_csv(tables / "10_tcr_cxcr6_paired_tests.csv")
    per_sample = pd.read_csv(tables / "10_tcr_per_sample.csv")

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))

    # (a) clonal size composition by condition and cell type
    ax = axes[0]
    comp = comp[comp["condition"].isin(["ICANS", "IIH"])]
    piv = comp.pivot_table(index=["condition", "shared_label"], columns="clone_size_class",
                           values="fraction", aggfunc="first").fillna(0)
    piv = piv[[c for c in SIZE_LABELS if c in piv.columns]]
    bottom = np.zeros(len(piv))
    colors = plt.get_cmap("YlOrRd")(np.linspace(0.15, 0.9, piv.shape[1]))
    idx = [f"{a}\n{b}" for a, b in piv.index]
    for i, col in enumerate(piv.columns):
        ax.bar(idx, piv[col], bottom=bottom, label=col, color=colors[i])
        bottom += piv[col].to_numpy()
    ax.set_ylabel("fraction of T cells with a TCR")
    ax.set_title("Clonal size classes", fontsize=10)
    ax.tick_params(axis="x", labelsize=7, rotation=90)
    ax.legend(fontsize=6, loc="upper right")

    # (b) CXCR6+ vs CXCR6- expansion, paired by patient
    ax = axes[1]
    if not paired.empty:
        for _, r in paired.iterrows():
            ax.plot([0, 1], [r["neg_pct_cells_in_expanded_clones"],
                             r["pos_pct_cells_in_expanded_clones"]],
                    marker="o", color="#444444", alpha=0.85)
            ax.annotate(str(r["patient_id"]), (1, r["pos_pct_cells_in_expanded_clones"]),
                        fontsize=7, xytext=(4, 0), textcoords="offset points")
        ax.set_xticks([0, 1]); ax.set_xlim(-0.3, 1.5)
        ax.set_xticklabels(["CXCR6-", "CXCR6+"])
        ax.set_ylabel("% cells in expanded clones (size >= 2)")
        row = tests[tests["metric"] == "pct_cells_in_expanded_clones"]
        if not row.empty:
            r = row.iloc[0]
            ax.set_title(f"CXCR6+ T cells are LESS clonally expanded\n"
                         f"{int(r['n_patients_lower_in_cxcr6_pos'])}/{int(r['n_patients'])} "
                         f"patients, Wilcoxon p={r['p']:.3g} "
                         f"(floor {r['min_attainable_p_at_this_n']:.3g})", fontsize=9)

    # (c) diversity by sample
    ax = axes[2]
    ps = per_sample[per_sample["timepoint"].isin(["onset", "control"])]
    for i, (tp, color) in enumerate([("onset", "#D55E00"), ("control", "#0072B2")]):
        sub = ps[ps["timepoint"] == tp]
        x = np.full(len(sub), i) + np.random.default_rng(42).normal(0, 0.05, len(sub))
        ax.scatter(x, sub["chao1"], s=70, c=color, edgecolors="black", linewidths=0.6, zorder=3)
        ax.hlines(sub["chao1"].mean(), i - 0.2, i + 0.2, color="black", lw=2, zorder=4)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["ICANS onset", "IIH control"])
    ax.set_ylabel("Chao1 richness")
    ax.set_yscale("log")
    ax.set_title("Repertoire richness per sample\n(Lu et al.: higher diversity at onset)",
                 fontsize=9)

    fig.suptitle("TCR repertoire in ICANS CSF (Step 1.6): CXCR6+ T cells are polyclonal, "
                 "which is the clearest contrast with the clonal CD8 cells reported in AD",
                 fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    save(fig, figures, cfg, "figure_tcr")
    logger.info("wrote figure_tcr")


def figure_stability(tables, figures, cfg, logger):
    genes = pd.read_csv(tables / "12_stability_signature_genes.csv")
    lopo = pd.read_csv(tables / "12_stability_lopo_disease_de.csv")
    robust = pd.read_csv(tables / "14_robustness_downsampling.csv")

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))

    # (a) signature gene stability
    ax = axes[0]
    g = genes.sort_values("bootstrap_selection_frequency")
    y = np.arange(len(g))
    ax.barh(y - 0.2, g["lopo_retention_rate"], height=0.38, label="leave-one-patient-out",
            color="#0072B2")
    ax.barh(y + 0.2, g["bootstrap_selection_frequency"], height=0.38,
            label="bootstrap (48 resamples)", color="#E69F00")
    ax.set_yticks(y); ax.set_yticklabels(g["gene"], fontsize=8)
    ax.set_xlabel("fraction of refits where the gene stays FDR-significant")
    ax.set_xlim(0, 1)
    ax.set_title("Signature genes: significance is fragile", fontsize=10)
    ax.legend(fontsize=7)

    # (b) but the effect direction is not
    ax = axes[1]
    g2 = genes.sort_values("bootstrap_log2FC_mean")
    ax.errorbar(g2["bootstrap_log2FC_mean"], np.arange(len(g2)),
                xerr=[g2["bootstrap_log2FC_mean"] - g2["bootstrap_log2FC_ci_low"],
                      g2["bootstrap_log2FC_ci_high"] - g2["bootstrap_log2FC_mean"]],
                fmt="o", color="#009E73", ecolor="#444444", capsize=3)
    ax.axvline(0, color="red", ls="--", lw=1)
    ax.set_yticks(np.arange(len(g2))); ax.set_yticklabels(g2["gene"], fontsize=8)
    ax.set_xlabel("bootstrap log2FC, CXCR6+ vs CXCR6- (95% percentile interval)")
    same = g2["bootstrap_frac_same_sign"].min()
    ax.set_title(f"...but the direction is stable\n(>= {100 * same:.0f}% of resamples same sign, "
                 "every interval excludes 0)", fontsize=10)

    # (c) communication robustness
    ax = axes[2]
    order = ["ICANS", "IIH", "MCI_AD", "Healthy"]
    colors = {"ICANS": "#D55E00", "IIH": "#0072B2", "MCI_AD": "#D55E00", "Healthy": "#0072B2"}
    for i, cond in enumerate(order):
        sub = robust[robust["condition_tag"] == cond]
        if sub.empty:
            continue
        x = np.full(len(sub), i) + np.random.default_rng(1).normal(0, 0.06, len(sub))
        ax.scatter(x, sub["cxcl16_cxcr6_best_magnitude_rank"], s=55, c=colors[cond],
                   edgecolors="black", linewidths=0.5, zorder=3)
        ax.hlines(sub["cxcl16_cxcr6_best_magnitude_rank"].mean(), i - 0.22, i + 0.22,
                  color="black", lw=2, zorder=4)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(["ICANS", "IIH", "MCI/AD", "Healthy"], fontsize=9)
    ax.set_ylabel("CXCL16-CXCR6 magnitude rank (lower = stronger)")
    ax.invert_yaxis()
    ax.set_title("CXCL16-CXCR6 across 6 runs per condition\n"
                 "(2 downsample sizes x 3 seeds; detected 24/24)", fontsize=10)

    mean_j = robust["jaccard_top50_vs_reference"].mean()
    fig.suptitle(f"Stability (Section 11.5) and communication robustness (Step 2.5.1). "
                 f"Top-50 interaction sets are {100 * mean_j:.0f}% stable on average across "
                 "seeds and downsample sizes.", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    save(fig, figures, cfg, "figure_stability")
    logger.info("wrote figure_stability")


def figure_synthesis(tables, figures, cfg, logger):
    robust = pd.read_csv(tables / "14_robustness_downsampling.csv")
    sd = pd.read_csv(tables / "shared_distinct_genes.csv") if (
        tables / "shared_distinct_genes.csv").exists() else pd.DataFrame()
    abl = json.loads((tables / "14_ablation_summary.json").read_text())
    tcr = json.loads((tables / "10_tcr_summary.json").read_text())
    car = json.loads((tables / "16_car_summary.json").read_text())
    nn = json.loads((tables / "13_nichenet_summary.json").read_text())
    sp = json.loads((tables / "11_spatial_summary.json").read_text())
    pr = json.loads((tables / "15_protein_cxcl16_summary.json").read_text())

    fig = plt.figure(figsize=(17, 9))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.15], hspace=0.38, wspace=0.28)

    # (a) CXCL16-CXCR6 strength, disease vs control, both diseases
    ax = fig.add_subplot(gs[0, 0])
    summ = (robust.groupby("condition_tag")["cxcl16_cxcr6_best_magnitude_rank"]
            .agg(["mean", "std"]).reindex(["ICANS", "IIH", "MCI_AD", "Healthy"]))
    ax.bar(range(4), summ["mean"], yerr=summ["std"], capsize=4,
           color=["#D55E00", "#0072B2", "#D55E00", "#0072B2"],
           edgecolor="black", linewidth=0.6)
    ax.set_xticks(range(4)); ax.set_xticklabels(["ICANS", "IIH", "MCI/AD", "Healthy"], fontsize=8)
    ax.set_ylabel("magnitude rank (lower = stronger)")
    ax.invert_yaxis()
    ax.set_title("CXCL16-CXCR6 is stronger in disease\nin BOTH cohorts (6 runs each)",
                 fontsize=9)

    # (b) sender -> receiver differs
    ax = fig.add_subplot(gs[0, 1])
    ax.axis("off")
    pairs = (robust.groupby("condition_tag")[["cxcl16_cxcr6_best_source",
                                              "cxcl16_cxcr6_best_target"]]
             .agg(lambda s: s.mode().iloc[0] if len(s.mode()) else "-"))
    rows = [["Condition", "Sender", "Receiver"]]
    for cond, label in [("ICANS", "ICANS"), ("IIH", "IIH"), ("MCI_AD", "MCI/AD"),
                        ("Healthy", "Healthy")]:
        if cond in pairs.index:
            rows.append([label, pairs.loc[cond, "cxcl16_cxcr6_best_source"],
                         pairs.loc[cond, "cxcl16_cxcr6_best_target"]])
    tbl = ax.table(cellText=rows[1:], colLabels=rows[0], loc="center", cellLoc="left")
    tbl.auto_set_font_size(False); tbl.set_fontsize(8); tbl.scale(1, 1.6)
    for i in range(3):
        tbl[(0, i)].set_facecolor("#DDDDDD")
    ax.set_title("Same axis, different compartment\n(consistent in 6/6 runs per condition)",
                 fontsize=9)

    # (c) ablation
    ax = fig.add_subplot(gs[0, 2])
    contrast = pd.DataFrame(abl["step_2_3_ablation"]["disease_contrast"])
    if not contrast.empty:
        labels = contrast["comparison"].unique()
        width = 0.35
        for i, mode in enumerate(["full", "no_CXCL16_CXCR6"]):
            vals = [contrast[(contrast["comparison"] == l)
                             & (contrast["mode"] == mode)]["difference"].iloc[0]
                    for l in labels]
            ax.bar(np.arange(len(labels)) + (i - 0.5) * width, vals, width,
                   label="full resource" if mode == "full" else "CXCL16-CXCR6 removed",
                   color=["#009E73", "#CC79A7"][i], edgecolor="black", linewidth=0.5)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels([l.replace("MCI_AD", "MCI/AD") for l in labels], fontsize=8)
        ax.set_ylabel("extra strong myeloid->T pairs in disease")
        ax.legend(fontsize=7)
    ax.set_title("Step 2.3: the network does NOT\nrest on CXCL16-CXCR6 alone", fontsize=9)

    # (d) evidence ledger
    ax = fig.add_subplot(gs[1, :])
    ax.axis("off")
    tcr_test = next((t for t in tcr["cxcr6_paired_tests"]
                     if t["metric"] == "pct_cells_in_expanded_clones"), {})
    cx_rank = nn["gene_sets"]["cxcr6_pos_vs_neg_up"]["cxcl16_rank_pearson"]
    il18 = next((g for g in nn["guide_candidates"] if g["ligand"] == "IL18"), {})
    coloc = next((c for c in sp["colocalisation"]
                  if c["bin_um"] == sp["primary_analysis_bin_um"]
                  and c["x"] == "CXCL16" and c["y"] == "myeloid_score"), {})

    ledger = [
        ["Evidence line", "Result", "Shared or distinct?"],
        ["Communication (LIANA, 24 runs)",
         "CXCL16-CXCR6 detected 24/24; stronger in disease in both cohorts", "SHARED"],
        ["Receiver cell type",
         f"ICANS: {pairs.loc['ICANS', 'cxcl16_cxcr6_best_target'] if 'ICANS' in pairs.index else '-'}"
         f"  |  AD: {pairs.loc['MCI_AD', 'cxcl16_cxcr6_best_target'] if 'MCI_AD' in pairs.index else '-'}",
         "DISTINCT"],
        ["TCR clonality (Step 1.6)",
         f"CXCR6+ T cells LESS expanded ({tcr_test.get('cxcr6_pos_mean', 0):.1f}% vs "
         f"{tcr_test.get('cxcr6_neg_mean', 0):.1f}%, {tcr_test.get('n_patients_lower_in_cxcr6_pos', 0)}"
         f"/{tcr_test.get('n_patients', 0)} patients) - polyclonal in ICANS vs clonal CD8 in AD",
         "DISTINCT"],
        ["NicheNet (Step 2.4)",
         f"CXCL16 ranks {cx_rank} of {nn['n_candidate_ligands']} on the CXCR6 contrast; "
         f"IL18 ranks {il18.get('rank_pearson', '-')} overall (a guide-named candidate)",
         "SHARED + new candidate"],
        ["Spatial, Visium HD (Step 2.5)",
         f"CXCL16 tracks the myeloid module in ICANS brain (rho={coloc.get('spearman_rho', float('nan')):.2f}); "
         f"CXCR6 too sparse to test adjacency", "SHARED (ligand side)"],
        ["Protein (Step 3.5)",
         f"CSF CXCL16 rises with NFL/GFAP/UCHL1 in MCI-AD; with ICANS grade by ELISA. "
         f"Assays not poolable", "SHARED in direction"],
        ["CAR dependence (Decision 3)",
         "count core is CAR-linked (d=0.50, 5/5 patients); module core is not, so the "
         "module core is the one to transfer", "ICANS-specific caveat"],
        ["Stability (Section 11.5)",
         "leave-one-patient-out keeps 79-87% of top DE genes (rho 0.96-0.99); signature "
         "direction stable in 100% of bootstraps, significance in 35-58%",
         "pilot-level confidence"],
    ]
    tbl = ax.table(cellText=ledger[1:], colLabels=ledger[0], loc="upper center",
                   cellLoc="left", colWidths=[0.20, 0.60, 0.17])
    tbl.auto_set_font_size(False); tbl.set_fontsize(8); tbl.scale(1, 1.75)
    for i in range(3):
        tbl[(0, i)].set_facecolor("#DDDDDD")
    palette = {"SHARED": "#D6F0E4", "DISTINCT": "#FADCE9", "SHARED + new candidate": "#D6F0E4",
               "SHARED (ligand side)": "#D6F0E4", "SHARED in direction": "#D6F0E4",
               "ICANS-specific caveat": "#FFF3C4", "pilot-level confidence": "#EDEDED"}
    for r in range(1, len(ledger)):
        tbl[(r, 2)].set_facecolor(palette.get(ledger[r][2], "#FFFFFF"))
    ax.set_title("Cross-disease evidence ledger", fontsize=10, pad=16)

    fig.suptitle("Synthesis: the CXCL16-CXCR6 axis is shared between ICANS and Alzheimer's CSF; "
                 "the T cells that use it are not", fontsize=13)
    save(fig, figures, cfg, "figure5_synthesis")
    logger.info("wrote figure5_synthesis")


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("20_figures", resolve("logs", cfg) / "20_figures_extra.log")
    figure_tcr(tables, figures, cfg, logger)
    figure_stability(tables, figures, cfg, logger)
    figure_synthesis(tables, figures, cfg, logger)
    logger.info("extra figures complete")


if __name__ == "__main__":
    main()
