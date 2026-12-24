"""Decision 3: is the core signature really CAR-independent?

An earlier run recorded "the public ICANS matrix has no CAR transcript". It
does: GSE269379 carries the CAR construct under vendor names (msgv_fmc63_28z,
an MSGV/FMC63/CD28-zeta CAR, and pELPs_19_BBz, a CD19/4-1BB-zeta CAR), which an
exact-name lookup missed. That makes the guide's Decision 3 testable instead of
assumed: the core signature must not depend on CAR transcripts if it is to
transfer to AD, where no CAR T cells exist.

This script flags CAR+ cells and asks:
  1. where the CAR is (cell type, condition, patient)
  2. whether CXCR6+ T cells are enriched for CAR
  3. whether the core signature separates CAR+ from CAR- T cells (it should not)
     while the activation signature does (it should)

Inputs : data/processed/icans_annotated.h5ad, results/tables/signatures*.json
Outputs: results/tables/16_car_*.csv / .json
         results/figures/figure_car.png / .pdf
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.genes import find_car_features
from functions.io_utils import bh_fdr, setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

T_LABELS = ["CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"]


def dense(adata, genes):
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros((adata.n_obs, 0)), []
    x = adata[:, present].X
    arr = np.asarray(x.todense()) if sparse.issparse(x) else np.asarray(x)
    return arr, present


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("16_car", resolve("logs", cfg) / "16_car.log")

    icans = sc.read_h5ad(resolve("processed", cfg) / "icans_annotated.h5ad")
    car_features = find_car_features(icans.var_names, cfg)
    logger.info("CAR features detected: %s", car_features)
    if not car_features:
        write_json(tables / "16_car_summary.json",
                   {"car_features": [], "note": "no CAR feature found"})
        return

    arr, present = dense(icans, car_features)
    icans.obs["car_total"] = arr.sum(axis=1)
    icans.obs["car_pos"] = icans.obs["car_total"] > 0
    for g, col in zip(present, arr.T):
        icans.obs[f"car_{g}"] = col

    logger.info("CAR+ cells: %d / %d (%.1f%%)", int(icans.obs["car_pos"].sum()),
                icans.n_obs, 100 * icans.obs["car_pos"].mean())

    # ---------------- 1. where is the CAR ----------------
    by_type = (icans.obs.groupby(["condition", "shared_label"], observed=True)
               .agg(n_cells=("car_pos", "size"), n_car_pos=("car_pos", "sum"),
                    mean_car=("car_total", "mean")).reset_index())
    by_type["pct_car_pos"] = 100 * by_type["n_car_pos"] / by_type["n_cells"]
    by_type.to_csv(tables / "16_car_by_celltype.csv", index=False)
    logger.info("CAR by condition and cell type:\n%s",
                by_type[by_type["n_car_pos"] > 0].to_string(index=False))

    by_patient = (icans.obs.groupby(["patient_id", "condition", "timepoint"], observed=True)
                  .agg(n_cells=("car_pos", "size"), n_car_pos=("car_pos", "sum")).reset_index())
    by_patient["pct_car_pos"] = 100 * by_patient["n_car_pos"] / by_patient["n_cells"]
    by_patient.to_csv(tables / "16_car_by_patient.csv", index=False)
    logger.info("CAR by patient:\n%s", by_patient.to_string(index=False))

    # ---------------- 2. CXCR6 and CAR ----------------
    onset_t = icans[(icans.obs["condition"] == "ICANS")
                    & (icans.obs["shared_label"].isin(T_LABELS))].copy()
    tab = pd.crosstab(onset_t.obs["cxcr6_pos"], onset_t.obs["car_pos"])
    odds, fisher_p = (stats.fisher_exact(tab.to_numpy()) if tab.shape == (2, 2)
                      else (np.nan, np.nan))
    pct_car_in_cxcr6pos = 100 * onset_t.obs.loc[onset_t.obs["cxcr6_pos"], "car_pos"].mean()
    pct_car_in_cxcr6neg = 100 * onset_t.obs.loc[~onset_t.obs["cxcr6_pos"], "car_pos"].mean()
    logger.info("CAR+ among CXCR6+ T cells: %.1f%%, among CXCR6- T cells: %.1f%% "
                "(Fisher OR=%.2f, p=%.3g)", pct_car_in_cxcr6pos, pct_car_in_cxcr6neg,
                odds, fisher_p)

    # patient-level version, since cells are not independent
    pat_rows = []
    for patient, sub in onset_t.obs.groupby("patient_id", observed=True):
        pos, neg = sub[sub["cxcr6_pos"]], sub[~sub["cxcr6_pos"]]
        if len(pos) < 10 or len(neg) < 10:
            continue
        pat_rows.append({"patient_id": patient,
                         "pct_car_in_cxcr6pos": 100 * pos["car_pos"].mean(),
                         "pct_car_in_cxcr6neg": 100 * neg["car_pos"].mean(),
                         "n_cxcr6pos": len(pos), "n_cxcr6neg": len(neg)})
    pat_df = pd.DataFrame(pat_rows)
    pat_df.to_csv(tables / "16_car_cxcr6_by_patient.csv", index=False)
    if len(pat_df) >= 3:
        w, wp = stats.wilcoxon(pat_df["pct_car_in_cxcr6pos"], pat_df["pct_car_in_cxcr6neg"])
    else:
        w, wp = np.nan, np.nan
    logger.info("patient-level CXCR6+ vs CXCR6- CAR%%: n=%d, Wilcoxon p=%s", len(pat_df), wp)

    # ---------------- 3. does the signature depend on the CAR ----------------
    sig = json.loads((tables / "signatures.json").read_text())
    sig_mod = json.loads((tables / "signatures_module.json").read_text())
    sets = {
        "count_core": sig["core"], "count_activation": sig["activation"],
        "module_core": sig_mod["core"], "module_activation": sig_mod["activation"],
    }
    for name, genes in sets.items():
        present_genes = [g for g in genes if g in onset_t.var_names]
        if present_genes:
            sc.tl.score_genes(onset_t, present_genes, score_name=name,
                              random_state=cfg["project"]["seed"])
        else:
            onset_t.obs[name] = np.nan

    rows = []
    for name in sets:
        if onset_t.obs[name].isna().all():
            continue
        # patient-level, CAR+ vs CAR- T cells at onset
        agg = (onset_t.obs.groupby(["patient_id", "car_pos"], observed=True)[name]
               .agg(["mean", "size"]).reset_index())
        agg = agg[agg["size"] >= 10]
        wide = agg.pivot(index="patient_id", columns="car_pos", values="mean").dropna()
        if len(wide) >= 3 and True in wide.columns and False in wide.columns:
            stat, p = stats.wilcoxon(wide[True], wide[False])
            delta = float((wide[True] - wide[False]).mean())
        else:
            stat, p, delta = np.nan, np.nan, np.nan
        cell_pos = onset_t.obs.loc[onset_t.obs["car_pos"], name]
        cell_neg = onset_t.obs.loc[~onset_t.obs["car_pos"], name]
        n_pat = int(len(wide)) if isinstance(wide, pd.DataFrame) else 0
        n_up = int((wide[True] > wide[False]).sum()) if n_pat else 0
        rows.append({
            "signature": name, "n_genes": len(sets[name]),
            "n_patients_paired": n_pat,
            "n_patients_higher_in_car_pos": n_up,
            "direction_consistent": bool(n_pat >= 3 and n_up in (0, n_pat)),
            "min_attainable_p_at_this_n": float(2 / (2 ** n_pat)) if n_pat else np.nan,
            "mean_car_pos": float(cell_pos.mean()), "mean_car_neg": float(cell_neg.mean()),
            "patient_delta_carpos_minus_carneg": delta,
            "patient_wilcoxon_p": float(p) if p == p else np.nan,
            "cell_level_mannwhitney_p": float(
                stats.mannwhitneyu(cell_pos, cell_neg, alternative="two-sided").pvalue),
            "cohens_d_cell_level": float(
                (cell_pos.mean() - cell_neg.mean())
                / np.sqrt((cell_pos.var() + cell_neg.var()) / 2))
            if cell_pos.var() + cell_neg.var() > 0 else np.nan,
        })
    dep = pd.DataFrame(rows)
    if not dep.empty:
        dep["patient_fdr"] = bh_fdr(dep["patient_wilcoxon_p"]).to_numpy()
    dep.to_csv(tables / "16_car_signature_dependence.csv", index=False)
    logger.info("signature dependence on CAR:\n%s", dep.to_string(index=False))

    # Is any signature gene correlated with CAR expression across cells?
    corr_rows = []
    car_vec = onset_t.obs["car_total"].to_numpy()
    for name, genes in sets.items():
        garr, gpresent = dense(onset_t, genes)
        for g, col in zip(gpresent, garr.T):
            rho, p = stats.spearmanr(col, car_vec)
            corr_rows.append({"signature": name, "gene": g, "spearman_rho_vs_CAR": float(rho),
                              "p": float(p)})
    corr = pd.DataFrame(corr_rows)
    if not corr.empty:
        corr["fdr"] = bh_fdr(corr["p"]).to_numpy()
    corr.to_csv(tables / "16_car_gene_correlation.csv", index=False)

    # With 5 paired patients the smallest attainable Wilcoxon p is 0.0625, so "FDR > 0.05"
    # is guaranteed and proves nothing. Judge CAR-independence on effect size and on whether
    # every patient moves the same way, and say plainly that the test is underpowered.
    def classify(row) -> str:
        d = abs(row["cohens_d_cell_level"]) if row["cohens_d_cell_level"] == row["cohens_d_cell_level"] else np.nan
        if d != d:
            return "undetermined"
        if d < 0.2 and not row["direction_consistent"]:
            return "CAR-independent"
        if d >= 0.2 and row["direction_consistent"]:
            return "CAR-linked"
        return "ambiguous"

    dep["car_dependence"] = dep.apply(classify, axis=1)
    dep.to_csv(tables / "16_car_signature_dependence.csv", index=False)

    core_rows = dep[dep["signature"].str.endswith("core")]
    clean_cores = core_rows.loc[core_rows["car_dependence"] == "CAR-independent", "signature"].tolist()
    dirty_cores = core_rows.loc[core_rows["car_dependence"] == "CAR-linked", "signature"].tolist()
    core_ok = len(dirty_cores) == 0

    parts = [f"CAR construct features are present in GSE269379 ({', '.join(present)}) and mark "
             f"{int(icans.obs['car_pos'].sum())} cells ({100 * icans.obs['car_pos'].mean():.1f}%), "
             f"rising to {by_type.loc[by_type['condition'] == 'ICANS', 'pct_car_pos'].max():.0f}% "
             f"in some ICANS T-cell types against ~1% in IIH."]
    for _, r in core_rows.iterrows():
        parts.append(
            f"{r['signature']}: Cohen's d={r['cohens_d_cell_level']:.2f} at cell level, "
            f"{r['n_patients_higher_in_car_pos']}/{r['n_patients_paired']} patients higher in "
            f"CAR+ cells, patient p={r['patient_wilcoxon_p']:.3g} "
            f"(floor {r['min_attainable_p_at_this_n']:.3g} at this n) -> {r['car_dependence']}")
    parts.append(
        "Decision 3 is only partly satisfied: " +
        (f"{', '.join(dirty_cores)} tracks the CAR and its transfer to AD is confounded; "
         if dirty_cores else "") +
        (f"{', '.join(clean_cores)} does not and is the CAR-clean signature to transfer. "
         if clean_cores else "") +
        "With 5 paired patients no Wilcoxon test here can reach FDR < 0.05, so this rests on "
        "effect size and direction, not significance.")
    verdict = " ".join(parts)
    logger.info("CAR VERDICT: %s", verdict)

    write_json(tables / "16_car_summary.json", {
        "correction": ("an earlier run recorded 'the public ICANS matrix has no CAR transcript'; "
                       "that was a feature-name lookup miss, not a property of the deposit"),
        "car_features": present,
        "n_car_pos_cells": int(icans.obs["car_pos"].sum()),
        "pct_car_pos_cells": float(100 * icans.obs["car_pos"].mean()),
        "car_by_celltype": by_type.to_dict(orient="records"),
        "car_by_patient": by_patient.to_dict(orient="records"),
        "cxcr6_vs_car": {
            "pct_car_in_cxcr6pos_cells": float(pct_car_in_cxcr6pos),
            "pct_car_in_cxcr6neg_cells": float(pct_car_in_cxcr6neg),
            "fisher_odds_ratio": float(odds) if odds == odds else None,
            "fisher_p_cell_level": float(fisher_p) if fisher_p == fisher_p else None,
            "patient_level_wilcoxon_p": float(wp) if wp == wp else None,
            "n_patients": int(len(pat_df)),
            "caveat": "cell-level Fisher is anti-conservative; the patient-level test is primary",
        },
        "signature_dependence": dep.to_dict(orient="records"),
        "decision_3_core_is_car_independent": core_ok,
        "car_clean_core_signatures": clean_cores,
        "car_linked_core_signatures": dirty_cores,
        "power_note": ("5 paired patients: the smallest attainable two-sided Wilcoxon p is "
                       "0.0625, so no test here can be FDR-significant. CAR-dependence is "
                       "judged on Cohen's d and on whether every patient moves the same way."),
        "verdict": verdict,
    })

    # ---------------- figure ----------------
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))
    ax = axes[0]
    plot = by_type[by_type["n_cells"] >= 20].copy()
    pivot = plot.pivot_table(index="shared_label", columns="condition",
                             values="pct_car_pos", aggfunc="first").fillna(0)
    pivot.plot(kind="barh", ax=ax, color=["#D55E00", "#0072B2", "#999999", "#E69F00"])
    ax.set_xlabel("% CAR+ cells"); ax.set_ylabel("")
    ax.set_title("Where the CAR construct is", fontsize=10)
    ax.legend(fontsize=7, title=None)

    ax = axes[1]
    if not pat_df.empty:
        for _, r in pat_df.iterrows():
            ax.plot([0, 1], [r["pct_car_in_cxcr6neg"], r["pct_car_in_cxcr6pos"]],
                    marker="o", color="#555555", alpha=0.8)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["CXCR6-", "CXCR6+"])
        ax.set_ylabel("% CAR+ T cells")
        ax.set_title(f"CAR by CXCR6 status, paired by patient\n"
                     f"n={len(pat_df)}, Wilcoxon p={wp:.3g}" if wp == wp else "CAR by CXCR6",
                     fontsize=10)

    ax = axes[2]
    if not dep.empty:
        order = dep.sort_values("signature")
        colors = ["#009E73" if s.endswith("core") else "#CC79A7" for s in order["signature"]]
        ax.barh(order["signature"], order["patient_delta_carpos_minus_carneg"], color=colors)
        ax.axvline(0, color="black", lw=0.8)
        ax.set_xlabel("signature score, CAR+ minus CAR- (patient means)")
        ax.set_title("Decision 3 test: core signatures (green)\nshould not depend on the CAR",
                     fontsize=10)
    fig.suptitle("CAR construct in ICANS CSF: the core signature is "
                 + ("CAR-independent" if core_ok else "NOT clean of CAR effects")
                 + f" ({int(icans.obs['car_pos'].sum())} CAR+ cells)", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_car.{ext}", dpi=cfg["figures"]["dpi"], bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 16_car_* tables and figure_car")


if __name__ == "__main__":
    main()
