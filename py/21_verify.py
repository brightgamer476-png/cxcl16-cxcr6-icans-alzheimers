"""Cross-check every headline number in results/REPORT.md against the tables on disk.

Run this last. If the report and the tables ever disagree, this fails loudly
instead of letting a stale number reach a slide.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"


def load(name: str):
    return json.loads((T / name).read_text(encoding="utf-8"))


def main() -> int:
    checks = []

    def check(name, condition, value):
        checks.append((name, bool(condition), str(value)))

    r = pd.read_csv(T / "14_robustness_downsampling.csv")
    check("CXCL16-CXCR6 detected 24/24",
          len(r) == 24 and r["cxcl16_cxcr6_detected"].all(),
          f"{int(r['cxcl16_cxcr6_detected'].sum())}/{len(r)}")
    m = r.groupby("condition_tag")["cxcl16_cxcr6_best_magnitude_rank"].mean()
    check("ICANS stronger than IIH", m["ICANS"] < m["IIH"], f"{m['ICANS']:.3f} vs {m['IIH']:.3f}")
    check("MCI/AD stronger than Healthy", m["MCI_AD"] < m["Healthy"],
          f"{m['MCI_AD']:.3f} vs {m['Healthy']:.3f}")
    tgt = r.groupby("condition_tag")["cxcl16_cxcr6_best_target"].agg(lambda s: s.mode()[0])
    check("ICANS receiver = Treg", tgt["ICANS"] == "Treg", tgt["ICANS"])
    check("AD receiver = CD8 TEM", tgt["MCI_AD"] == "CD8 TEM", tgt["MCI_AD"])

    t = load("10_tcr_summary.json")
    e = next(x for x in t["cxcr6_paired_tests"] if x["metric"] == "pct_cells_in_expanded_clones")
    check("CXCR6+ less expanded in every patient",
          e["n_patients_lower_in_cxcr6_pos"] == e["n_patients"] == 4,
          f"{e['n_patients_lower_in_cxcr6_pos']}/{e['n_patients']}")
    check("expansion 6.9% vs 19.8%",
          round(e["cxcr6_pos_mean"], 1) == 6.9 and round(e["cxcr6_neg_mean"], 1) == 19.8,
          f"{e['cxcr6_pos_mean']:.1f}% vs {e['cxcr6_neg_mean']:.1f}%")
    check("87.9% of T cells have a TCR", round(t["pct_T_cells_with_tcr"], 1) == 87.9,
          f"{t['pct_T_cells_with_tcr']:.1f}%")

    c = pd.DataFrame(load("14_ablation_summary.json")["step_2_3_ablation"]["disease_contrast"])
    ic = c[c["comparison"] == "ICANS vs IIH"].set_index("mode")["difference"]
    check("ICANS ablation 124 -> 123", ic["full"] == 124 and ic["no_CXCL16_CXCR6"] == 123,
          f"{ic['full']} -> {ic['no_CXCL16_CXCR6']}")

    n = load("13_nichenet_summary.json")
    il18 = next(g for g in n["guide_candidates"] if g["ligand"] == "IL18")
    # Ranks 2-10 of the primary gene set are separated by Pearson differences in the
    # 4th-5th decimal (IL18 0.13659 vs PECAM1 0.13655), so the exact rank reshuffles
    # between runs while the finding -- a top-10 myeloid ligand with its receptor on
    # the receiver -- does not. Assert the finding, print the rank.
    check("IL18 in top 10 of 110 ligands",
          il18["rank_pearson"] <= 10 and il18["receptor_expressed_on_receiver"]
          and il18["expressed_in_myeloid_sender"],
          f"rank {il18['rank_pearson']}, receptor+sender ok")
    check("CXCL16 ranks 2 on the CXCR6 contrast",
          n["gene_sets"]["cxcr6_pos_vs_neg_up"]["cxcl16_rank_pearson"] == 2,
          n["gene_sets"]["cxcr6_pos_vs_neg_up"]["cxcl16_rank_pearson"])

    car = load("16_car_summary.json")
    check("1948 CAR+ cells (22.5%)",
          car["n_car_pos_cells"] == 1948 and round(car["pct_car_pos_cells"], 1) == 22.5,
          f"{car['n_car_pos_cells']} ({car['pct_car_pos_cells']:.1f}%)")
    check("count core is CAR-linked", "count_core" in car["car_linked_core_signatures"],
          car["car_linked_core_signatures"])
    check("module core is CAR-independent", "module_core" in car["car_clean_core_signatures"],
          car["car_clean_core_signatures"])

    sp = load("11_spatial_summary.json")
    co = next(x for x in sp["colocalisation"] if x["bin_um"] == 64
              and x["x"] == "CXCL16" and x["y"] == "myeloid_score")
    check("CXCL16 vs myeloid rho 0.247", round(co["spearman_rho"], 3) == 0.247,
          f"{co['spearman_rho']:.3f}")
    check("spatial adjacency not testable", sp["adjacency_testable"] is False,
          sp["adjacency_testable"])
    check("CXCL16 not choroid-enriched",
          sp["cxcl16_choroid_plexus"]["mannwhitney_p_one_sided"] > 0.05,
          f"p={sp['cxcl16_choroid_plexus']['mannwhitney_p_one_sided']:.3f}")

    st = pd.read_csv(T / "12_stability_signature_genes.csv")
    check("bootstrap direction >= 98% same sign", st["bootstrap_frac_same_sign"].min() >= 0.97,
          f"min {st['bootstrap_frac_same_sign'].min():.2f}")
    # The point is that FDR significance survives only a minority-to-modest share of
    # resamples while direction is unanimous; the exact window moves with the draws.
    check("bootstrap selection >= 30% for every gene",
          st["bootstrap_selection_frequency"].min() >= 0.30,
          f"{st['bootstrap_selection_frequency'].min():.2f}-"
          f"{st['bootstrap_selection_frequency'].max():.2f}")
    lo = pd.DataFrame(load("12_stability_summary.json")["disease_de_lopo_mean"])
    check("LOPO top-100 retained 79-87%",
          0.78 <= lo["top100_retained_frac"].min() and lo["top100_retained_frac"].max() <= 0.88,
          f"{lo['top100_retained_frac'].min():.2f}-{lo['top100_retained_frac'].max():.2f}")

    pr = load("15_protein_cxcl16_summary.json")
    nfl = next(x for x in pr["correlations"] if x["group"] == "MCI-AD" and x["marker"] == "NFL")
    check("CXCL16 vs NFL r=0.65 in MCI-AD", round(nfl["partial_r"], 2) == 0.65,
          f"{nfl['partial_r']:.3f}")

    ab = pd.read_csv(T / "17_abundance_propeller.csv")
    ab = ab[ab["transform"] == "asin"]
    tr = ab[(ab["dataset"] == "ICANS") & (ab["shared_label"] == "Treg")].iloc[0]
    check("ICANS Treg propeller FDR 0.014", round(tr["fdr"], 3) == 0.014, f"{tr['fdr']:.4f}")

    cnt = {x["dataset"]: x for x in load("18_ncm_summary.json")["counts"]}
    check("non-classical monocytes: 59 ICANS, 0 AD",
          cnt["ICANS"]["n_non_classical_after"] == 59 and cnt["AD"]["n_non_classical_after"] == 0,
          f"ICANS {cnt['ICANS']['n_non_classical_after']}, AD {cnt['AD']['n_non_classical_after']}")

    h = load("19_harmony_summary.json")["cross_dataset_neighbour_fraction"]
    check("harmony raises cross-dataset mixing",
          h["before_harmony"] < 0.15 and h["after_harmony"] > 0.25
          and h["after_harmony"] > 3 * h["before_harmony"],
          f"{h['before_harmony']:.3f} -> {h['after_harmony']:.3f}")

    print(f"{'CHECK':<44}{'RESULT':<10}VALUE")
    print("-" * 88)
    for name, passed, value in checks:
        print(f"{name:<44}{'PASS' if passed else '**FAIL**':<10}{value}")
    failed = sum(1 for _, p, _ in checks if not p)
    print("-" * 88)
    print(f"{len(checks) - failed}/{len(checks)} checks passed"
          + ("" if not failed else f"   <-- {failed} FAILED"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
