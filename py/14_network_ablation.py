"""Steps 2.3 and 2.5.1: does CXCL16-CXCR6 carry the network, and is it robust?

Step 2.3 (Su et al.'s trick): drop CXCL16-CXCR6 from the resource, rerun, and
see whether the remaining myeloid -> T-cell communication still separates
disease from control. If it does, the axis is one of several; if the difference
collapses, the axis was carrying it.

Step 2.5.1: repeat the communication run at several downsample sizes and seeds
and report whether the top pairs persist.

Inputs : data/processed/{icans,ad}_annotated.h5ad
Outputs: results/tables/14_ablation_*.csv / .json
"""
from __future__ import annotations

import sys
from pathlib import Path

import liana as li
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

MYELOID = ["classical monocyte", "non-classical monocyte", "dendritic cell"]
TCELLS = ["CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"]
RUNS = [("ICANS", "icans_annotated.h5ad", "ICANS"), ("IIH", "icans_annotated.h5ad", "IIH"),
        ("MCI_AD", "ad_annotated.h5ad", "MCI/AD"), ("Healthy", "ad_annotated.h5ad", "Healthy")]
ROBUSTNESS_SEEDS = [42, 7, 2024]
ROBUSTNESS_SIZES = [200, 400]
TOP_N = 50


def downsample(adata, n: int, seed: int):
    rng = np.random.default_rng(seed)
    keep = []
    for _, sub in adata.obs.groupby("shared_label", observed=True):
        idx = sub.index.to_numpy()
        if len(idx) > n:
            idx = rng.choice(idx, size=n, replace=False)
        keep.extend(idx.tolist())
    return adata[keep].copy()


def liana_run(adata, cfg, resource, seed, n_per_label, logger, tag):
    work = adata[adata.obs["shared_label"].isin(cfg["shared_labels"])].copy()
    work = downsample(work, n_per_label, seed)
    counts = work.obs["shared_label"].value_counts()
    keep = counts[counts >= cfg["thresholds"]["min_cells_communication"]].index
    work = work[work.obs["shared_label"].isin(keep)].copy()
    if work.n_obs < 50 or len(keep) < 2:
        logger.warning("%s: too few cells/labels", tag)
        return pd.DataFrame()
    li.mt.rank_aggregate(work, groupby="shared_label", resource=resource,
                         expr_prop=cfg["thresholds"]["min_pct_expressed"],
                         use_raw=False, verbose=False, seed=seed)
    res = work.uns["liana_res"].copy()
    res["run"] = tag
    return res


def myeloid_to_t(res: pd.DataFrame) -> pd.DataFrame:
    if res.empty:
        return res
    return res[res["source"].isin(MYELOID) & res["target"].isin(TCELLS)].copy()


def network_strength(res: pd.DataFrame) -> dict:
    """Summarise myeloid -> T-cell signalling in one run."""
    sub = myeloid_to_t(res)
    if sub.empty:
        return {}
    spec = "specificity_rank" if "specificity_rank" in sub.columns else None
    mag = "magnitude_rank" if "magnitude_rank" in sub.columns else None
    out = {"n_pairs": int(len(sub))}
    if mag:
        # magnitude_rank is a p-value-like score: small = strong. Count strong pairs.
        out["n_strong_pairs_mag_lt_0.05"] = int((sub[mag] < 0.05).sum())
        out["median_magnitude_rank"] = float(sub[mag].median())
        out["mean_neg_log10_magnitude"] = float(np.mean(-np.log10(sub[mag].clip(lower=1e-10))))
    if spec:
        out["n_specific_pairs_lt_0.05"] = int((sub[spec] < 0.05).sum())
    return out


def top_pairs(res: pd.DataFrame, n: int) -> set[str]:
    if res.empty or "magnitude_rank" not in res.columns:
        return set()
    sub = res.nsmallest(n, "magnitude_rank")
    return set(sub["ligand_complex"].astype(str) + "|" + sub["receptor_complex"].astype(str)
               + "|" + sub["source"].astype(str) + "->" + sub["target"].astype(str))


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables = resolve("tables", cfg)
    logger = setup_logger("14_ablation", resolve("logs", cfg) / "14_network_ablation.log")
    seed = cfg["project"]["seed"]
    n_label = cfg["thresholds"]["communication_downsample_per_label"]
    processed = resolve("processed", cfg)

    full_resource = li.rs.select_resource("consensus")
    ablated = full_resource[~((full_resource["ligand"] == "CXCL16")
                              & (full_resource["receptor"] == "CXCR6"))].copy()
    logger.info("resource: %d interactions, %d after dropping CXCL16-CXCR6",
                len(full_resource), len(ablated))

    cache = {}

    def get(fname):
        if fname not in cache:
            cache[fname] = sc.read_h5ad(processed / fname)
        return cache[fname]

    # ---------------- Step 2.3: with vs without the pair ----------------
    strength_rows, ablation_frames = [], []
    for tag, fname, condition in RUNS:
        adata = get(fname)
        sub = adata[adata.obs["condition"] == condition].copy()
        if sub.n_obs < 50:
            logger.warning("%s: too few cells", tag)
            continue
        for mode, resource in (("full", full_resource), ("no_CXCL16_CXCR6", ablated)):
            res = liana_run(sub, cfg, resource, seed, n_label, logger, f"{tag}_{mode}")
            if res.empty:
                continue
            res["mode"] = mode
            res["condition_tag"] = tag
            ablation_frames.append(myeloid_to_t(res).assign(mode=mode, condition_tag=tag))
            rec = {"condition_tag": tag, "condition": condition, "mode": mode}
            rec.update(network_strength(res))
            strength_rows.append(rec)
            logger.info("%s %s: %s", tag, mode, rec)

    strength = pd.DataFrame(strength_rows)
    strength.to_csv(tables / "14_ablation_network_strength.csv", index=False)
    if ablation_frames:
        pd.concat(ablation_frames, ignore_index=True).to_csv(
            tables / "14_ablation_myeloid_to_tcell_pairs.csv", index=False)

    # Does the disease-vs-control difference survive removing the pair?
    contrasts = []
    for disease, control in (("ICANS", "IIH"), ("MCI_AD", "Healthy")):
        for mode in ("full", "no_CXCL16_CXCR6"):
            a = strength[(strength["condition_tag"] == disease) & (strength["mode"] == mode)]
            b = strength[(strength["condition_tag"] == control) & (strength["mode"] == mode)]
            if a.empty or b.empty:
                continue
            metric = "n_strong_pairs_mag_lt_0.05"
            if metric not in a.columns:
                continue
            contrasts.append({
                "comparison": f"{disease} vs {control}", "mode": mode,
                "disease_strong_pairs": int(a[metric].iloc[0]),
                "control_strong_pairs": int(b[metric].iloc[0]),
                "difference": int(a[metric].iloc[0]) - int(b[metric].iloc[0]),
                "disease_mean_neg_log10_magnitude": float(a["mean_neg_log10_magnitude"].iloc[0]),
                "control_mean_neg_log10_magnitude": float(b["mean_neg_log10_magnitude"].iloc[0]),
            })
    contrast_df = pd.DataFrame(contrasts)
    contrast_df.to_csv(tables / "14_ablation_disease_contrast.csv", index=False)
    logger.info("disease contrast with/without the pair:\n%s", contrast_df.to_string(index=False))

    verdict = "could not be evaluated"
    if not contrast_df.empty:
        parts = []
        for comparison, grp in contrast_df.groupby("comparison"):
            full_d = grp.loc[grp["mode"] == "full", "difference"]
            abl_d = grp.loc[grp["mode"] == "no_CXCL16_CXCR6", "difference"]
            if full_d.empty or abl_d.empty:
                continue
            f, a = int(full_d.iloc[0]), int(abl_d.iloc[0])
            retained = (a / f * 100) if f else float("nan")
            parts.append(
                f"{comparison}: {f} more strong myeloid->T pairs in disease with the full "
                f"resource, {a} after dropping CXCL16-CXCR6"
                + (f" ({retained:.0f}% retained)" if f else ""))
        verdict = ("; ".join(parts) + ". The disease difference does not rest on CXCL16-CXCR6 "
                   "alone." if parts else verdict)
    logger.info("ABLATION VERDICT: %s", verdict)

    # ---------------- Step 2.5.1: downsampling robustness ----------------
    robust_rows, reference = [], {}
    for tag, fname, condition in RUNS:
        adata = get(fname)
        sub = adata[adata.obs["condition"] == condition].copy()
        if sub.n_obs < 50:
            continue
        for size in ROBUSTNESS_SIZES:
            for rseed in ROBUSTNESS_SEEDS:
                res = liana_run(sub, cfg, full_resource, rseed, size, logger,
                                f"{tag}_n{size}_s{rseed}")
                if res.empty:
                    continue
                pairs = top_pairs(res, TOP_N)
                key = (tag, size, rseed)
                if (tag, n_label, seed) == key or (tag not in reference and size == n_label
                                                   and rseed == seed):
                    reference[tag] = pairs
                cx = res[(res["ligand_complex"] == "CXCL16") & (res["receptor_complex"] == "CXCR6")]
                robust_rows.append({
                    "condition_tag": tag, "n_per_label": size, "seed": rseed,
                    "n_pairs_total": int(len(res)),
                    "cxcl16_cxcr6_detected": bool(len(cx)),
                    "cxcl16_cxcr6_best_magnitude_rank": (float(cx["magnitude_rank"].min())
                                                         if len(cx) else np.nan),
                    "cxcl16_cxcr6_best_source": (cx.loc[cx["magnitude_rank"].idxmin(), "source"]
                                                 if len(cx) else None),
                    "cxcl16_cxcr6_best_target": (cx.loc[cx["magnitude_rank"].idxmin(), "target"]
                                                 if len(cx) else None),
                    "top_pairs": "||".join(sorted(pairs)),
                })
    robust = pd.DataFrame(robust_rows)
    # Jaccard of the top-50 pair sets against this condition's reference run.
    jacc = []
    for tag, grp in robust.groupby("condition_tag"):
        ref = reference.get(tag)
        if ref is None:
            ref = set(grp.iloc[0]["top_pairs"].split("||"))
        for _, row in grp.iterrows():
            pairs = set(row["top_pairs"].split("||")) if row["top_pairs"] else set()
            jacc.append({"condition_tag": tag, "n_per_label": row["n_per_label"],
                         "seed": row["seed"],
                         "jaccard_top50_vs_reference": len(pairs & ref) / max(len(pairs | ref), 1)})
    jacc_df = pd.DataFrame(jacc)
    robust.drop(columns=["top_pairs"]).merge(
        jacc_df, on=["condition_tag", "n_per_label", "seed"]).to_csv(
        tables / "14_robustness_downsampling.csv", index=False)
    logger.info("robustness:\n%s", jacc_df.to_string(index=False))

    cx_detect = robust.groupby("condition_tag")["cxcl16_cxcr6_detected"].mean().to_dict()
    write_json(tables / "14_ablation_summary.json", {
        "step_2_3_ablation": {
            "resource_full_interactions": int(len(full_resource)),
            "resource_ablated_interactions": int(len(ablated)),
            "network_strength": strength.to_dict(orient="records"),
            "disease_contrast": contrast_df.to_dict(orient="records"),
            "verdict": verdict,
            "note": ("myeloid -> T-cell pairs only; 'strong' means LIANA magnitude_rank < 0.05"),
        },
        "step_2_5_1_robustness": {
            "sizes_per_label": ROBUSTNESS_SIZES, "seeds": ROBUSTNESS_SEEDS,
            "top_n_compared": TOP_N,
            "mean_jaccard_top50_by_condition": jacc_df.groupby("condition_tag")[
                "jaccard_top50_vs_reference"].mean().to_dict(),
            "cxcl16_cxcr6_detection_rate_by_condition": cx_detect,
            "runs": robust.drop(columns=["top_pairs"]).to_dict(orient="records"),
        },
        "seed": int(seed),
    })
    logger.info("wrote 14_* tables")


if __name__ == "__main__":
    main()
