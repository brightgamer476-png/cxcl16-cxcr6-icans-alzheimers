"""Step 1.1: differential abundance the way the guide asks for it (propeller).

The pipeline previously substituted a patient-level Mann-Whitney on raw
proportions. That ignores the mean-variance relationship of proportions and
cannot carry covariates, and with 4-5 patients per arm its p-values can only
take a handful of values. propeller (speckle) transforms the proportions, fits
a linear model per cell type and moderates the variances across cell types with
limma's empirical Bayes. This is that procedure in Python, including limma's
squeezeVar/fitFDist, so age and sex enter the AD model as the guide requires.

Inputs : data/processed/{icans,ad}_annotated.h5ad
Outputs: results/tables/17_abundance_*.csv / .json
         results/figures/figure_abundance.png / .pdf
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
from scipy import stats
from scipy.special import digamma, polygamma

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import bh_fdr, setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve


def trigamma_inverse(x: np.ndarray) -> np.ndarray:
    """limma::trigammaInverse - Newton iteration on the trigamma function."""
    x = np.asarray(x, dtype=float)
    y = np.where(x > 1e7, 1.0 / np.sqrt(x), np.where(x < 1e-6, 1.0 / x, 0.5 + 1.0 / x))
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.max(np.abs(dif / np.maximum(y, 1e-12))) < 1e-8:
            break
    return y


def fit_f_dist(var: np.ndarray, df1: np.ndarray) -> tuple[float, float]:
    """limma::fitFDist - prior variance s0^2 and prior degrees of freedom d0."""
    ok = np.isfinite(var) & (var > 0) & (df1 > 0)
    if ok.sum() < 2:
        return float(np.nanmean(var)) if ok.any() else 1.0, 0.0
    var, df1 = var[ok], df1[ok]
    z = np.log(var)
    e = z - digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    n = len(e)
    evar = ((e - emean) ** 2).sum() / (n - 1) - np.mean(polygamma(1, df1 / 2))
    if evar > 0:
        df2 = float(2 * trigamma_inverse(np.array([evar]))[0])
        s20 = float(np.exp(emean + digamma(df2 / 2) - np.log(df2 / 2)))
    else:
        df2 = np.inf
        s20 = float(np.exp(emean))
    return s20, df2


def propeller(props: pd.DataFrame, design: pd.DataFrame, coef: str,
              transform: str = "asin") -> pd.DataFrame:
    """propeller: transform, fit per cell type, moderate variances, test `coef`."""
    if transform == "asin":
        y = np.arcsin(np.sqrt(props.clip(lower=0, upper=1)))
    else:
        eps = 1e-6
        p = props.clip(lower=eps, upper=1 - eps)
        y = np.log(p / (1 - p))

    X = design.to_numpy(dtype=float)
    n, p_cols = X.shape
    df_resid = n - np.linalg.matrix_rank(X)
    if df_resid <= 0:
        return pd.DataFrame()
    XtX_inv = np.linalg.pinv(X.T @ X)
    coef_idx = list(design.columns).index(coef)

    coefs, variances = [], []
    for label in y.columns:
        yv = y[label].to_numpy(dtype=float)
        beta = XtX_inv @ X.T @ yv
        resid = yv - X @ beta
        s2 = float(resid @ resid) / df_resid
        coefs.append(beta[coef_idx])
        variances.append(s2)
    coefs = np.asarray(coefs)
    variances = np.asarray(variances)

    s20, d0 = fit_f_dist(variances, np.full(len(variances), df_resid))
    if np.isinf(d0):
        s2_post = np.full_like(variances, s20)
        df_total = np.full(len(variances), np.inf)
    else:
        s2_post = (d0 * s20 + df_resid * variances) / (d0 + df_resid)
        df_total = np.full(len(variances), df_resid + d0)

    unscaled = float(XtX_inv[coef_idx, coef_idx])
    se = np.sqrt(s2_post * unscaled)
    tstat = coefs / se
    pvals = 2 * stats.t.sf(np.abs(tstat), df=np.where(np.isinf(df_total), 1e6, df_total))

    out = pd.DataFrame({
        "shared_label": list(y.columns),
        "coefficient": coefs,
        "moderated_t": tstat,
        "se": se,
        "pvalue": pvals,
        "raw_residual_var": variances,
        "posterior_var": s2_post,
        "df_residual": df_resid,
        "df_total": df_total,
        "prior_df_d0": d0,
        "prior_var_s0sq": s20,
        "transform": transform,
    })
    out["fdr"] = bh_fdr(out["pvalue"]).to_numpy()
    out["ci_low"] = out["coefficient"] - stats.t.ppf(0.975, np.where(
        np.isinf(out["df_total"]), 1e6, out["df_total"])) * out["se"]
    out["ci_high"] = out["coefficient"] + stats.t.ppf(0.975, np.where(
        np.isinf(out["df_total"]), 1e6, out["df_total"])) * out["se"]
    return out.sort_values("pvalue")


def build_props(adata, cfg, case: str, control: str):
    obs = adata.obs[adata.obs["condition"].isin([case, control])].copy()
    counts = (obs.groupby(["patient_id", "shared_label"], observed=True).size()
              .unstack(fill_value=0))
    counts = counts.reindex(columns=[c for c in cfg["shared_labels"] if c in counts.columns],
                            fill_value=0)
    totals = counts.sum(axis=1)
    props = counts.div(totals, axis=0)
    meta = (obs.groupby("patient_id", observed=True)
            .agg(condition=("condition", "first")))
    for col in ("age", "sex"):
        if col in obs.columns:
            meta[col] = obs.groupby("patient_id", observed=True)[col].first()
    meta = meta.loc[props.index]
    return props, meta, counts, totals


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("17_abundance", resolve("logs", cfg) / "17_abundance_propeller.log")
    processed = resolve("processed", cfg)

    results, summaries = [], {}
    for tag, fname, case, control in [
        ("ICANS", "icans_annotated.h5ad", "ICANS", "IIH"),
        ("AD", "ad_annotated.h5ad", "MCI/AD", "Healthy"),
    ]:
        adata = sc.read_h5ad(processed / fname)
        props, meta, counts, totals = build_props(adata, cfg, case, control)
        logger.info("%s: %d patients, %d cell types", tag, len(props), props.shape[1])

        design = pd.DataFrame({"intercept": 1.0,
                               "condition": (meta["condition"] == case).astype(float)},
                              index=meta.index)
        covariates = []
        if "age" in meta.columns and meta["age"].notna().all() and meta["age"].nunique() > 1:
            age = pd.to_numeric(meta["age"], errors="coerce")
            design["age"] = (age - age.mean()) / age.std(ddof=0)
            covariates.append("age")
        if "sex" in meta.columns and meta["sex"].nunique() > 1:
            design["sex"] = (meta["sex"].astype(str)
                             == sorted(meta["sex"].astype(str).unique())[0]).astype(float)
            covariates.append("sex")
        logger.info("%s design: %s", tag, list(design.columns))

        for transform in ("asin", "logit"):
            res = propeller(props, design, "condition", transform=transform)
            if res.empty:
                continue
            res.insert(0, "dataset", tag)
            res["case"], res["control"] = case, control
            res["covariates"] = "+".join(covariates) if covariates else "none"
            res["mean_prop_case"] = [props.loc[meta["condition"] == case, l].mean()
                                     for l in res["shared_label"]]
            res["mean_prop_control"] = [props.loc[meta["condition"] == control, l].mean()
                                        for l in res["shared_label"]]
            res["n_case_patients"] = int((meta["condition"] == case).sum())
            res["n_control_patients"] = int((meta["condition"] == control).sum())
            results.append(res)
            if transform == "asin":
                logger.info("%s propeller (asin):\n%s", tag,
                            res[["shared_label", "coefficient", "moderated_t", "pvalue",
                                 "fdr", "mean_prop_case", "mean_prop_control"]].to_string(index=False))
                summaries[tag] = {
                    "n_case_patients": int((meta["condition"] == case).sum()),
                    "n_control_patients": int((meta["condition"] == control).sum()),
                    "covariates": covariates,
                    "prior_df_d0": float(res["prior_df_d0"].iloc[0]),
                    "n_fdr_significant": int((res["fdr"] <= cfg["thresholds"]["fdr"]).sum()),
                    "significant_labels": res.loc[res["fdr"] <= cfg["thresholds"]["fdr"],
                                                  "shared_label"].tolist(),
                    "results": res.to_dict(orient="records"),
                }
        props.to_csv(tables / f"17_abundance_proportions_{tag.lower()}.csv")
        counts.to_csv(tables / f"17_abundance_counts_{tag.lower()}.csv")

    allres = pd.concat(results, ignore_index=True)
    allres.to_csv(tables / "17_abundance_propeller.csv", index=False)

    # agreement with the Mann-Whitney substitution it replaces
    agreement = {}
    for tag, old_file in (("ICANS", "icans_abundance.csv"), ("AD", "ad_abundance.csv")):
        old_path = tables / old_file
        if not old_path.exists():
            continue
        old = pd.read_csv(old_path)
        new = allres[(allres["dataset"] == tag) & (allres["transform"] == "asin")]
        merged = old.merge(new, on="shared_label", suffixes=("_mw", "_prop"))
        if merged.empty:
            continue
        rho = merged["log2fc"].corr(merged["coefficient"], method="spearman")
        agreement[tag] = {
            "n_labels_compared": int(len(merged)),
            "spearman_effect_direction": float(rho) if rho == rho else None,
            "mannwhitney_fdr_hits": int((merged["fdr_mw"] <= 0.05).sum()),
            "propeller_fdr_hits": int((merged["fdr_prop"] <= 0.05).sum()),
        }
    logger.info("agreement with the previous Mann-Whitney: %s", agreement)

    write_json(tables / "17_abundance_summary.json", {
        "method": ("propeller (speckle) reimplemented in Python: variance-stabilising transform "
                   "of per-patient cell-type proportions, linear model per cell type, limma "
                   "squeezeVar/fitFDist empirical-Bayes moderation across cell types, BH across "
                   "cell types"),
        "transforms": ["asin (primary)", "logit (sensitivity)"],
        "replaces": "patient-level Mann-Whitney on raw proportions",
        "datasets": summaries,
        "agreement_with_mannwhitney": agreement,
        "note": ("ICANS has no per-patient age or sex in the public deposit, so only AD carries "
                 "covariates, as elsewhere in this pipeline."),
    })

    # ---------------- figure ----------------
    prim = allres[allres["transform"] == "asin"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=False)
    for ax, tag in zip(axes, ["ICANS", "AD"]):
        sub = prim[prim["dataset"] == tag].sort_values("coefficient")
        if sub.empty:
            continue
        colors = ["#D55E00" if f <= 0.05 else "#B0B0B0" for f in sub["fdr"]]
        ax.barh(sub["shared_label"], sub["coefficient"], color=colors,
                xerr=[sub["coefficient"] - sub["ci_low"], sub["ci_high"] - sub["coefficient"]],
                error_kw={"lw": 0.8, "ecolor": "#444444"})
        ax.axvline(0, color="black", lw=0.8)
        n_case = int(sub["n_case_patients"].iloc[0]); n_ctrl = int(sub["n_control_patients"].iloc[0])
        ax.set_title(f"{tag}: {sub['case'].iloc[0]} vs {sub['control'].iloc[0]}\n"
                     f"n={n_case} vs {n_ctrl} patients, covariates: {sub['covariates'].iloc[0]}",
                     fontsize=10)
        ax.set_xlabel("propeller coefficient (asin-sqrt proportion)")
    fig.suptitle("Differential abundance by propeller (empirical-Bayes moderated); "
                 "orange = FDR < 0.05", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_abundance.{ext}", dpi=cfg["figures"]["dpi"],
                    bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 17_abundance_* tables and figure_abundance")


if __name__ == "__main__":
    main()
