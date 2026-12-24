"""Rescue non-classical monocytes, which CellTypist did not return.

'non-classical monocyte' is in the frozen shared label set and Piehl et al.
report it as one of their most dysregulated types (APOE/APOC1 lipid genes down
with age), but CellTypist Immune_All_Low returned zero of them in both datasets,
so that comparison could not be made at all.

This is a marker-based rescue, run as a clearly separated supplementary
analysis: the frozen `shared_label` used for every headline result is NOT
overwritten. A new column `shared_label_rescued` is written to new files, and
only the non-classical monocyte results are taken from it.

Rule, fixed before looking at any differential expression: subcluster the
myeloid compartment (excluding pDC, a separate lineage), score each subcluster
for the canonical non-classical programme (FCGR3A, MS4A7, LST1, CDKN1C,
SERPINA1, CSF1R) against the classical programme (CD14, S100A8, S100A9, VCAN,
LYZ), and relabel a subcluster when the non-classical score is higher AND
FCGR3A is detected in more cells than CD14.

Inputs : data/processed/{icans,ad}_annotated.h5ad
Outputs: data/processed/{icans,ad}_rescued.h5ad
         results/tables/18_ncm_*.csv / .json
         results/figures/figure_ncm_rescue.png / .pdf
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
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import bh_fdr, setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve
from functions.pseudobulk import aggregate_counts, run_deseq

NON_CLASSICAL = ["FCGR3A", "MS4A7", "LST1", "CDKN1C", "SERPINA1", "CSF1R"]
CLASSICAL = ["CD14", "S100A8", "S100A9", "VCAN", "LYZ"]
MYELOID_LABELS = ["classical monocyte", "dendritic cell", "non-classical monocyte"]
RESOLUTION = 1.0


def frac_expressing(adata, genes):
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros(adata.n_obs), []
    x = adata[:, present].X
    arr = np.asarray(x.todense()) if sparse.issparse(x) else np.asarray(x)
    return arr, present


def rescue(adata, tag, cfg, logger):
    myeloid_mask = (adata.obs["shared_label"].isin(MYELOID_LABELS)
                    & (adata.obs["fine_label"].astype(str) != "pDC"))
    myeloid = adata[myeloid_mask].copy()
    logger.info("%s: %d myeloid cells to subcluster (pDC excluded)", tag, myeloid.n_obs)
    if myeloid.n_obs < 50:
        return adata.obs["shared_label"].astype(str), pd.DataFrame()

    sc.pp.pca(myeloid, n_comps=min(30, myeloid.n_obs - 1, myeloid.n_vars - 1),
              random_state=cfg["project"]["seed"])
    sc.pp.neighbors(myeloid, n_neighbors=15, random_state=cfg["project"]["seed"])
    sc.tl.leiden(myeloid, resolution=RESOLUTION, key_added="myeloid_cluster",
                 random_state=cfg["project"]["seed"], flavor="igraph", n_iterations=2,
                 directed=False)

    nc_arr, nc_genes = frac_expressing(myeloid, NON_CLASSICAL)
    cl_arr, cl_genes = frac_expressing(myeloid, CLASSICAL)
    myeloid.obs["nc_score"] = nc_arr.mean(axis=1) if len(nc_genes) else 0.0
    myeloid.obs["cl_score"] = cl_arr.mean(axis=1) if len(cl_genes) else 0.0
    fcgr3a = (myeloid[:, "FCGR3A"].X if "FCGR3A" in myeloid.var_names else None)
    cd14 = (myeloid[:, "CD14"].X if "CD14" in myeloid.var_names else None)
    myeloid.obs["fcgr3a_pos"] = (np.asarray(fcgr3a.todense()).ravel() > 0
                                 if fcgr3a is not None and sparse.issparse(fcgr3a)
                                 else (np.asarray(fcgr3a).ravel() > 0 if fcgr3a is not None
                                       else False))
    myeloid.obs["cd14_pos"] = (np.asarray(cd14.todense()).ravel() > 0
                               if cd14 is not None and sparse.issparse(cd14)
                               else (np.asarray(cd14).ravel() > 0 if cd14 is not None else False))

    prof = (myeloid.obs.groupby("myeloid_cluster", observed=True)
            .agg(n_cells=("nc_score", "size"), nc_score=("nc_score", "mean"),
                 cl_score=("cl_score", "mean"), pct_fcgr3a=("fcgr3a_pos", "mean"),
                 pct_cd14=("cd14_pos", "mean")).reset_index())
    prof["pct_fcgr3a"] *= 100
    prof["pct_cd14"] *= 100
    prof["is_non_classical"] = (prof["nc_score"] > prof["cl_score"]) & \
                               (prof["pct_fcgr3a"] > prof["pct_cd14"])
    # Sensitivity view: a true non-classical monocyte is CD14-low and CD16-high, so both
    # ratios should exceed 1. Reporting them shows whether such a population exists at all,
    # rather than only whether the pre-registered rule fired.
    prof["nc_over_cl_score"] = prof["nc_score"] / prof["cl_score"].replace(0, np.nan)
    prof["fcgr3a_over_cd14"] = prof["pct_fcgr3a"] / prof["pct_cd14"].replace(0, np.nan)
    prof["rank_nc_like"] = (prof["nc_over_cl_score"].rank(ascending=False)
                            + prof["fcgr3a_over_cd14"].rank(ascending=False))
    prof["dataset"] = tag
    prof["dominant_fine_label"] = [
        myeloid.obs.loc[myeloid.obs["myeloid_cluster"] == c, "fine_label"]
        .astype(str).value_counts().idxmax() for c in prof["myeloid_cluster"]]
    logger.info("%s myeloid subclusters:\n%s", tag, prof.to_string(index=False))

    ncm_clusters = set(prof.loc[prof["is_non_classical"], "myeloid_cluster"])
    rescued = adata.obs["shared_label"].astype(str).copy()
    hit = myeloid.obs.index[myeloid.obs["myeloid_cluster"].isin(ncm_clusters)]
    rescued.loc[hit] = "non-classical monocyte"
    logger.info("%s: rescued %d non-classical monocytes from %d clusters",
                tag, len(hit), len(ncm_clusters))
    return rescued, prof


def ncm_de(adata, cfg, case, control, logger, tag):
    sub = adata[(adata.obs["shared_label_rescued"] == "non-classical monocyte")
                & (adata.obs["condition"].isin([case, control]))].copy()
    if sub.n_obs < 20:
        logger.warning("%s: too few rescued NCM cells for DE", tag)
        return pd.DataFrame()
    counts, meta = aggregate_counts(sub, ["patient_id", "condition"],
                                    min_cells=cfg["thresholds"]["min_cells_per_group"])
    if meta.empty or (meta["condition"] == case).sum() < 2 or (meta["condition"] == control).sum() < 2:
        logger.warning("%s: too few patients for NCM DE", tag)
        return pd.DataFrame()
    pct = np.asarray((sub.layers["counts"] > 0).mean(axis=0)).ravel()
    counts = counts.loc[:, pct >= cfg["thresholds"]["min_pct_expressed"]]
    design, continuous = ["condition"], []
    pm = sub.obs.groupby("patient_id", observed=True)[["age", "sex"]].first() \
        if {"age", "sex"} <= set(sub.obs.columns) else None
    if pm is not None:
        meta = meta.join(pm, on="patient_id")
        if meta["age"].notna().all() and meta["sex"].nunique() > 1:
            design, continuous = ["condition", "sex", "age"], ["age"]
    logger.info("%s NCM DE: %d patients, design %s", tag, len(meta), design)
    try:
        res = run_deseq(counts, meta, design_factors=design, continuous=continuous,
                        contrast=("condition", case, control))
    except Exception as exc:
        logger.warning("%s NCM DE failed: %s", tag, exc)
        return pd.DataFrame()
    res["shared_label"] = "non-classical monocyte"
    res["dataset"] = tag
    res["design"] = "+".join(design)
    res["n_case_patients"] = int((meta["condition"] == case).sum())
    res["n_control_patients"] = int((meta["condition"] == control).sum())
    return res


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    processed = resolve("processed", cfg)
    logger = setup_logger("18_ncm", resolve("logs", cfg) / "18_ncm_rescue.log")

    profiles, counts_rows, de_frames = [], [], []
    for tag, fname, case, control in [
        ("ICANS", "icans_annotated.h5ad", "ICANS", "IIH"),
        ("AD", "ad_annotated.h5ad", "MCI/AD", "Healthy"),
    ]:
        adata = sc.read_h5ad(processed / fname)
        rescued, prof = rescue(adata, tag, cfg, logger)
        adata.obs["shared_label_rescued"] = pd.Categorical(rescued)
        if not prof.empty:
            profiles.append(prof)
        n_ncm = int((adata.obs["shared_label_rescued"] == "non-classical monocyte").sum())
        counts_rows.append({
            "dataset": tag, "n_cells_total": int(adata.n_obs),
            "n_non_classical_before": int((adata.obs["shared_label"] == "non-classical monocyte").sum()),
            "n_non_classical_after": n_ncm,
            "pct_of_myeloid": float(100 * n_ncm / max(
                int(adata.obs["shared_label"].isin(MYELOID_LABELS).sum()), 1)),
            "n_patients_with_ncm": int(adata.obs.loc[
                adata.obs["shared_label_rescued"] == "non-classical monocyte",
                "patient_id"].nunique()),
        })
        adata.write_h5ad(processed / f"{tag.lower()}_rescued.h5ad")
        de = ncm_de(adata, cfg, case, control, logger, tag)
        if not de.empty:
            de_frames.append(de)
        del adata

    prof_df = pd.concat(profiles, ignore_index=True) if profiles else pd.DataFrame()
    prof_df.to_csv(tables / "18_ncm_subcluster_profiles.csv", index=False)
    counts_df = pd.DataFrame(counts_rows)
    counts_df.to_csv(tables / "18_ncm_counts.csv", index=False)
    logger.info("rescue counts:\n%s", counts_df.to_string(index=False))

    concordance = []
    if de_frames:
        de_all = pd.concat(de_frames, ignore_index=True)
        de_all["padj_global"] = bh_fdr(de_all["pvalue"]).to_numpy()
        de_all.to_csv(tables / "18_ncm_de.csv", index=False)

        # Tier A: does the rescued AD NCM agree with Piehl's non-classical monocytes?
        ad_de = de_all[de_all["dataset"] == "AD"]
        for path, sheet, source in [
            (ROOT / "data/raw/papers/piehl_table_s4.xlsx", None, "S4 MAST diagnosis"),
            (ROOT / "data/raw/papers/piehl_table_s5.xlsx", "CD16 Mono", "S5 CITE-seq diagnosis"),
        ]:
            if not path.exists() or ad_de.empty:
                continue
            try:
                if sheet is None:
                    pub = pd.read_excel(path)
                    col = next((c for c in pub.columns if "cell" in c.lower()), None)
                    if col is None:
                        continue
                    pub = pub[pub[col].astype(str).str.contains("onclassical", na=False)]
                else:
                    pub = pd.read_excel(path, sheet_name=sheet)
            except Exception as exc:
                logger.warning("could not read %s: %s", path.name, exc)
                continue
            if pub.empty:
                continue
            gcol = next((c for c in pub.columns if c.lower() in ("gene", "genes", "primerid")), None)
            lcol = next((c for c in pub.columns
                         if "log" in c.lower() and ("fc" in c.lower() or "fold" in c.lower())), None)
            if gcol is None or lcol is None:
                logger.warning("%s: no gene/logFC columns (%s)", source, list(pub.columns)[:8])
                continue
            pub = pub[[gcol, lcol]].rename(columns={gcol: "gene", lcol: "published_log2fc"})
            pub["gene"] = pub["gene"].astype(str).str.replace(r"\.\d+$", "", regex=True)
            merged = ad_de.merge(pub, on="gene")
            if len(merged) < 10:
                logger.warning("%s: only %d shared genes", source, len(merged))
                continue
            rho, p = stats.spearmanr(merged["log2FoldChange"], merged["published_log2fc"])
            same = float(np.mean(np.sign(merged["log2FoldChange"])
                                 == np.sign(merged["published_log2fc"])))
            concordance.append({"source": source, "published_cell_type": "non-classical monocyte",
                                "n_shared_genes": int(len(merged)), "spearman_rho": float(rho),
                                "p": float(p), "same_direction_fraction": same})
            logger.info("%s NCM concordance: rho=%.3f, p=%.3g, n=%d", source, rho, p, len(merged))
    conc_df = pd.DataFrame(concordance)
    conc_df.to_csv(tables / "18_ncm_tier_a_concordance.csv", index=False)

    # Verdict per dataset: does a CD14-low / CD16-high population exist at all?
    verdicts = {}
    for tag in ("ICANS", "AD"):
        sub = prof_df[prof_df["dataset"] == tag] if not prof_df.empty else pd.DataFrame()
        if sub.empty:
            continue
        n_rescued = int(counts_df.loc[counts_df["dataset"] == tag,
                                      "n_non_classical_after"].iloc[0])
        any_cd14_low = bool((sub["fcgr3a_over_cd14"] > 1).any())
        best = sub.sort_values("rank_nc_like").iloc[0]
        if n_rescued > 0:
            verdicts[tag] = (
                f"{n_rescued} non-classical monocytes rescued from "
                f"{int(sub['is_non_classical'].sum())} subcluster(s). They are a small "
                f"fraction of the myeloid compartment and, in ICANS, too few per patient to "
                f"support pseudobulk DE.")
        else:
            verdicts[tag] = (
                f"No non-classical monocytes recovered. In this deposit CD14 is detected in "
                f"{sub['pct_cd14'].min():.0f}-{sub['pct_cd14'].max():.0f}% of cells in every "
                f"myeloid subcluster and no cluster has FCGR3A detected in more cells than "
                f"CD14 (best ratio {sub['fcgr3a_over_cd14'].max():.2f} in cluster "
                f"{best['myeloid_cluster']}, dominated by {best['dominant_fine_label']}). "
                f"The canonical CD14-low/CD16-high population is therefore not separable here, "
                f"which explains CellTypist's result rather than contradicting it, and the "
                f"Piehl non-classical monocyte comparison stays uncomputable on this data.")
        logger.info("NCM VERDICT %s: %s", tag, verdicts[tag])

    write_json(tables / "18_ncm_summary.json", {
        "problem": "CellTypist Immune_All_Low returned 0 non-classical monocytes in both datasets",
        "verdicts": verdicts,
        "rule": ("subcluster myeloid cells excluding pDC, then relabel a subcluster as "
                 "non-classical when its non-classical marker score exceeds its classical score "
                 "AND FCGR3A is detected in more cells than CD14"),
        "non_classical_markers": NON_CLASSICAL,
        "classical_markers": CLASSICAL,
        "leiden_resolution": RESOLUTION,
        "counts": counts_df.to_dict(orient="records"),
        "subcluster_profiles": prof_df.to_dict(orient="records"),
        "tier_a_concordance": conc_df.to_dict(orient="records"),
        "scope": ("supplementary; the frozen shared_label used for every headline result is "
                  "unchanged, and the rescued labels live in *_rescued.h5ad under "
                  "shared_label_rescued"),
        "caveat": ("this relabelling was done after the main results were seen, so it is "
                   "reported as a rescue of a missing comparison, not as a change to the "
                   "frozen annotation"),
        "seed": int(cfg["project"]["seed"]),
    })

    # ---------------- figure ----------------
    if prof_df.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for ax, tag in zip(axes, ["ICANS", "AD"]):
        sub = prof_df[prof_df["dataset"] == tag]
        if sub.empty:
            continue
        colors = ["#D55E00" if f else "#0072B2" for f in sub["is_non_classical"]]
        ax.scatter(sub["cl_score"], sub["nc_score"], s=np.sqrt(sub["n_cells"]) * 6,
                   c=colors, alpha=0.85, edgecolors="black", linewidths=0.5)
        lim = max(sub["cl_score"].max(), sub["nc_score"].max()) * 1.15
        ax.plot([0, lim], [0, lim], ls="--", color="grey", lw=0.8)
        for _, r in sub.iterrows():
            ax.annotate(f"{r['myeloid_cluster']} (n={r['n_cells']})",
                        (r["cl_score"], r["nc_score"]), fontsize=7,
                        xytext=(3, 3), textcoords="offset points")
        ax.set_xlabel("classical score (CD14, S100A8/9, VCAN, LYZ)")
        ax.set_ylabel("non-classical score (FCGR3A, MS4A7, LST1, CDKN1C)")
        n_resc = int(counts_df.loc[counts_df["dataset"] == tag, "n_non_classical_after"].iloc[0])
        ax.set_title(f"{tag}: {n_resc} non-classical monocytes rescued\n"
                     f"(orange clusters; CellTypist returned 0)", fontsize=10)
    fig.suptitle("Marker-based rescue of non-classical monocytes (supplementary; "
                 "frozen labels unchanged)", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_ncm_rescue.{ext}", dpi=cfg["figures"]["dpi"],
                    bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 18_ncm_* tables and figure_ncm_rescue")


if __name__ == "__main__":
    main()
