"""Cross-disease concordance and the shared/distinct deliverable table."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve


def classify(row, fdr: float, log2fc: float) -> str:
    icans_sig = pd.notna(row.get("padj_icans")) and row["padj_icans"] <= fdr and abs(row["log2fc_icans"]) >= log2fc
    ad_sig = pd.notna(row.get("padj_ad")) and row["padj_ad"] <= fdr and abs(row["log2fc_ad"]) >= log2fc
    same_dir = np.sign(row.get("log2fc_icans", 0)) == np.sign(row.get("log2fc_ad", 0))
    if icans_sig and ad_sig and same_dir:
        return "shared"
    if icans_sig and not ad_sig:
        return "ICANS-only"
    if ad_sig and not icans_sig:
        return "AD-only"
    if icans_sig and ad_sig and not same_dir:
        return "discordant"
    return "neither"


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("cross", resolve("logs", cfg) / "07_crossdisease.log")
    tables = resolve("tables", cfg)
    fdr = cfg["thresholds"]["fdr"]
    log2fc = cfg["thresholds"]["log2fc"]

    icans = pd.read_csv(tables / "icans_pseudobulk_de.csv")
    ad = pd.read_csv(tables / "ad_pseudobulk_de.csv")
    icans = icans.rename(columns={"log2FoldChange": "log2fc_icans", "padj": "padj_icans", "pvalue": "pvalue_icans"})
    ad = ad.rename(columns={"log2FoldChange": "log2fc_ad", "padj": "padj_ad", "pvalue": "pvalue_ad"})

    merged = icans.merge(ad, on=["gene", "shared_label"], how="outer")
    merged["category"] = merged.apply(lambda r: classify(r, fdr, log2fc), axis=1)
    merged.to_csv(tables / "crossdisease_gene_table.csv", index=False)

    gene_summary = (
        merged.groupby(["shared_label", "category"]).size().rename("n").reset_index()
    )
    gene_summary.to_csv(tables / "shared_distinct_genes.csv", index=False)

    # Spearman concordance of log2FC by cell type
    conc_rows = []
    scatter_rows = []
    for label, sub in merged.groupby("shared_label"):
        both = sub.dropna(subset=["log2fc_icans", "log2fc_ad"])
        if len(both) < 10:
            continue
        rho, p = stats.spearmanr(both["log2fc_icans"], both["log2fc_ad"])
        conc_rows.append({"shared_label": label, "n_genes": int(len(both)), "spearman_rho": float(rho), "pvalue": float(p)})
        scatter_rows.append(both.assign(shared_label=label))
    conc = pd.DataFrame(conc_rows)
    conc.to_csv(tables / "crossdisease_concordance.csv", index=False)
    if scatter_rows:
        pd.concat(scatter_rows, ignore_index=True).to_csv(tables / "crossdisease_log2fc_scatter.csv", index=False)

    # ligand-receptor shared/distinct
    focus_path = tables / "liana_focus_pairs.csv"
    lr_table = pd.DataFrame()
    if focus_path.exists():
        focus = pd.read_csv(focus_path)
        mag = "magnitude_rank" if "magnitude_rank" in focus.columns else focus.columns[-1]
        rows = []
        for pair, sub in focus.groupby("pair"):
            icans_runs = sub[sub["run"].str.startswith("ICANS_")]
            ad_runs = sub[sub["run"].str.startswith("AD_")]
            icans_hit = (icans_runs[mag] <= 0.10).any() if not icans_runs.empty else False
            ad_hit = (ad_runs[mag] <= 0.10).any() if not ad_runs.empty else False
            if icans_hit and ad_hit:
                cat = "shared"
            elif icans_hit:
                cat = "ICANS-only"
            elif ad_hit:
                cat = "AD-only"
            else:
                cat = "neither"
            rows.append({"pair": pair, "category": cat, "best_rank_icans": icans_runs[mag].min() if not icans_runs.empty else np.nan, "best_rank_ad": ad_runs[mag].min() if not ad_runs.empty else np.nan})
        lr_table = pd.DataFrame(rows)
        lr_table.to_csv(tables / "shared_distinct_ligand_receptor.csv", index=False)

    for src, dest_lfc, dest_se, dest_lo, dest_hi in [
        (icans, "log2fc_icans", "lfcse_icans", "ci_low_icans", "ci_high_icans"),
        (ad, "log2fc_ad", "lfcse_ad", "ci_low_ad", "ci_high_ad"),
    ]:
        if "lfcSE" in src.columns:
            merged = merged.merge(
                src[["gene", "shared_label", "lfcSE"]].rename(columns={"lfcSE": dest_se}),
                on=["gene", "shared_label"],
                how="left",
            )
            merged[dest_lo] = merged[dest_lfc] - 1.96 * merged[dest_se]
            merged[dest_hi] = merged[dest_lfc] + 1.96 * merged[dest_se]

    pathway_table = pd.DataFrame()
    gsea_path = tables / "gsea_nes_fdr_summary.csv"
    if gsea_path.exists():
        gsea = pd.read_csv(gsea_path)
        icans_g = gsea[gsea["tag"].astype(str).str.startswith("icans_")].copy()
        ad_g = gsea[gsea["tag"].astype(str).str.startswith("ad_")].copy()
        icans_g["pathway"] = icans_g["library"].astype(str) + " | " + icans_g["Term"].astype(str)
        ad_g["pathway"] = ad_g["library"].astype(str) + " | " + ad_g["Term"].astype(str)
        icans_best = icans_g.sort_values("FDR q-val").groupby("pathway", as_index=False).first()
        ad_best = ad_g.sort_values("FDR q-val").groupby("pathway", as_index=False).first()
        pathway_table = icans_best.merge(ad_best, on="pathway", how="outer", suffixes=("_icans", "_ad"))
        rows = []
        for _, row in pathway_table.iterrows():
            icans_sig = pd.notna(row.get("FDR q-val_icans")) and row["FDR q-val_icans"] <= fdr
            ad_sig = pd.notna(row.get("FDR q-val_ad")) and row["FDR q-val_ad"] <= fdr
            same_dir = np.sign(row.get("NES_icans", 0) or 0) == np.sign(row.get("NES_ad", 0) or 0)
            if icans_sig and ad_sig and same_dir:
                cat = "shared"
            elif icans_sig and not ad_sig:
                cat = "ICANS-only"
            elif ad_sig and not icans_sig:
                cat = "AD-only"
            elif icans_sig and ad_sig and not same_dir:
                cat = "discordant"
            else:
                cat = "neither"
            rows.append(
                {
                    "pathway": row["pathway"],
                    "category": cat,
                    "NES_icans": row.get("NES_icans"),
                    "NES_ad": row.get("NES_ad"),
                    "FDR_icans": row.get("FDR q-val_icans"),
                    "FDR_ad": row.get("FDR q-val_ad"),
                }
            )
        pathway_table = pd.DataFrame(rows)
        pathway_table.to_csv(tables / "shared_distinct_pathways.csv", index=False)

    deliverable = []
    gene_cols = [
        c
        for c in [
            "gene",
            "shared_label",
            "log2fc_icans",
            "log2fc_ad",
            "ci_low_icans",
            "ci_high_icans",
            "ci_low_ad",
            "ci_high_ad",
            "padj_icans",
            "padj_ad",
            "pvalue_icans",
            "pvalue_ad",
        ]
        if c in merged.columns
    ]
    for cat in ["shared", "ICANS-only", "AD-only"]:
        genes = merged[merged["category"] == cat][gene_cols].copy()
        genes["feature_type"] = "gene"
        genes["feature"] = genes["gene"] + " | " + genes["shared_label"].astype(str)
        genes["category"] = cat
        genes["effect_icans"] = genes["log2fc_icans"]
        genes["effect_ad"] = genes["log2fc_ad"]
        genes["fdr_icans"] = genes["padj_icans"]
        genes["fdr_ad"] = genes["padj_ad"]
        deliverable.append(genes)
        if not pathway_table.empty:
            pw = pathway_table[pathway_table["category"] == cat].copy()
            pw["feature_type"] = "pathway"
            pw["feature"] = pw["pathway"]
            pw["effect_icans"] = pw["NES_icans"]
            pw["effect_ad"] = pw["NES_ad"]
            pw["fdr_icans"] = pw["FDR_icans"]
            pw["fdr_ad"] = pw["FDR_ad"]
            deliverable.append(pw)
        if not lr_table.empty:
            lr = lr_table[lr_table["category"] == cat].copy()
            lr["feature_type"] = "ligand-receptor"
            lr["feature"] = lr["pair"]
            lr["effect_icans"] = lr["best_rank_icans"]
            lr["effect_ad"] = lr["best_rank_ad"]
            lr["fdr_icans"] = np.nan
            lr["fdr_ad"] = np.nan
            deliverable.append(lr)
    final = pd.concat(deliverable, ignore_index=True) if deliverable else pd.DataFrame()
    keep = [
        c
        for c in [
            "category",
            "feature_type",
            "feature",
            "effect_icans",
            "effect_ad",
            "ci_low_icans",
            "ci_high_icans",
            "ci_low_ad",
            "ci_high_ad",
            "fdr_icans",
            "fdr_ad",
            "log2fc_icans",
            "log2fc_ad",
        ]
        if c in final.columns
    ]
    final[keep].to_csv(tables / "shared_distinct_deliverable.csv", index=False)

    write_json(
        tables / "07_crossdisease_summary.json",
        {
            "n_shared_genes": int((merged["category"] == "shared").sum()),
            "n_icans_only": int((merged["category"] == "ICANS-only").sum()),
            "n_ad_only": int((merged["category"] == "AD-only").sum()),
            "n_shared_pathways": int((pathway_table["category"] == "shared").sum()) if not pathway_table.empty else 0,
            "n_icans_only_pathways": int((pathway_table["category"] == "ICANS-only").sum()) if not pathway_table.empty else 0,
            "n_ad_only_pathways": int((pathway_table["category"] == "AD-only").sum()) if not pathway_table.empty else 0,
            "n_shared_lr": int((lr_table["category"] == "shared").sum()) if not lr_table.empty else 0,
            "concordance": conc.to_dict(orient="records"),
        },
    )
    logger.info("cross-disease table written")


if __name__ == "__main__":
    main()
