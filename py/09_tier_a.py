"""Tier A: concordance of this AD reanalysis against Piehl et al. supplementary tables."""
from __future__ import annotations

import sys
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

S4_MAP = {
    "CD4+ T Cells": "CD4 TEM",
    "CD4+_T_Cells": "CD4 TEM",
    "CD8+ T Cells": "CD8 TEM",
    "CD8+_T_Cells": "CD8 TEM",
    "T Regulatory Cells": "Treg",
    "T_Regulatory_Cells": "Treg",
    "NK Cells": "NK",
    "NK_Cells": "NK",
    "DC": "dendritic cell",
    "Classical Monocytes": "classical monocyte",
    "Classical_Monocytes": "classical monocyte",
    "Nonclassical Monoctyes": "non-classical monocyte",
    "Nonclassical_Monoctyes": "non-classical monocyte",
    "Nonclassical_Monocytes": "non-classical monocyte",
    "B Cells": "B/plasma",
    "Plasma Cells": "B/plasma",
}
S5_MAP = {
    "CD4 TEM": "CD4 TEM",
    "CD4 TCM": "CD4 T",
    "CD8 TEM": "CD8 TEM",
    "CD8 TCM": "CD8 T",
    "Treg": "Treg",
    "NK": "NK",
    "CD14 Mono": "classical monocyte",
    "CD16 Mono": "non-classical monocyte",
    "cDC2": "dendritic cell",
    "cDC1": "dendritic cell",
}


def clean_gene_name(value) -> str:
    if isinstance(value, pd.Timestamp):
        month = value.strftime("%b").upper()
        return f"{month}{value.day}"
    text = str(value).strip()
    return text


def read_excel(path: Path, sheet: str) -> pd.DataFrame:
    df = pd.read_excel(path, sheet_name=sheet)
    df.columns = [str(c).strip() for c in df.columns]
    if "gene" in df.columns:
        df["gene"] = df["gene"].map(clean_gene_name)
    return df


def spearman_vs_ours(published: pd.DataFrame, ours: pd.DataFrame, gene_col: str, lfc_col: str, label: str) -> dict:
    pub = published[[gene_col, lfc_col]].dropna().drop_duplicates(gene_col)
    mine = ours.loc[ours["shared_label"] == label, ["gene", "log2FoldChange"]].dropna()
    merged = pub.merge(mine, left_on=gene_col, right_on="gene", how="inner")
    if len(merged) < 10:
        return {"shared_label": label, "n_genes": int(len(merged)), "spearman_rho": np.nan, "pvalue": np.nan}
    rho, p = stats.spearmanr(merged[lfc_col], merged["log2FoldChange"])
    same_dir = float((np.sign(merged[lfc_col]) == np.sign(merged["log2FoldChange"])).mean())
    return {
        "shared_label": label,
        "n_genes": int(len(merged)),
        "spearman_rho": float(rho),
        "pvalue": float(p),
        "same_direction_fraction": same_dir,
    }


def ranked_from_published(df: pd.DataFrame, gene_col: str, lfc_col: str, p_col: str) -> pd.Series:
    work = df[[gene_col, lfc_col, p_col]].copy()
    work[gene_col] = work[gene_col].map(clean_gene_name)
    work[lfc_col] = pd.to_numeric(work[lfc_col], errors="coerce")
    work[p_col] = pd.to_numeric(work[p_col], errors="coerce")
    work = work.dropna()
    work["rank"] = work[lfc_col] * -np.log10(work[p_col].clip(lower=1e-300))
    ranked = work.groupby(gene_col)["rank"].max().sort_values(ascending=False)
    ranked.index = ranked.index.astype(str)
    return ranked


def gsea_signature(rank: pd.Series, genes: list[str], tag: str, outdir: Path) -> dict:
    present = [g for g in genes if g in rank.index]
    if len(present) < 3 or rank.empty:
        return {"tag": tag, "n_genes_in_rank": len(present), "NES": np.nan, "FDR": np.nan}
    rnk = rank.reset_index()
    rnk.columns = ["gene", "score"]
    try:
        pre = gp.prerank(
            rnk=rnk,
            gene_sets={"ICANS_CORE": present},
            outdir=str(outdir / tag),
            seed=42,
            verbose=False,
            min_size=3,
            max_size=500,
        )
        row = pre.res2d.iloc[0]
        return {
            "tag": tag,
            "n_genes_in_rank": len(present),
            "NES": float(row.get("NES", np.nan)),
            "FDR": float(row.get("FDR q-val", np.nan)),
            "ES": float(row.get("ES", np.nan)),
        }
    except Exception as exc:
        return {"tag": tag, "n_genes_in_rank": len(present), "error": str(exc)}


def published_hit(df: pd.DataFrame, gene: str, cell_type: str | None = None) -> dict:
    work = df.copy()
    if cell_type is not None and "cell_type" in work.columns:
        work = work[work["cell_type"].astype(str) == cell_type]
    hit = work[work["gene"].astype(str) == gene]
    if hit.empty:
        return {"gene": gene, "cell_type": cell_type, "found": False}
    row = hit.iloc[0]
    return {
        "gene": gene,
        "cell_type": cell_type,
        "found": True,
        "avg_log2FC": float(row.get("avg_log2FC", np.nan)),
        "BH": float(row.get("BH", row.get("p_val_adj", np.nan))),
    }


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("tiera", resolve("logs", cfg) / "09_tier_a.log")
    tables = resolve("tables", cfg)
    papers = resolve("raw_papers", cfg)
    outdir = resolve("results", cfg) / "gsea" / "tier_a"
    outdir.mkdir(parents=True, exist_ok=True)

    import json

    ad = pd.read_csv(tables / "ad_pseudobulk_de.csv")
    core = json.loads((tables / "signatures.json").read_text(encoding="utf-8")).get("core", [])

    s1 = read_excel(papers / "piehl_table_s1.xlsx", "Linear Modelling")
    s2_age = read_excel(papers / "piehl_table_s2.xlsx", "MAST age bin")
    s2_sex = read_excel(papers / "piehl_table_s2.xlsx", "MAST sex")
    s4 = read_excel(papers / "piehl_table_s4.xlsx", "MAST diagnosis")
    s4_adv = read_excel(papers / "piehl_table_s4.xlsx", "MAST diagnosis advanced")
    s6_olink = read_excel(papers / "piehl_table_s6.xlsx", "Olink")
    s6_soma = read_excel(papers / "piehl_table_s6.xlsx", "Somalogic")

    conc_rows = []
    gsea_rows = []
    for cell_type, label in S4_MAP.items():
        sub = s4[s4["cell_type"].astype(str) == cell_type]
        if sub.empty:
            continue
        rec = spearman_vs_ours(sub, ad, "gene", "avg_log2FC", label)
        rec["source"] = "S4 MAST diagnosis"
        rec["published_cell_type"] = cell_type
        conc_rows.append(rec)
        rank = ranked_from_published(sub, "gene", "avg_log2FC", "pval")
        gsea = gsea_signature(rank, core, f"s4_{cell_type.replace(' ', '_')}", outdir)
        gsea["source"] = "S4 MAST diagnosis"
        gsea["published_cell_type"] = cell_type
        gsea["shared_label"] = label
        gsea_rows.append(gsea)

    s5_path = papers / "piehl_table_s5.xlsx"
    xl = pd.ExcelFile(s5_path)
    s5_cd14 = pd.read_excel(s5_path, sheet_name="CD14 Mono")
    s5_cd14["gene"] = s5_cd14["gene"].map(clean_gene_name)
    for sheet, label in S5_MAP.items():
        if sheet not in xl.sheet_names:
            continue
        sub = pd.read_excel(xl, sheet_name=sheet)
        sub.columns = [str(c).strip() for c in sub.columns]
        if "gene" in sub.columns:
            sub["gene"] = sub["gene"].map(clean_gene_name)
        rec = spearman_vs_ours(sub, ad, "gene", "avg_log2FC", label)
        rec["source"] = "S5 CITE-seq diagnosis"
        rec["published_cell_type"] = sheet
        conc_rows.append(rec)
        p_col = "p_val" if "p_val" in sub.columns else "pval"
        rank = ranked_from_published(sub, "gene", "avg_log2FC", p_col)
        gsea = gsea_signature(rank, core, f"s5_{sheet.replace(' ', '_')}", outdir)
        gsea["source"] = "S5 CITE-seq diagnosis"
        gsea["published_cell_type"] = sheet
        gsea["shared_label"] = label
        gsea_rows.append(gsea)

    # S1 linear modelling uses the same gene / logFC / cell_type layout as S4.
    if {"gene", "avg_log2FC", "cell_type"}.issubset(s1.columns):
        for cell_type, label in S4_MAP.items():
            sub = s1[s1["cell_type"].astype(str) == cell_type]
            if sub.empty:
                continue
            rec = spearman_vs_ours(sub, ad, "gene", "avg_log2FC", label)
            rec["source"] = "S1 linear modelling"
            rec["published_cell_type"] = cell_type
            conc_rows.append(rec)

    published_hits = [
        published_hit(s4, "CXCR6", "CD8+_T_Cells"),
        published_hit(s4, "CXCR6", "T_Regulatory_Cells"),
        published_hit(s4, "FOXP3", "T_Regulatory_Cells"),
        published_hit(s4, "IL32", "T_Regulatory_Cells"),
        published_hit(s4, "APOC1", "Classical_Monocytes"),
        published_hit(s5_cd14, "APOC1"),
    ]
    s5_cd8 = pd.read_excel(s5_path, sheet_name="CD8 TEM")
    s5_cd8["gene"] = s5_cd8["gene"].map(clean_gene_name)
    cx = s5_cd8[s5_cd8["gene"].astype(str) == "CXCR6"]
    if not cx.empty:
        published_hits.append(
            {
                "gene": "CXCR6",
                "cell_type": "S5 CD8 TEM",
                "found": True,
                "avg_log2FC": float(cx.iloc[0]["avg_log2FC"]),
                "BH": float(cx.iloc[0].get("p_val_adj", cx.iloc[0].get("BH", np.nan))),
            }
        )

    s4_hits = s4[(s4["BH"] < 0.01) & (s4["avg_log2FC"].abs() > 0.25)]
    s4_type_counts = s4_hits["cell_type"].value_counts().rename("n_hits").reset_index()
    s4_type_counts.to_csv(tables / "tier_a_s4_published_hit_counts.csv", index=False)

    conc = pd.DataFrame(conc_rows)
    gsea = pd.DataFrame(gsea_rows)
    conc.to_csv(tables / "tier_a_spearman.csv", index=False)
    gsea.to_csv(tables / "tier_a_gsea_core.csv", index=False)
    pd.DataFrame(published_hits).to_csv(tables / "tier_a_published_key_genes.csv", index=False)

    s6_summary = {
        "olink_columns": list(s6_olink.columns),
        "somalogic_columns": list(s6_soma.columns),
        "olink_n": int(len(s6_olink)),
        "somalogic_n": int(len(s6_soma)),
        "note": "S6 is protein CXCL16 correlation, not a cell-type DE table. Used as context only.",
    }
    s2_summary = {
        "age_n": int(len(s2_age)),
        "sex_n": int(len(s2_sex)),
        "cxcr6_in_age": bool((s2_age["gene"].astype(str) == "CXCR6").any()) if "gene" in s2_age.columns else False,
        "cxcr6_in_sex": bool((s2_sex["gene"].astype(str) == "CXCR6").any()) if "gene" in s2_sex.columns else False,
    }
    s3_xl = pd.ExcelFile(papers / "piehl_table_s3.xlsx")
    summary = {
        "n_spearman_tests": int(len(conc)),
        "median_spearman_s4": float(conc.loc[conc["source"] == "S4 MAST diagnosis", "spearman_rho"].median()) if not conc.empty else np.nan,
        "cd8_tem_s5_spearman": conc.loc[
            (conc["source"] == "S5 CITE-seq diagnosis") & (conc["published_cell_type"] == "CD8 TEM"),
            "spearman_rho",
        ].tolist(),
        "core_gsea": gsea.to_dict(orient="records"),
        "published_key_genes": published_hits,
        "s2": s2_summary,
        "s3_sheets": s3_xl.sheet_names,
        "s4_advanced_n": int(len(s4_adv)),
        "s6": s6_summary,
        "s4_top_published_types": s4_type_counts.head(5).to_dict(orient="records"),
    }
    write_json(tables / "09_tier_a_summary.json", summary)
    logger.info("Tier A complete: %s", {k: summary[k] for k in ["n_spearman_tests", "median_spearman_s4", "cd8_tem_s5_spearman"]})


if __name__ == "__main__":
    main()
