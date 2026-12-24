"""Build core and activation signatures from ICANS DE, then run GSEA."""
from __future__ import annotations

import sys
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.genes import exclusion_mask
from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

ACTIVATION_HINTS = {
    "MKI67", "TOP2A", "PCNA", "STMN1", "TYMS", "CDK1", "UBE2C", "BIRC5",
    "GZMA", "GZMB", "GZMK", "PRF1", "IFNG", "IL2RA", "TNFRSF9", "CD69",
    "HLA-DRA", "HLA-DRB1", "ICOS", "PDCD1", "LAG3", "HAVCR2", "CTLA4",
    "CAR_transcript", "CAR",
}
CORE_HINTS = {
    "CXCR6", "CCL5", "GZMA", "GZMK", "NKG7", "CST7", "ITGA1", "ITGAE",
    "CCR5", "CXCR3", "CD44", "LGALS1", "S100A4", "ANXA1", "ID2", "RUNX3",
}


def pick_signature_genes(de: pd.DataFrame, excluded: set[str], fdr: float, log2fc: float) -> pd.DataFrame:
    work = de.copy()
    work = work[~work["gene"].isin(excluded)]
    work = work[(work["padj"].fillna(1) <= fdr) & (work["log2FoldChange"] >= log2fc)]
    return work.sort_values(["padj", "log2FoldChange"], ascending=[True, False])


def split_core_activation(genes: list[str]) -> tuple[list[str], list[str]]:
    activation = [g for g in genes if g in ACTIVATION_HINTS or g.startswith("HLA-")]
    core = [g for g in genes if g not in activation]
    # keep cytotoxicity/homing genes in core even if they also look activated
    for g in genes:
        if g in CORE_HINTS and g not in core and g != "CXCR6":
            core.append(g)
            if g in activation and g not in {"MKI67", "TOP2A", "PCNA", "CDK1"}:
                activation = [x for x in activation if x != g]
    return core, activation


def ranked_list(de: pd.DataFrame, label: str | None = None) -> pd.Series:
    work = de.copy()
    if label is not None and "shared_label" in work.columns:
        work = work[work["shared_label"] == label]
    work = work.dropna(subset=["log2FoldChange"])
    work["rank"] = work["log2FoldChange"] * -np.log10(work["pvalue"].clip(lower=1e-300))
    work = work.groupby("gene")["rank"].max().sort_values(ascending=False)
    return work


def run_gsea(rank: pd.Series, outdir: Path, tag: str) -> pd.DataFrame:
    outdir.mkdir(parents=True, exist_ok=True)
    frames = []
    libraries = {
        "hallmark": "MSigDB_Hallmark_2020",
        "kegg": "KEGG_2021_Human",
    }
    rnk = rank.reset_index()
    rnk.columns = ["gene", "score"]
    for name, lib in libraries.items():
        try:
            pre = gp.prerank(
                rnk=rnk,
                gene_sets=lib,
                outdir=str(outdir / f"{tag}_{name}"),
                seed=42,
                verbose=False,
                min_size=10,
                max_size=500,
            )
            res = pre.res2d.copy()
            res["library"] = name
            res["tag"] = tag
            frames.append(res)
        except Exception as exc:
            print(f"GSEA {tag} {name} failed: {exc}")
    # Su et al. TRM-like set from Banovich/Su markers
    trm = {
        "SU_TRM": ["CXCR6", "ITGAE", "CD69", "ITGA1", "PDCD1", "ZNF683", "RGS1", "CXCR3", "CCR5"]
    }
    try:
        pre = gp.prerank(
            rnk=rnk,
            gene_sets=trm,
            outdir=str(outdir / f"{tag}_trm"),
            seed=42,
            verbose=False,
            min_size=3,
            max_size=500,
        )
        res = pre.res2d.copy()
        res["library"] = "trm"
        res["tag"] = tag
        frames.append(res)
    except Exception as exc:
        print(f"GSEA {tag} trm failed: {exc}")
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("signature", resolve("logs", cfg) / "04_signature.log")
    tables = resolve("tables", cfg)
    processed = resolve("processed", cfg)

    import scanpy as sc

    icans = sc.read_h5ad(processed / "icans_annotated.h5ad")
    de_case = pd.read_csv(tables / "icans_pseudobulk_de.csv")
    de_cx = pd.read_csv(tables / "icans_cxcr6pos_vs_neg_de.csv")
    de_mod_path = tables / "icans_cxcr6_module_high_vs_low_de.csv"
    de_mod = pd.read_csv(de_mod_path) if de_mod_path.exists() else pd.DataFrame()
    de_ad = pd.read_csv(tables / "ad_pseudobulk_de.csv")
    excluded = exclusion_mask(icans.var_names, cfg, extra=[icans.uns.get("car_feature")] if icans.uns.get("car_feature") else None)
    pd.Series(sorted(excluded), name="gene").to_csv(tables / "signature_exclusion_list.csv", index=False)

    fdr = cfg["thresholds"]["fdr"]
    log2fc = cfg["thresholds"]["log2fc"]

    def build_sig(de_cx_local: pd.DataFrame) -> dict:
        case_hits = pick_signature_genes(de_case, excluded, fdr, log2fc)
        cx_hits = pick_signature_genes(de_cx_local, excluded, fdr, log2fc) if not de_cx_local.empty else pd.DataFrame()
        genes_case = set(case_hits["gene"]) if not case_hits.empty else set()
        genes_cx = set(cx_hits["gene"]) if not cx_hits.empty else set()
        intersect = sorted(genes_case & genes_cx) if genes_cx else sorted(genes_case)
        if len(intersect) < 8:
            logger.warning("intersection small (%s); using contrast top genes then case hits", len(intersect))
            source = cx_hits if not cx_hits.empty else case_hits
            intersect = source["gene"].head(40).tolist()
        core, activation = split_core_activation(intersect)
        core = [g for g in core if g != "CXCR6"]
        activation = [g for g in activation if g != "CXCR6"]
        if len(core) < 5:
            core = [g for g in intersect if g not in activation][:25]
        return {
            "core": core,
            "activation": activation,
            "n_core": len(core),
            "n_activation": len(activation),
            "excluded_n": len(excluded),
        }

    sig = build_sig(de_cx)
    sig["definition"] = "CXCR6 count threshold > 0"
    write_json(tables / "signatures.json", sig)
    pd.DataFrame({"gene": sig["core"], "weight": 1.0, "signature": "core"}).to_csv(tables / "core_signature.csv", index=False)
    pd.DataFrame({"gene": sig["activation"], "weight": 1.0, "signature": "activation"}).to_csv(
        tables / "activation_signature.csv", index=False
    )

    if not de_mod.empty:
        sig_mod = build_sig(de_mod)
        sig_mod["definition"] = "continuous CXCR6 module score, patient median split"
        write_json(tables / "signatures_module.json", sig_mod)
        overlap = {
            "core_count": sig["core"],
            "core_module": sig_mod["core"],
            "activation_count": sig["activation"],
            "activation_module": sig_mod["activation"],
            "core_jaccard": (
                len(set(sig["core"]) & set(sig_mod["core"])) / len(set(sig["core"]) | set(sig_mod["core"]))
                if (sig["core"] or sig_mod["core"])
                else np.nan
            ),
            "disagree": set(sig["core"]) != set(sig_mod["core"]) or set(sig["activation"]) != set(sig_mod["activation"]),
        }
        write_json(tables / "04_signature_sensitivity.json", overlap)

    gsea_frames = []
    tlabels = ["CD4 T", "CD4 TEM", "CD8 T", "CD8 TEM"]
    for label in tlabels:
        rank = ranked_list(de_case, label)
        if rank.empty:
            continue
        gsea_frames.append(run_gsea(rank, resolve("results", cfg) / "gsea", f"icans_{label.replace(' ', '_')}"))
        rank_ad = ranked_list(de_ad, label)
        if not rank_ad.empty:
            gsea_frames.append(run_gsea(rank_ad, resolve("results", cfg) / "gsea", f"ad_{label.replace(' ', '_')}"))
    if not de_cx.empty:
        gsea_frames.append(run_gsea(ranked_list(de_cx), resolve("results", cfg) / "gsea", "icans_cxcr6"))
    if not de_mod.empty:
        gsea_frames.append(run_gsea(ranked_list(de_mod), resolve("results", cfg) / "gsea", "icans_cxcr6_module"))
    gsea = pd.concat([g for g in gsea_frames if g is not None and not g.empty], ignore_index=True) if gsea_frames else pd.DataFrame()
    if not gsea.empty:
        gsea.to_csv(tables / "gsea_results.csv", index=False)
        keep_cols = [c for c in ["tag", "library", "Term", "NES", "FDR q-val", "NOM p-val", "ES"] if c in gsea.columns]
        gsea[keep_cols].to_csv(tables / "gsea_nes_fdr_summary.csv", index=False)
    logger.info("core signature n=%s activation n=%s", sig["n_core"], sig["n_activation"])


if __name__ == "__main__":
    main()
