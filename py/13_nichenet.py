"""Step 2.4: NicheNet ligand activity - which sender ligands explain the receiver's genes.

CellChat/LIANA ask which ligand-receptor pairs are co-expressed. NicheNet asks
the reverse: given the genes that changed in the receiver, which sender ligands
best explain them? There is no R here, so this is the NicheNet procedure run in
Python against NicheNet's own published prior model (Zenodo 3260758):

  activity(ligand) = how well that ligand's regulatory potential over the
  background genes separates the gene set of interest from the rest,
  scored as AUPR, AUROC and Pearson correlation (the metric the NicheNet
  paper uses), exactly as nichenetr::predict_ligand_activities does.

Receiver = CXCR6+ T cells at ICANS onset. Senders = myeloid cells and other T cells.

Inputs : data/raw/nichenet/{ligand_target_matrix,lr_network}.rds
         data/processed/icans_annotated.h5ad
         results/tables/{signatures.json,icans_cxcr6pos_vs_neg_de.csv,icans_pseudobulk_de.csv}
Outputs: results/tables/13_nichenet_*.csv / .json
         results/figures/figure_nichenet.png / .pdf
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
import rdata
import scanpy as sc
from scipy import sparse
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

MYELOID_LABELS = ["classical monocyte", "non-classical monocyte", "dendritic cell"]
T_LABELS = ["CD4 T", "CD8 T", "CD4 TEM", "CD8 TEM", "Treg"]
# Named in the guide as worth checking.
GUIDE_CANDIDATES = ["CXCL16", "IL16", "CD40LG", "IL18", "IL15", "CXCL12", "CCL5", "TNF", "IL1B"]
TOP_LIGANDS = 20
TOP_TARGETS = 25


def load_prior(nn_dir: Path, logger):
    lt = rdata.conversion.convert(rdata.parser.parse_file(nn_dir / "ligand_target_matrix.rds"))
    targets = np.asarray(lt.coords[list(lt.coords)[0]].values).astype(str)
    ligands = np.asarray(lt.coords[list(lt.coords)[1]].values).astype(str)
    matrix = pd.DataFrame(np.asarray(lt.values), index=targets, columns=ligands)
    lr = rdata.conversion.convert(rdata.parser.parse_file(nn_dir / "lr_network.rds"))
    lr = lr.rename(columns={"from": "ligand", "to": "receptor"})
    logger.info("prior: ligand-target %s, lr_network %s interactions, %d ligands",
                matrix.shape, len(lr), lr["ligand"].nunique())
    return matrix, lr


def expressed_genes(adata, labels, min_pct: float) -> set[str]:
    sub = adata[adata.obs["shared_label"].isin(labels)]
    if sub.n_obs == 0:
        return set()
    x = sub.layers["counts"] if "counts" in sub.layers else sub.X
    pct = np.asarray((x > 0).mean(axis=0)).ravel() if sparse.issparse(x) else (np.asarray(x) > 0).mean(axis=0)
    return set(np.asarray(sub.var_names)[pct >= min_pct])


def ligand_activities(matrix: pd.DataFrame, gene_set: set[str], background: set[str],
                      ligands: list[str]) -> pd.DataFrame:
    """NicheNet's predict_ligand_activities, in Python."""
    usable_bg = sorted(background & set(matrix.index))
    response = np.array([1 if g in gene_set else 0 for g in usable_bg])
    rows = []
    if response.sum() < 3 or response.sum() == len(response):
        return pd.DataFrame()
    sub = matrix.loc[usable_bg, [l for l in ligands if l in matrix.columns]]
    for ligand in sub.columns:
        potential = sub[ligand].to_numpy(dtype=float)
        if np.allclose(potential, potential[0]):
            continue
        rows.append({
            "ligand": ligand,
            "aupr": float(average_precision_score(response, potential)),
            "auroc": float(roc_auc_score(response, potential)),
            "pearson": float(np.corrcoef(potential, response)[0, 1]),
            "n_background": len(usable_bg),
            "n_geneset_in_background": int(response.sum()),
        })
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["aupr_over_random"] = out["aupr"] - response.mean()
    out = out.sort_values("pearson", ascending=False).reset_index(drop=True)
    out["rank_pearson"] = np.arange(1, len(out) + 1)
    out["rank_aupr"] = out["aupr"].rank(ascending=False).astype(int)
    return out


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("13_nichenet", resolve("logs", cfg) / "13_nichenet.log")
    min_pct = cfg["thresholds"]["min_pct_expressed"]
    fdr_t, lfc_t = cfg["thresholds"]["fdr"], cfg["thresholds"]["log2fc"]

    matrix, lr = load_prior(ROOT / "data" / "raw" / "nichenet", logger)
    icans = sc.read_h5ad(resolve("processed", cfg) / "icans_annotated.h5ad")
    onset = icans[icans.obs["condition"] == "ICANS"].copy()
    logger.info("ICANS onset cells: %d", onset.n_obs)

    receiver = onset[onset.obs["shared_label"].isin(T_LABELS) & onset.obs["cxcr6_pos"]].copy()
    logger.info("receiver = CXCR6+ T cells at onset: %d cells", receiver.n_obs)
    background = expressed_genes(receiver, T_LABELS + MYELOID_LABELS, min_pct) \
        if receiver.n_obs else set()
    background = {g for g in background if g in matrix.index}
    logger.info("background (expressed in >=%.0f%% of receiver cells, in prior): %d genes",
                100 * min_pct, len(background))

    sender_myeloid = expressed_genes(onset, MYELOID_LABELS, min_pct)
    sender_t = expressed_genes(onset, T_LABELS, min_pct)
    sender_all = sender_myeloid | sender_t
    candidate_ligands = sorted({l for l in matrix.columns if l in sender_all})
    logger.info("ligands expressed in senders: %d of %d in the prior",
                len(candidate_ligands), matrix.shape[1])

    # receptors expressed on the receiver -> which ligands can actually be received
    receiver_expressed = expressed_genes(receiver, T_LABELS, min_pct)
    lr_ok = lr[lr["receptor"].isin(receiver_expressed) & lr["ligand"].isin(candidate_ligands)]
    bona_fide = sorted(lr_ok["ligand"].unique())
    logger.info("ligands whose receptor is expressed on the receiver: %d", len(bona_fide))

    # ---------------- gene sets of interest ----------------
    sig = json.loads((tables / "signatures.json").read_text())
    gene_sets = {"signature_core_plus_activation": set(sig["core"]) | set(sig["activation"])}

    cx = pd.read_csv(tables / "icans_cxcr6pos_vs_neg_de.csv")
    cx_up = set(cx.loc[(cx["padj"].fillna(1) <= fdr_t) & (cx["log2FoldChange"] >= lfc_t), "gene"])
    gene_sets["cxcr6_pos_vs_neg_up"] = cx_up

    de = pd.read_csv(tables / "icans_pseudobulk_de.csv")
    t_up = set(de.loc[(de["shared_label"].isin(["CD4 TEM", "CD8 TEM"]))
                      & (de["padj"].fillna(1) <= fdr_t)
                      & (de["log2FoldChange"] >= lfc_t), "gene"])
    gene_sets["icans_tcell_up_vs_IIH"] = t_up

    for name, genes in gene_sets.items():
        logger.info("gene set %s: %d genes (%d in prior+background)",
                    name, len(genes), len(genes & background))

    # ---------------- run ----------------
    all_act, summary_sets = [], {}
    for name, genes in gene_sets.items():
        act = ligand_activities(matrix, genes & background, background, candidate_ligands)
        if act.empty:
            logger.warning("gene set %s: too few genes for ligand activity", name)
            summary_sets[name] = {"n_genes": len(genes), "ran": False,
                                  "reason": "fewer than 3 gene-set members inside the background"}
            continue
        act["gene_set"] = name
        act["receptor_expressed_on_receiver"] = act["ligand"].isin(bona_fide)
        act["expressed_in_myeloid_sender"] = act["ligand"].isin(sender_myeloid)
        act["expressed_in_tcell_sender"] = act["ligand"].isin(sender_t)
        all_act.append(act)
        top = act[act["receptor_expressed_on_receiver"]].head(10)
        summary_sets[name] = {
            "n_genes": len(genes), "n_genes_in_background": len(genes & background), "ran": True,
            "top10_ligands_with_expressed_receptor": top["ligand"].tolist(),
            "cxcl16_rank_pearson": (int(act.loc[act["ligand"] == "CXCL16", "rank_pearson"].iloc[0])
                                    if (act["ligand"] == "CXCL16").any() else None),
            "cxcl16_pearson": (float(act.loc[act["ligand"] == "CXCL16", "pearson"].iloc[0])
                               if (act["ligand"] == "CXCL16").any() else None),
            "n_ligands_scored": int(len(act)),
        }
        logger.info("%s top ligands: %s", name, top["ligand"].tolist())

    if not all_act:
        raise SystemExit("no ligand activities could be computed")
    activities = pd.concat(all_act, ignore_index=True)
    activities.to_csv(tables / "13_nichenet_ligand_activities.csv", index=False)

    primary = "icans_tcell_up_vs_IIH" if "icans_tcell_up_vs_IIH" in summary_sets \
        and summary_sets["icans_tcell_up_vs_IIH"].get("ran") else list(summary_sets)[0]
    prim = activities[activities["gene_set"] == primary].copy()
    prim_recv = prim[prim["receptor_expressed_on_receiver"]].head(TOP_LIGANDS)

    # ---------------- ligand-receptor and ligand-target tables ----------------
    lr_top = lr_ok[lr_ok["ligand"].isin(prim_recv["ligand"])][
        ["ligand", "receptor", "source", "database"]].drop_duplicates()
    lr_top = lr_top.merge(prim_recv[["ligand", "pearson", "aupr", "rank_pearson"]], on="ligand")
    lr_top.sort_values("rank_pearson").to_csv(
        tables / "13_nichenet_ligand_receptor.csv", index=False)

    target_set = sorted(gene_sets[primary] & background)
    lt_top = matrix.loc[target_set, [l for l in prim_recv["ligand"] if l in matrix.columns]]
    keep_targets = lt_top.sum(axis=1).sort_values(ascending=False).head(TOP_TARGETS).index
    lt_top = lt_top.loc[keep_targets]
    lt_top.to_csv(tables / "13_nichenet_ligand_target_matrix.csv")

    guide_rows = prim[prim["ligand"].isin(GUIDE_CANDIDATES)][
        ["ligand", "pearson", "aupr", "auroc", "rank_pearson", "rank_aupr",
         "receptor_expressed_on_receiver", "expressed_in_myeloid_sender"]]
    guide_rows.to_csv(tables / "13_nichenet_guide_candidates.csv", index=False)
    logger.info("guide-named candidate ligands:\n%s", guide_rows.to_string(index=False))

    write_json(tables / "13_nichenet_summary.json", {
        "prior": "NicheNet published prior model, Zenodo 3260758 (ligand_target_matrix.rds, lr_network.rds)",
        "implementation": ("nichenetr::predict_ligand_activities reimplemented in Python; "
                           "AUPR, AUROC and Pearson of ligand regulatory potential against the "
                           "gene set, over the receiver's expressed-gene background"),
        "receiver": "CXCR6+ T cells at ICANS onset",
        "n_receiver_cells": int(receiver.n_obs),
        "senders": {"myeloid": MYELOID_LABELS, "t_cells": T_LABELS},
        "n_background_genes": len(background),
        "n_candidate_ligands": len(candidate_ligands),
        "n_ligands_with_expressed_receptor": len(bona_fide),
        "primary_gene_set": primary,
        "gene_sets": summary_sets,
        "top_ligands_primary": prim_recv["ligand"].tolist(),
        "guide_candidates": guide_rows.to_dict(orient="records"),
        "caveat": ("NicheNet's prior is built mainly from well-studied ligands, so the ranking "
                   "carries a popularity bias toward famous cytokines. Treat it as hypotheses."),
    })

    # ---------------- figure ----------------
    fig, axes = plt.subplots(1, 2, figsize=(16, 8),
                             gridspec_kw={"width_ratios": [1, 1.5]})
    ax = axes[0]
    plot = prim_recv.sort_values("pearson")
    colors = ["#D55E00" if l in GUIDE_CANDIDATES else "#0072B2" for l in plot["ligand"]]
    ax.barh(plot["ligand"], plot["pearson"], color=colors)
    ax.set_xlabel("NicheNet ligand activity (Pearson)")
    ax.set_title(f"Top {len(plot)} ligands, receptor expressed on CXCR6+ T cells\n"
                 f"gene set: {primary} ({summary_sets[primary]['n_genes_in_background']} genes)",
                 fontsize=10)
    ax.tick_params(axis="y", labelsize=8)
    ax.axvline(0, color="grey", lw=0.6)

    ax = axes[1]
    show = lt_top[[c for c in prim_recv["ligand"][:12] if c in lt_top.columns]]
    im = ax.imshow(show.to_numpy().T, aspect="auto", cmap="magma")
    ax.set_yticks(range(show.shape[1])); ax.set_yticklabels(show.columns, fontsize=8)
    ax.set_xticks(range(show.shape[0])); ax.set_xticklabels(show.index, rotation=90, fontsize=7)
    ax.set_title("Ligand -> target regulatory potential (NicheNet prior)", fontsize=10)
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="regulatory potential")

    cx_rank = summary_sets[primary].get("cxcl16_rank_pearson")
    fig.suptitle(
        "NicheNet ligand activity, ICANS CSF (receiver = CXCR6+ T cells, "
        f"n={receiver.n_obs} cells; {len(candidate_ligands)} ligands scored"
        + (f"; CXCL16 ranks {cx_rank}" if cx_rank else "") + ")", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_nichenet.{ext}", dpi=cfg["figures"]["dpi"],
                    bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 13_nichenet_* tables and figure_nichenet")


if __name__ == "__main__":
    main()
