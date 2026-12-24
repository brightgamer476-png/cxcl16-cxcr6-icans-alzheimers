"""Score ICANS signatures in AD T cells with AUCell and run the expression-matched null."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve


def dense_matrix(adata) -> np.ndarray:
    x = adata.X
    return np.asarray(x.todense()) if sparse.issparse(x) else np.asarray(x)


def mean_score(adata, genes: list[str]) -> np.ndarray:
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros(adata.n_obs)
    arr = dense_matrix(adata[:, present])
    return arr.mean(axis=1)


def decoupler_aucell(adata, genes: list[str], name: str) -> np.ndarray:
    present = [g for g in genes if g in adata.var_names]
    if not present:
        return np.zeros(adata.n_obs)
    work = adata.copy()
    net = pd.DataFrame({"source": name, "target": present, "weight": 1.0})
    dc.mt.aucell(work, net, tmin=1, verbose=False)
    scores = work.obsm["score_aucell"]
    if name in scores.columns:
        return scores[name].to_numpy()
    return scores.iloc[:, 0].to_numpy()


def rank_matrix(adata) -> tuple[np.ndarray, dict[str, int]]:
    arr = dense_matrix(adata)
    order = np.argsort(-arr, axis=1)
    ranks = np.empty_like(order)
    rows = np.arange(arr.shape[0])[:, None]
    ranks[rows, order] = np.arange(1, arr.shape[1] + 1)
    index = {gene: i for i, gene in enumerate(adata.var_names)}
    return ranks, index


def aucell_from_ranks(ranks: np.ndarray, gene_index: dict[str, int], genes: list[str], top_frac: float = 0.05) -> np.ndarray:
    present = [gene_index[g] for g in genes if g in gene_index]
    if not present:
        return np.zeros(ranks.shape[0])
    n_top = max(1, int(np.ceil(top_frac * ranks.shape[1])))
    gene_ranks = ranks[:, present]
    auc = np.zeros(ranks.shape[0])
    for rank_cut in range(1, n_top + 1):
        auc += (gene_ranks <= rank_cut).sum(axis=1) / len(present)
    return auc / n_top


def patient_scores(adata, score: np.ndarray, labels: list[str]) -> pd.DataFrame:
    tmp = adata.obs[["patient_id", "condition", "shared_label"]].copy()
    tmp["score"] = score
    tmp = tmp[tmp["shared_label"].isin(labels)]
    return tmp.groupby(["patient_id", "condition", "shared_label"], observed=True)["score"].mean().reset_index()


def compare_conditions(df: pd.DataFrame, case: str, control: str) -> dict:
    a = df.loc[df["condition"] == case, "score"]
    b = df.loc[df["condition"] == control, "score"]
    if len(a) < 2 or len(b) < 2:
        return {"n_case": int(len(a)), "n_control": int(len(b)), "pvalue": np.nan, "delta": np.nan}
    stat = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "n_case": int(len(a)),
        "n_control": int(len(b)),
        "mean_case": float(a.mean()),
        "mean_control": float(b.mean()),
        "delta": float(a.mean() - b.mean()),
        "pvalue": float(stat.pvalue),
        "test": "patient-level Mann-Whitney",
    }


def matched_null(adata, genes: list[str], n_sets: int, seed: int) -> list[list[str]]:
    rng = np.random.default_rng(seed)
    means = np.asarray(adata.X.mean(axis=0)).ravel() if sparse.issparse(adata.X) else np.asarray(adata.X).mean(axis=0)
    gene_means = pd.Series(means, index=adata.var_names)
    present = [g for g in genes if g in gene_means.index]
    bins = pd.qcut(gene_means.rank(method="first"), q=10, labels=False, duplicates="drop")
    nulls = []
    for _ in range(n_sets):
        chosen = []
        for g in present:
            pool = gene_means.index[bins == bins.loc[g]].tolist()
            pool = [p for p in pool if p not in present]
            if not pool:
                pool = gene_means.index.tolist()
            chosen.append(rng.choice(pool))
        nulls.append(chosen)
    return nulls


def score_signature(ad, genes, name, t_labels, cfg, tables, logger) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    logger.info("AUCell scoring %s n_genes=%s", name, len(genes))
    aucell = decoupler_aucell(ad, genes, name)
    mean = mean_score(ad, genes)
    pt_aucell = patient_scores(ad, aucell, t_labels)
    pt_aucell["signature"] = name
    pt_aucell["method"] = "aucell"
    pt_mean = patient_scores(ad, mean, t_labels)
    pt_mean["signature"] = name
    pt_mean["method"] = "mean"

    per_label = {}
    mean_label = {}
    for label in t_labels:
        per_label[label] = compare_conditions(pt_aucell[pt_aucell["shared_label"] == label], "MCI/AD", "Healthy")
        mean_label[label] = compare_conditions(pt_mean[pt_mean["shared_label"] == label], "MCI/AD", "Healthy")

    cd8 = ad[ad.obs["shared_label"] == "CD8 TEM"].copy()
    ranks, gene_index = rank_matrix(cd8)
    observed_fast = aucell_from_ranks(ranks, gene_index, genes)
    pt_fast = patient_scores(cd8, observed_fast, ["CD8 TEM"])
    observed = compare_conditions(pt_fast, "MCI/AD", "Healthy")["delta"]
    null_deltas = []
    if cd8.n_obs > 20 and genes:
        for gene_set in matched_null(cd8, genes, cfg["thresholds"]["n_null_gene_sets"], cfg["project"]["seed"]):
            null_score = aucell_from_ranks(ranks, gene_index, gene_set)
            pt_null = patient_scores(cd8, null_score, ["CD8 TEM"])
            null_deltas.append(compare_conditions(pt_null, "MCI/AD", "Healthy")["delta"])
    null_deltas = np.array([d for d in null_deltas if pd.notna(d)])
    p_null = float((np.abs(null_deltas) >= abs(observed)).mean()) if len(null_deltas) and pd.notna(observed) else np.nan
    per_label["null_cd8_tem"] = {
        "observed_delta": observed,
        "null_mean": float(np.nanmean(null_deltas)) if len(null_deltas) else np.nan,
        "p_empirical": p_null,
        "n_null": int(len(null_deltas)),
        "method": "rank-based AUCell, ranks computed once",
        "decoupler_observed_delta": per_label.get("CD8 TEM", {}).get("delta", np.nan),
    }
    pd.Series(null_deltas, name="delta").to_csv(tables / f"null_{name}_aucell_cd8tem.csv", index=False)
    mean_label["null_cd8_tem"] = {"note": "Mean-score null was not rerun; AUCell is the primary score."}
    return per_label, mean_label, pd.concat([pt_aucell, pt_mean], ignore_index=True)


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    logger = setup_logger("transfer", resolve("logs", cfg) / "06_score_transfer.log")
    tables = resolve("tables", cfg)
    processed = resolve("processed", cfg)

    signatures = json.loads((tables / "signatures.json").read_text(encoding="utf-8"))
    module_path = tables / "signatures_module.json"
    module_sig = json.loads(module_path.read_text(encoding="utf-8")) if module_path.exists() else None
    ad = sc.read_h5ad(processed / "ad_annotated.h5ad")
    t_labels = ["CD8 T", "CD8 TEM", "CD4 T", "CD4 TEM"]

    results = {"primary_method": "decoupler AUCell"}
    score_tables = []
    for name in ["core", "activation"]:
        aucell_res, mean_res, pts = score_signature(ad, signatures.get(name, []), name, t_labels, cfg, tables, logger)
        results[name] = aucell_res
        results[f"{name}_mean_sensitivity"] = mean_res
        score_tables.append(pts)

    if module_sig is not None:
        results["module_signature"] = {}
        for name in ["core", "activation"]:
            aucell_res, mean_res, pts = score_signature(
                ad, module_sig.get(name, []), f"module_{name}", t_labels, cfg, tables, logger
            )
            results["module_signature"][name] = aucell_res
            results["module_signature"][f"{name}_mean_sensitivity"] = mean_res
            score_tables.append(pts)

    scores = pd.concat(score_tables, ignore_index=True)
    scores.to_csv(tables / "ad_signature_scores_patient.csv", index=False)
    write_json(tables / "06_transfer_results.json", results)

    core_delta = results["core"].get("CD8 TEM", {}).get("delta", np.nan)
    act_delta = results["activation"].get("CD8 TEM", {}).get("delta", np.nan)
    verdict = {
        "scoring_method": "decoupler AUCell",
        "core_direction_matches_expected": bool(pd.notna(core_delta) and core_delta > 0),
        "activation_direction_matches_expected": bool(pd.notna(act_delta) and act_delta <= 0),
        "core_patient_pvalue": results["core"].get("CD8 TEM", {}).get("pvalue", np.nan),
        "activation_patient_pvalue": results["activation"].get("CD8 TEM", {}).get("pvalue", np.nan),
        "core_null_p": results["core"]["null_cd8_tem"]["p_empirical"],
        "activation_null_p": results["activation"]["null_cd8_tem"]["p_empirical"],
        "expected_core": cfg["expected_result"]["core_signature_transfers_to_ad_cd8_tem"],
        "expected_activation": cfg["expected_result"]["activation_signature_transfers"],
        "core_delta_cd8_tem": core_delta,
        "activation_delta_cd8_tem": act_delta,
        "mean_score_core_delta_cd8_tem": results["core_mean_sensitivity"].get("CD8 TEM", {}).get("delta", np.nan),
        "mean_score_core_pvalue": results["core_mean_sensitivity"].get("CD8 TEM", {}).get("pvalue", np.nan),
        "module_core_delta_cd8_tem": results.get("module_signature", {}).get("core", {}).get("CD8 TEM", {}).get("delta", np.nan),
        "module_core_pvalue": results.get("module_signature", {}).get("core", {}).get("CD8 TEM", {}).get("pvalue", np.nan),
        "note": "Primary scores are decoupler AUCell. The 100-set null uses the same rank-based AUCell definition after ranking CD8 TEM cells once. Mean scores are a sensitivity check. Count-threshold and module-score signatures disagreed and are both reported.",
    }
    write_json(tables / "06_expected_vs_observed.json", verdict)
    logger.info("transfer verdict: %s", verdict)


if __name__ == "__main__":
    main()
