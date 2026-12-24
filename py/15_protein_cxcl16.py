"""Step 3.5: protein-level link for CSF CXCL16.

The two papers measured CSF CXCL16 protein on assays that cannot be merged
(ELISA in ICANS; Olink PEA and SomaScan in AD). The claim that *can* be made is
weaker and is the one the guide asks for: both report CSF CXCL16 rising with
disease severity or with neurodegeneration markers.

The AD side is recomputed here from Piehl supplementary table S6, which holds
partial correlations of CXCL16 with NFL, GFAP, UCHL1, Ab40, Ab42 and pTau181,
adjusted for age and gender, on two platforms. The ICANS side is quoted from
Lu et al.'s text because the deposit carries no per-patient ELISA values.

Inputs : data/raw/papers/piehl_table_s6.xlsx
Outputs: results/tables/15_protein_cxcl16_*.csv / .json
         results/figures/figure_protein_cxcl16.png / .pdf
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.io_utils import setup_logger, write_json
from functions.paths import ensure_dirs, load_config, resolve

GROUPS = {"HC", "MCI-AD", "AD", "MCI", "CI"}
MARKERS = {"NFL", "NEFL", "GFAP", "UCHL1", "Ab40", "Ab42", "pTau181"}

# Reported in Lu et al. 2025 (Genome Medicine); the GEO deposit holds no ELISA values.
ICANS_PUBLISHED = {
    "assay": "ELISA on CSF",
    "finding": "CSF CXCL16 increased with ICANS grade (grade 1 to grade 4)",
    "contrast_marker": "IL-6 did not track ICANS severity in the same way",
    "source": "Lu et al. 2025, Genome Medicine, PMC12210444",
    "note": "quoted from the paper, not recomputed here",
}


def clean(text: str) -> str:
    return str(text).replace("\xa0", " ").replace("\u00a0", " ").strip()


def parse_sheet(path: Path, sheet: str, logger) -> pd.DataFrame:
    """Walk the repeating 'group / marker / R-block / p-block' layout of S6."""
    df = pd.read_excel(path, sheet_name=sheet, header=None)
    lines = [clean(v) for v in df[0].tolist()]

    rows, group, marker, block, header, buffer = [], None, None, None, None, []
    unlabelled = 0

    def flush():
        nonlocal buffer, block, header
        if block and header and buffer:
            names = header
            try:
                cx_i = [n.upper() for n in names].index("CXCL16")
            except ValueError:
                buffer = []
                return
            target = marker or (names[-1] if names else None)
            tgt_i = None
            for i, n in enumerate(names):
                if target and n.upper().startswith(str(target).upper()[:4]):
                    tgt_i = i
            if tgt_i is None or tgt_i == cx_i:
                buffer = []
                return
            for label, values in buffer:
                if label.upper().startswith("CXCL16") and tgt_i < len(values):
                    rows.append({"platform": sheet, "group": group, "marker": target,
                                 "statistic": block, "value": values[tgt_i]})
        buffer = []

    for raw in lines:
        if raw in ("nan", ""):
            continue
        parts = raw.split()
        if len(parts) == 1:
            token = parts[0]
            if token in GROUPS:
                flush(); group, marker, block, header = token, None, None, None
                continue
            if token in MARKERS:
                flush(); marker, block, header = token, None, None
                continue
            if token in ("R", "p"):
                flush(); block, header = token, None
                continue
            continue
        if block and header is None and not re.match(r"^-?[0-9.]", parts[0]):
            header = parts
            if marker is None:
                marker = parts[-1]
            continue
        if block and header is not None:
            label = parts[0]
            try:
                values = [float(v) for v in parts[1:]]
            except ValueError:
                continue
            buffer.append((label, values))
    flush()

    out = pd.DataFrame(rows)
    if out.empty:
        logger.warning("%s: nothing parsed", sheet)
        return out
    out = out.pivot_table(index=["platform", "group", "marker"], columns="statistic",
                          values="value", aggfunc="first").reset_index()
    out = out.rename(columns={"R": "partial_r", "p": "p_value"})
    if "group" in out.columns:
        out["group"] = out["group"].fillna(f"unlabelled_block_{unlabelled}")
    logger.info("%s: parsed %d CXCL16 correlations", sheet, len(out))
    return out


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    tables, figures = resolve("tables", cfg), resolve("figures", cfg)
    logger = setup_logger("15_protein", resolve("logs", cfg) / "15_protein_cxcl16.log")

    s6 = ROOT / "data" / "raw" / "papers" / "piehl_table_s6.xlsx"
    frames = [parse_sheet(s6, sheet, logger) for sheet in ("Olink", "Somalogic")]
    ad = pd.concat([f for f in frames if not f.empty], ignore_index=True)
    ad = ad.dropna(subset=["partial_r"])
    ad["direction"] = np.where(ad["partial_r"] > 0, "positive", "negative")
    ad["significant_p05"] = ad["p_value"] < 0.05
    ad["adjusted_for"] = "age and gender (partial correlation, Piehl et al. S6)"
    ad = ad.sort_values(["platform", "group", "marker"])
    ad.to_csv(tables / "15_protein_cxcl16_ad_correlations.csv", index=False)
    logger.info("AD CXCL16 protein correlations:\n%s", ad.to_string(index=False))

    neuro = ad[ad["marker"].isin(["NFL", "NEFL", "GFAP", "UCHL1"])]
    pos_sig = neuro[(neuro["partial_r"] > 0) & neuro["significant_p05"]]
    verdict = (
        f"CSF CXCL16 protein is positively correlated with neurodegeneration markers in "
        f"{len(pos_sig)} of {len(neuro)} CXCL16-vs-marker tests across both platforms and all "
        f"groups (age- and gender-adjusted partial correlations, Piehl et al. S6); "
        f"{int((neuro['partial_r'] > 0).sum())} of {len(neuro)} are positive in direction. "
        f"On the ICANS side Lu et al. report CSF CXCL16 rising with ICANS grade by ELISA. "
        f"The two cannot be pooled: different assays, units and cohorts. What replicates is the "
        f"direction, not an effect size.")
    logger.info("PROTEIN VERDICT: %s", verdict)

    write_json(tables / "15_protein_cxcl16_summary.json", {
        "ad_source": "Piehl et al. 2022 supplementary table S6 (Olink PEA and SomaScan)",
        "ad_measure": "partial correlation of CSF CXCL16 with each marker, adjusting for age and gender",
        "n_correlations_parsed": int(len(ad)),
        "groups": sorted(ad["group"].dropna().astype(str).unique().tolist()),
        "markers": sorted(ad["marker"].dropna().astype(str).unique().tolist()),
        "neurodegeneration_marker_tests": int(len(neuro)),
        "positive_and_significant": int(len(pos_sig)),
        "positive_direction": int((neuro["partial_r"] > 0).sum()),
        "icans_published": ICANS_PUBLISHED,
        "verdict": verdict,
        "primary_block": ("Olink; the SomaScan sheet stores several matrices with the numbers "
                          "run together without separators, so its p-values could not be parsed "
                          "and only its correlation coefficients are reported"),
        "n_missing_p_values": int(ad["p_value"].isna().sum()),
        "limitation": ("ELISA, Olink PEA and SomaScan are different assays on different cohorts; "
                       "only the direction of association is comparable, never the magnitude."),
        "correlations": ad.to_dict(orient="records"),
    })

    # ---------------- figure ----------------
    if ad.empty:
        logger.warning("no AD correlations parsed; skipping figure")
        return
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    ax = axes[0]
    plot = ad.copy()
    plot["label"] = plot["platform"] + " / " + plot["group"].astype(str) + " / " + plot["marker"]
    plot = plot.sort_values("partial_r")
    colors = ["#D55E00" if s else "#B0B0B0" for s in plot["significant_p05"]]
    ax.barh(plot["label"], plot["partial_r"], color=colors)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("partial correlation with CSF CXCL16 (age- and gender-adjusted)")
    ax.set_title("AD / MCI CSF protein (Piehl et al. S6)\norange = p < 0.05", fontsize=10)
    ax.tick_params(axis="y", labelsize=7)

    ax = axes[1]
    neuro_plot = neuro.copy()
    neuro_plot["label"] = neuro_plot["platform"] + " / " + neuro_plot["group"].astype(str)
    pivot = neuro_plot.pivot_table(index="label", columns="marker", values="partial_r")
    im = ax.imshow(pivot.to_numpy(), cmap="RdBu_r", vmin=-0.6, vmax=0.6, aspect="auto")
    ax.set_xticks(range(pivot.shape[1])); ax.set_xticklabels(pivot.columns, rotation=45, ha="right")
    ax.set_yticks(range(pivot.shape[0])); ax.set_yticklabels(pivot.index, fontsize=8)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            v = pivot.to_numpy()[i, j]
            if v == v:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8,
                        color="white" if abs(v) > 0.35 else "black")
    ax.set_title("CXCL16 vs neurodegeneration markers", fontsize=10)
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="partial r")

    fig.suptitle("Step 3.5 protein-level link: CSF CXCL16 tracks neurodegeneration markers in AD "
                 "(Piehl S6); Lu et al. report CXCL16 rising with ICANS grade by ELISA. "
                 "Assays are not poolable.", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    for ext in cfg["figures"]["formats"]:
        fig.savefig(figures / f"figure_protein_cxcl16.{ext}", dpi=cfg["figures"]["dpi"],
                    bbox_inches="tight")
    plt.close(fig)
    logger.info("wrote 15_protein_cxcl16_* and figure_protein_cxcl16")


if __name__ == "__main__":
    main()
