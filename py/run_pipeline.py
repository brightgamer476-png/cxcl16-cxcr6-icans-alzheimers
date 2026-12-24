"""Run the full CXCL16-CXCR6 pipeline from the project root."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEPS = [
    # core pipeline
    "00_download.py",
    "01_load_qc.py",
    "02_annotate.py",
    "03_pseudobulk_de.py",
    "04_signature.py",
    "05_communication.py",
    "06_score_transfer.py",
    "07_crossdisease.py",
    "09_tier_a.py",
    # close-out pass: the steps the guide asks for that the first pass left open
    "10_tcr.py",              # Step 1.6  TCR repertoire
    "11_spatial.py",          # Step 2.5.4 Visium HD
    "13_nichenet.py",         # Step 2.4  NicheNet ligand activity
    "14_network_ablation.py",  # Steps 2.3 and 2.5.1
    "12_stability.py",        # Section 11.5 leave-one-out and bootstrap
    "15_protein_cxcl16.py",   # Step 3.5  protein link
    "16_car.py",              # Decision 3 CAR-independence
    "17_abundance_propeller.py",  # Step 1.1 differential abundance
    "18_ncm_rescue.py",       # non-classical monocyte rescue
    "19_harmony.py",          # merged embedding, visualisation only
    # figures and report
    "08_figures.py",
    "20_figures_extra.py",
    "make_report_pdf.py",
    "21_verify.py",          # report numbers must match the tables
]


def main() -> None:
    python = sys.executable
    for step in STEPS:
        script = ROOT / "py" / step
        print(f"\n===== {step} =====", flush=True)
        result = subprocess.run([python, str(script)], cwd=str(ROOT))
        if result.returncode != 0:
            raise SystemExit(f"Step failed: {step}")
    print("\nPipeline finished. Open results/SHOW.md and results/figures/.")


if __name__ == "__main__":
    main()
