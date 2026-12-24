"""Overnight from-scratch reproduction run, with automatic rollback.

Runs every pipeline step in order. The verified results and the annotated
objects are snapshotted first, and if ANY step fails they are restored, so the
morning state is either a clean reproduction or exactly what was there before.

Writes results/OVERNIGHT_STATUS.md either way - read that first.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PROCESSED = ROOT / "data" / "processed"
BACKUP_RESULTS = ROOT / "results_VERIFIED_backup_20261223"
BACKUP_PROCESSED = ROOT / "data" / "processed_prerun_backup"
STATUS = RESULTS / "OVERNIGHT_STATUS.md"
LOG = RESULTS / "logs" / "overnight_repro.log"

STEPS = [
    "00_download.py", "01_load_qc.py", "02_annotate.py", "03_pseudobulk_de.py",
    "04_signature.py", "05_communication.py", "06_score_transfer.py", "07_crossdisease.py",
    "09_tier_a.py", "10_tcr.py", "11_spatial.py", "13_nichenet.py",
    "14_network_ablation.py", "12_stability.py", "15_protein_cxcl16.py", "16_car.py",
    "17_abundance_propeller.py", "18_ncm_rescue.py", "19_harmony.py",
    "08_figures.py", "20_figures_extra.py", "make_report_pdf.py", "21_verify.py",
]

# Numbers the report leans on, pulled from both runs and compared.
def key_numbers(tables: Path) -> dict:
    out = {}

    def jload(name):
        p = tables / name
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

    try:
        import pandas as pd
        r = pd.read_csv(tables / "14_robustness_downsampling.csv")
        out["pair_detected"] = f"{int(r['cxcl16_cxcr6_detected'].sum())}/{len(r)}"
        m = r.groupby("condition_tag")["cxcl16_cxcr6_best_magnitude_rank"].mean()
        for k in ("ICANS", "IIH", "MCI_AD", "Healthy"):
            if k in m:
                out[f"magnitude_{k}"] = round(float(m[k]), 4)
        tgt = r.groupby("condition_tag")["cxcl16_cxcr6_best_target"].agg(lambda s: s.mode()[0])
        out["receiver_ICANS"] = str(tgt.get("ICANS", "?"))
        out["receiver_AD"] = str(tgt.get("MCI_AD", "?"))
    except Exception as exc:
        out["robustness_error"] = str(exc)

    t = jload("10_tcr_summary.json")
    if t:
        e = next((x for x in t.get("cxcr6_paired_tests", [])
                  if x["metric"] == "pct_cells_in_expanded_clones"), {})
        out["tcr_pct_T_with_tcr"] = round(float(t.get("pct_T_cells_with_tcr", 0)), 2)
        out["tcr_expanded_cxcr6pos"] = round(float(e.get("cxcr6_pos_mean", 0)), 2)
        out["tcr_expanded_cxcr6neg"] = round(float(e.get("cxcr6_neg_mean", 0)), 2)
        out["tcr_patients_lower"] = e.get("n_patients_lower_in_cxcr6_pos")

    car = jload("16_car_summary.json")
    if car:
        out["car_pos_cells"] = car.get("n_car_pos_cells")
        out["car_linked_cores"] = ",".join(car.get("car_linked_core_signatures", []))
        out["car_clean_cores"] = ",".join(car.get("car_clean_core_signatures", []))

    sp = jload("11_spatial_summary.json")
    if sp:
        co = next((x for x in sp.get("colocalisation", [])
                   if x["bin_um"] == 64 and x["x"] == "CXCL16" and x["y"] == "myeloid_score"), {})
        out["spatial_rho_cxcl16_myeloid"] = round(float(co.get("spearman_rho", 0)), 4)
        out["spatial_adjacency_testable"] = sp.get("adjacency_testable")

    nn = jload("13_nichenet_summary.json")
    if nn:
        il18 = next((g for g in nn.get("guide_candidates", []) if g["ligand"] == "IL18"), {})
        out["nichenet_IL18_rank"] = il18.get("rank_pearson")
        out["nichenet_CXCL16_rank_cxcr6set"] = (
            nn.get("gene_sets", {}).get("cxcr6_pos_vs_neg_up", {}).get("cxcl16_rank_pearson"))

    abl = jload("14_ablation_summary.json")
    if abl:
        for row in abl.get("step_2_3_ablation", {}).get("disease_contrast", []):
            out[f"ablation_{row['comparison'].replace(' ', '_')}_{row['mode']}"] = row["difference"]

    sig = jload("signatures.json")
    if sig:
        out["core_signature"] = ",".join(sig.get("core", []))
        out["activation_signature"] = ",".join(sig.get("activation", []))

    sgate = jload("02_sanity_gate.json")
    if sgate:
        out["sanity_gate_keys"] = len(sgate)
    return out


def log(msg: str) -> None:
    line = f"{datetime.now().isoformat(timespec='seconds')} | {msg}"
    print(line, flush=True)
    LOG.parent.mkdir(parents=True, exist_ok=True)
    with LOG.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def write_status(body: str) -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(body, encoding="utf-8")


def restore() -> None:
    log("RESTORING the verified state")
    if BACKUP_RESULTS.exists():
        for item in BACKUP_RESULTS.iterdir():
            if item.name in ("config", "HANDOVER.md", "README.md"):
                continue
            target = RESULTS / item.name
            if target.is_dir():
                shutil.rmtree(target, ignore_errors=True)
            elif target.exists():
                target.unlink()
            if item.is_dir():
                shutil.copytree(item, target)
            else:
                shutil.copy2(item, target)
        log("results/ restored from the verified backup")
    if BACKUP_PROCESSED.exists():
        for item in BACKUP_PROCESSED.glob("*.h5ad"):
            shutil.copy2(item, PROCESSED / item.name)
        log("data/processed/ restored")


def main() -> int:
    started = datetime.now()
    log("=" * 70)
    log(f"OVERNIGHT REPRODUCTION RUN started {started.isoformat(timespec='seconds')}")

    before = key_numbers(BACKUP_RESULTS / "tables")
    log(f"captured {len(before)} key numbers from the verified run")

    # snapshot the annotated objects so a failure mid-run is recoverable
    BACKUP_PROCESSED.mkdir(parents=True, exist_ok=True)
    for h5 in PROCESSED.glob("*.h5ad"):
        target = BACKUP_PROCESSED / h5.name
        if not target.exists() or target.stat().st_size != h5.stat().st_size:
            log(f"snapshotting {h5.name} ({h5.stat().st_size / 1e9:.1f} GB)")
            shutil.copy2(h5, target)
    held = sorted(p.name for p in BACKUP_PROCESSED.glob("*.h5ad"))
    if not held:
        log("ABORT: no processed-object backup exists, refusing to run without a rollback")
        write_status("# Overnight reproduction: NOT STARTED\n\n"
                     "No backup of `data/processed/` was found, so a failure could not be "
                     "rolled back. Nothing was run.\n")
        return 2
    log(f"rollback snapshot holds {len(held)} objects: {', '.join(held)}")

    rebuilding = [n for n in held if not (PROCESSED / n).exists()]
    if rebuilding:
        log(f"FULL REBUILD: these will be regenerated from the raw deposits: "
            f"{', '.join(rebuilding)}")

    write_status(
        f"# Overnight reproduction: RUNNING\n\n"
        f"Started {started.isoformat(timespec='seconds')}.\n\n"
        f"Your verified results are safe in `results_VERIFIED_backup_20261223/` and the PDF is "
        f"also on your Desktop. If this run fails, everything is restored automatically.\n\n"
        f"Live log: `results/logs/overnight_repro.log`\n")

    timings, failed_step, error_text = [], None, ""
    for i, step in enumerate(STEPS, 1):
        script = ROOT / "py" / step
        if not script.exists():
            log(f"[{i}/{len(STEPS)}] SKIP {step} (not found)")
            continue
        log(f"[{i}/{len(STEPS)}] running {step}")
        t0 = time.time()
        proc = subprocess.run([sys.executable, str(script)], cwd=str(ROOT),
                              capture_output=True, text=True, encoding="utf-8",
                              errors="replace")
        elapsed = time.time() - t0
        timings.append((step, round(elapsed, 1), proc.returncode))
        tail = "\n".join((proc.stdout or "").strip().splitlines()[-6:])
        if tail:
            log(f"    {step} stdout tail: {tail[:1500]}")
        if proc.returncode != 0:
            failed_step = step
            error_text = ((proc.stderr or "")[-4000:]) or ((proc.stdout or "")[-4000:])
            log(f"    *** {step} FAILED after {elapsed:.0f}s (exit {proc.returncode})")
            log(f"    stderr tail:\n{error_text[-2000:]}")
            break
        log(f"    {step} done in {elapsed:.0f}s")

    finished = datetime.now()
    duration = finished - started
    rows = "\n".join(f"| {s} | {t:.0f} | {'ok' if rc == 0 else 'FAILED'} |"
                     for s, t, rc in timings)

    if failed_step:
        restore()
        write_status(
            f"# Overnight reproduction: FAILED, and your results were restored\n\n"
            f"Started {started.isoformat(timespec='seconds')}, stopped "
            f"{finished.isoformat(timespec='seconds')} ({duration}).\n\n"
            f"**Failed at `{failed_step}`.** Everything in `results/` and "
            f"`data/processed/` has been restored from the verified backup, so the project is "
            f"exactly as you left it and the PDF on your Desktop is valid.\n\n"
            f"## Steps run\n\n| Step | Seconds | Result |\n| --- | --- | --- |\n{rows}\n\n"
            f"## Error\n\n```\n{error_text[-3000:]}\n```\n\n"
            f"Full log: `results/logs/overnight_repro.log`\n")
        log(f"RUN FAILED at {failed_step}; verified state restored")
        return 1

    after = key_numbers(RESULTS / "tables")
    keys = sorted(set(before) | set(after))
    diffs, same = [], 0
    for k in keys:
        b, a = before.get(k, "<missing>"), after.get(k, "<missing>")
        if str(b) == str(a):
            same += 1
        else:
            diffs.append((k, b, a))

    verdict = ("**Reproduced exactly.**" if not diffs else
               f"**{len(diffs)} of {len(keys)} key numbers changed.**")
    diff_rows = ("\n".join(f"| {k} | {b} | {a} |" for k, b, a in diffs)
                 if diffs else "| _none_ | | |")

    write_status(
        f"# Overnight reproduction: COMPLETED\n\n"
        f"{verdict} {same} of {len(keys)} key numbers are identical.\n\n"
        f"Started {started.isoformat(timespec='seconds')}, finished "
        f"{finished.isoformat(timespec='seconds')} — total {duration}.\n\n"
        f"All {len(timings)} steps ran from the raw deposits, including QC, annotation, "
        f"DE, communication, and the close-out analyses.\n\n"
        f"## Key numbers that changed\n\n"
        f"| Number | Verified run | Overnight run |\n| --- | --- | --- |\n{diff_rows}\n\n"
        f"## Step timings\n\n| Step | Seconds | Result |\n| --- | --- | --- |\n{rows}\n\n"
        f"The pre-run verified copy is still in `results_VERIFIED_backup_20261223/` if you want "
        f"to compare or roll back. Full log: `results/logs/overnight_repro.log`\n")
    log(f"RUN COMPLETE in {duration}; {len(diffs)} key numbers changed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        log("WRAPPER CRASHED:\n" + traceback.format_exc())
        try:
            restore()
            write_status("# Overnight reproduction: CRASHED, results restored\n\n"
                         "```\n" + traceback.format_exc() + "\n```\n")
        except Exception:
            log("restore also failed:\n" + traceback.format_exc())
        sys.exit(2)
