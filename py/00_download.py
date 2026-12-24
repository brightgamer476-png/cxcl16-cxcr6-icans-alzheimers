"""Download processed public deposits used by the pipeline."""
from __future__ import annotations

import sys
import tarfile
from pathlib import Path
from urllib.request import urlretrieve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "py"))

from functions.paths import ensure_dirs, load_config, project_root, resolve

ICANS_FILES = {
    "GSE269379_metadata.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269379/suppl/GSE269379_metadata.csv.gz",
    "GSE269379_IIH_pool1_sample_ID.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269379/suppl/GSE269379_IIH_pool1_sample_ID.csv.gz",
    "GSE269379_IIH_pool2_sample_ID.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269379/suppl/GSE269379_IIH_pool2_sample_ID.csv.gz",
    "GSE269379_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269379/suppl/GSE269379_RAW.tar",
}
AD_FILES = {
    "GSE200164_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200164/suppl/GSE200164_counts.csv.gz",
    "GSE200164_family.soft.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200164/soft/GSE200164_family.soft.gz",
}
PAPER_FILES = {
    "lu2025_tableS.xlsx": "https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-025-01498-6/MediaObjects/13073_2025_1498_MOESM2_ESM.xlsx",
}
# NicheNet's published prior model, used by 13_nichenet.py (no R needed to read it).
NICHENET_FILES = {
    "ligand_target_matrix.rds": "https://zenodo.org/records/3260758/files/ligand_target_matrix.rds?download=1",
    "lr_network.rds": "https://zenodo.org/records/3260758/files/lr_network.rds?download=1",
}


def download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"already present: {dest.name} ({dest.stat().st_size} bytes)")
        return
    print(f"downloading {dest.name}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    urlretrieve(url, tmp)
    tmp.replace(dest)
    print(f"saved {dest.name} ({dest.stat().st_size} bytes)")


def extract_icans_h5(tar_path: Path, out_dir: Path) -> None:
    keep_suffixes = (".h5",)
    with tarfile.open(tar_path, "r") as tar:
        for member in tar.getmembers():
            name = Path(member.name).name
            if name.endswith(keep_suffixes) and "Visium" not in name:
                target = out_dir / name
                if target.exists() and target.stat().st_size > 0:
                    continue
                print(f"extracting {name}")
                extracted = tar.extractfile(member)
                if extracted is None:
                    continue
                target.write_bytes(extracted.read())


def extract_from_tar(tar_path: Path, out_dir: Path, predicate, label: str) -> int:
    """Pull a subset of the GEO RAW tar into its own folder."""
    out_dir.mkdir(parents=True, exist_ok=True)
    written = 0
    with tarfile.open(tar_path, "r") as tar:
        for member in tar.getmembers():
            name = Path(member.name).name
            if not predicate(name):
                continue
            target = out_dir / name
            if target.exists() and target.stat().st_size > 0:
                continue
            extracted = tar.extractfile(member)
            if extracted is None:
                continue
            print(f"extracting {label}: {name}")
            target.write_bytes(extracted.read())
            written += 1
    return written


def main() -> None:
    cfg = load_config()
    ensure_dirs(cfg)
    icans_dir = resolve("raw_icans", cfg)
    ad_dir = resolve("raw_ad", cfg)
    paper_dir = resolve("raw_papers", cfg)

    for name, url in ICANS_FILES.items():
        download(url, icans_dir / name)
    tar_path = icans_dir / "GSE269379_RAW.tar"
    extract_icans_h5(tar_path, icans_dir)

    # scTCR-seq libraries for 10_tcr.py (Step 1.6).
    n_tcr = extract_from_tar(tar_path, icans_dir / "tcr",
                             lambda n: n.endswith("_TCR.csv.gz"), "TCR")
    # Visium HD section GSM8968967 for 11_spatial.py (Step 2.5.4).
    n_vis = extract_from_tar(tar_path, icans_dir / "visium",
                             lambda n: n.startswith("GSM8968967"), "Visium")
    print(f"TCR files newly extracted: {n_tcr}; Visium files newly extracted: {n_vis}")

    for name, url in AD_FILES.items():
        download(url, ad_dir / name)

    for name, url in PAPER_FILES.items():
        try:
            download(url, paper_dir / name)
        except Exception as exc:
            print(f"optional paper file failed: {name}: {exc}")

    # NicheNet prior model for 13_nichenet.py (Step 2.4).
    nichenet_dir = project_root() / "data" / "raw" / "nichenet"
    for name, url in NICHENET_FILES.items():
        try:
            download(url, nichenet_dir / name)
        except Exception as exc:
            print(f"NicheNet prior failed: {name}: {exc}")

    # The Piehl supplements are publisher-hosted material for a subscription
    # journal, so they are neither redistributed nor auto-downloaded. Say so
    # loudly rather than letting steps 09, 15 and 18 fail later with a KeyError.
    manual = [f"piehl_table_s{i}.xlsx" for i in range(1, 7)]
    absent = [m for m in manual if not (paper_dir / m).exists()]
    if absent:
        print("")
        print("=" * 72)
        print("ACTION NEEDED -- these must be downloaded by hand:")
        for m in absent:
            print(f"  missing  data/raw/papers/{m}")
        print("")
        print("  Source: Piehl et al., Cell, 2022, supplementary tables S1-S6.")
        print("  Steps 09_tier_a, 15_protein_cxcl16 and 18_ncm_rescue need them.")
        print("  Everything else runs without them. See data/README.md.")
        print("=" * 72)
    else:
        print("all Piehl supplementary tables present")

    print("download step complete")
    print("project root:", project_root())


if __name__ == "__main__":
    main()
