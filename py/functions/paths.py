from __future__ import annotations

from pathlib import Path

import yaml


def project_root() -> Path:
    return Path(__file__).resolve().parents[2]


def load_config() -> dict:
    cfg_path = project_root() / "config" / "config.yaml"
    with cfg_path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def resolve(path_key: str, cfg: dict | None = None) -> Path:
    cfg = cfg or load_config()
    return project_root() / cfg["paths"][path_key]


def ensure_dirs(cfg: dict | None = None) -> None:
    cfg = cfg or load_config()
    for key in ("raw_icans", "raw_ad", "raw_papers", "processed", "results", "tables", "figures", "logs"):
        resolve(key, cfg).mkdir(parents=True, exist_ok=True)
