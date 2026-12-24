from __future__ import annotations

import gzip
import json
import logging
from pathlib import Path

import pandas as pd


def setup_logger(name: str, log_path: Path) -> logging.Logger:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    fh = logging.FileHandler(log_path, encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def read_csv_maybe_gz(path: Path, **kwargs) -> pd.DataFrame:
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return pd.read_csv(handle, **kwargs)
    return pd.read_csv(path, **kwargs)


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, default=str), encoding="utf-8")


def bh_fdr(pvalues) -> pd.Series:
    s = pd.Series(pvalues, dtype=float)
    n = s.notna().sum()
    if n == 0:
        return s
    order = s.rank(method="first")
    ranked = s.sort_values()
    adj = ranked * n / pd.Series(range(1, len(ranked) + 1), index=ranked.index)
    adj = adj[::-1].cummin()[::-1].clip(upper=1.0)
    out = pd.Series(index=s.index, dtype=float)
    out.loc[adj.index] = adj
    return out
