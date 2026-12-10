"""Shared helpers for the panel-build stage (reads the WRDS parquet store).
Francesco Nicolai & Simona Risteska
"""
import os
import pathlib
import glob
import pandas as pd

_DATA_ENV = os.environ.get("MF_DATA_ROOT", "").strip()
if not _DATA_ENV:
    raise RuntimeError(
        "MF_DATA_ROOT is not set. Set MF_DATA_ROOT to the directory holding your "
        "raw WRDS/Morningstar data folders (see replication/README.md)."
    )
DATA = pathlib.Path(_DATA_ENV)
BUILD = DATA / "build"
BUILD.mkdir(parents=True, exist_ok=True)


def load_glob(subdir, pattern="*.parquet", columns=None):
    files = sorted(glob.glob(str(DATA / subdir / pattern)))
    if not files:
        raise FileNotFoundError(f"no parquet under {DATA/subdir}/{pattern}")
    return pd.concat((pd.read_parquet(f, columns=columns) for f in files),
                     ignore_index=True)


def to_q(dates):
    """Datetime-like -> integer year-quarter (year*4 + (q-1)); monotone & diffable."""
    p = pd.PeriodIndex(pd.to_datetime(dates), freq="Q")
    return p.year * 4 + (p.quarter - 1)


def q_label(yq):
    """Inverse of to_q for display: integer yq -> 'YYYYQk'."""
    yq = int(yq)
    return f"{yq // 4}Q{yq % 4 + 1}"


def save(df, name):
    out = BUILD / f"{name}.parquet"
    df.to_parquet(out, engine="pyarrow", compression="snappy", index=False)
    print(f"  saved {name}: {len(df):,} rows, {df.shape[1]} cols -> {out}")
    return out
