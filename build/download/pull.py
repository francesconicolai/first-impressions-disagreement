"""Reusable pull helpers: whole-table and year-partitioned downloads to parquet,
with a manifest recording row counts / date ranges for verification.

Francesco Nicolai & Simona Risteska
"""
import json
import time
import pathlib
import datetime as dt
import wrds_io as w

MANIFEST = w.DATA / "_manifest.jsonl"


def _log(rec):
    rec["ts"] = dt.datetime.now().isoformat(timespec="seconds")
    with open(MANIFEST, "a") as f:
        f.write(json.dumps(rec, default=str) + "\n")
    print("  [manifest]", {k: rec[k] for k in ("name", "rows", "out") if k in rec})


def pull_whole(name, sql, outpath, skip_existing=True):
    """Download a full query result to a single parquet file."""
    outpath = pathlib.Path(outpath)
    if skip_existing and outpath.exists():
        print(f"[skip] {name}: {outpath.name} exists")
        return outpath
    t0 = time.time()
    print(f"[pull] {name} -> {outpath.name}")
    df = w.q(sql)
    w.save_parquet(df, outpath)
    _log({"name": name, "rows": len(df), "cols": df.shape[1],
          "out": str(outpath), "secs": round(time.time() - t0, 1)})
    return outpath


def pull_by_year(name, lib, tab, datecol, cols, outdir, prefix,
                 y0, y1, where_extra="", skip_existing=True):
    """Download a large table one calendar year at a time -> prefix_YYYY.parquet."""
    outdir = pathlib.Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    collist = ", ".join(cols)
    total = 0
    for yr in range(y0, y1 + 1):
        outpath = outdir / f"{prefix}_{yr}.parquet"
        if skip_existing and outpath.exists():
            print(f"  [skip] {prefix} {yr}")
            continue
        t0 = time.time()
        sql = (f"select {collist} from {lib}.{tab} "
               f"where {datecol} >= '{yr}-01-01' and {datecol} <= '{yr}-12-31' "
               f"{where_extra}")
        df = w.q(sql)
        if len(df):
            w.save_parquet(df, outpath)
        total += len(df)
        print(f"  {prefix} {yr}: {len(df):>9,} rows  ({time.time()-t0:.1f}s)")
        _log({"name": f"{name}:{yr}", "rows": len(df), "out": str(outpath),
              "secs": round(time.time() - t0, 1)})
    print(f"[done] {name}: {total:,} rows total")
    return total
