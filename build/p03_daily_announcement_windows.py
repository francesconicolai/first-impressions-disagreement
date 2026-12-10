"""Pull CRSP daily stock windows around earnings announcements.

For every IBES quarterly earnings announcement matched to a permno (the same
actuals-and-link screen as h02_earnings_surprise: actu_epsus announcement dates,
ibcrsphist link with score <= 2), stream the CRSP daily file for the window
[announcement - 45 calendar days, announcement + 60 calendar days]. The window
covers thirty trading days of pre-announcement baseline and thirty-five of
post-announcement drift for the announcement-volume analysis (v5_main_announcements.R).

The join runs on the WRDS server over an unnested (permno, anndats) array, so
only the window days ever leave the server (read-only; no temp table).

Output: build/daily_ann_windows_long.parquet
        (permno, date, vol, ret, prc, shrout, anndats)

Francesco Nicolai & Simona Risteska
"""
import pathlib
import time

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

import build_io as B
import sys
sys.path.insert(0, str(pathlib.Path(__file__).parent / "download"))
import wrds_io as w

D = B.DATA / "ibes"

# IBES ticker -> permno link (valid-date interval, high-quality links only)
link = pd.read_parquet(D / "ibcrsphist.parquet",
                       columns=["ticker", "permno", "sdate", "edate", "score"])
link = link[link["score"] <= 2].drop(columns=["score"])
link["sdate"] = pd.to_datetime(link["sdate"])
link["edate"] = pd.to_datetime(link["edate"])

# reported quarterly actuals: one row per announcement
act = pd.read_parquet(D / "actu_epsus.parquet", columns=["ticker", "anndats"])
act["anndats"] = pd.to_datetime(act["anndats"])
act = act.merge(link, on="ticker", how="inner")
act = act[(act["anndats"] >= act["sdate"]) & (act["anndats"] <= act["edate"])]
ann = act[["permno", "anndats"]].drop_duplicates()
ann["anndats"] = ann["anndats"].dt.date
print(f"announcements to window: {len(ann):,}", flush=True)

permnos = ann["permno"].astype(int).tolist()
anndats = ann["anndats"].tolist()
raw = w.get_engine().raw_connection()
try:
    print("streaming dsf windows (read-only unnest join)...", flush=True)
    scur = raw.cursor(name="dsf_stream")
    scur.itersize = 300000
    scur.execute("""
        select d.permno, d.date, d.vol, d.ret, d.prc, d.shrout, a.anndats
        from crsp_a_stock.dsf d
        join unnest(%(p)s::int[], %(a)s::date[]) as a(permno, anndats)
          on d.permno = a.permno
         and d.date between a.anndats - interval '45 days' and a.anndats + interval '60 days'
    """, {"p": permnos, "a": anndats})
    out = B.DATA / "build" / "daily_ann_windows_long.parquet"
    writer = None
    n = 0
    t0 = time.time()
    while True:
        rows = scur.fetchmany(300000)
        if not rows:
            break
        df = pd.DataFrame(rows, columns=["permno", "date", "vol", "ret", "prc", "shrout", "anndats"])
        for c in ("vol", "ret", "prc", "shrout"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
        tbl = pa.Table.from_pandas(df, preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(out, tbl.schema)
        writer.write_table(tbl)
        n += len(df)
        print(f"  {n:,} rows ({time.time() - t0:.0f}s)", flush=True)
    if writer:
        writer.close()
    print(f"DONE: {n:,} daily rows -> {out}", flush=True)
finally:
    raw.close()
