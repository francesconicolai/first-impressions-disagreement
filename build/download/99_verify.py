"""Verify the data store: for every parquet, report rows / columns / size and
min-max of the date column, CHECK required columns per dataset, and reconcile
against expectations. Prints PASS/FAIL per check and exits non-zero on any
failure, so orchestration can gate on it.

Francesco Nicolai & Simona Risteska
"""
import pathlib
import sys
import pyarrow.parquet as pq
import pyarrow.compute as pc
import config as C

DATECOLS = ["date", "caldt", "fdate", "rdate", "datadate", "statpers",
            "namedt", "dlstdt", "begdt", "linkdt", "sdate"]

# columns the build layer requires (beyond mere existence of the file)
REQUIRED = {
    "ibes/statsumu_epsus.parquet": ["ticker", "statpers", "fpi", "meanest", "stdev", "numest", "fpedats"],
    "ibes/ibcrsphist.parquet": ["ticker", "permno", "sdate", "edate", "score"],
    "ibes/actu_epsus.parquet": ["ticker", "pends", "anndats", "value"],
    "crsp_stock/stocknames.parquet": ["permno", "namedt", "nameenddt", "ncusip", "cusip", "shrcd", "exchcd"],
    "crsp_stock/msedelist.parquet": ["permno", "dlstdt", "dlret"],
    "compustat/sec_shortint.parquet": ["gvkey", "iid", "datadate"],
    "ccm/ccmxpf_lnkhist.parquet": ["gvkey", "lpermno", "liid", "linktype", "linkprim", "linkdt", "linkenddt"],
    "ff/factors_monthly.parquet": ["date", "mktrf", "smb", "hml", "umd", "rf"],
    "ff/fivefactors_monthly.parquet": ["date", "rmw", "cma"],
}
MSF_REQUIRED = ["permno", "date", "ret", "prc", "vol", "shrout", "cfacshr"]

fails = []


def note(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg)
    if not ok:
        fails.append(msg)


def date_range(pf, cols, path):
    dcol = next((d for d in DATECOLS if d in cols), None)
    if dcol is None:
        return ""
    try:
        t = pq.read_table(path, columns=[dcol])
        mm = pc.min_max(t.column(dcol)).as_py()
        return f"{mm['min']} .. {mm['max']}"
    except Exception as e:               # report, never swallow
        return f"(date-range read error: {e})"


print(f"store: {C.DATA}\n")
for p in sorted(C.DATA.rglob("*.parquet")):
    rel = p.relative_to(C.DATA).as_posix()
    try:
        pf = pq.ParquetFile(p)
    except Exception as e:               # truncated / corrupt file
        note(False, f"{rel}: unreadable parquet ({e})")
        continue
    n = pf.metadata.num_rows
    cols = pf.schema_arrow.names
    print(f"  {rel:60s} {n:>12,} rows  {len(cols):>3} cols  {p.stat().st_size/1e6:9.1f} MB  {date_range(pf, cols, p)}")
    req = REQUIRED.get(rel, MSF_REQUIRED if rel.startswith("crsp_stock/msf/") else None)
    if req:
        missing = [c for c in req if c not in cols]
        note(not missing, f"{rel}: required columns" + (f" MISSING {missing}" if missing else " ok"))

print()
if fails:
    print(f"{len(fails)} check(s) FAILED")
    sys.exit(1)
print("all checks passed")
