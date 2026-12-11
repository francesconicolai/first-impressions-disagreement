"""Pull CRSP mutual-fund holdings aggregates for 2015-2024 from WRDS.

One connection attempt, no automatic retry: if authentication or the connection
fails, the script stops and reports the error. Queries run sequentially on the
same connection; a failed query stops the script without reconnecting, and
years already written are kept.

Aggregation is done on the WRDS server, matching s06_crspmf_monthdated.py:
  rep_YYYY.parquet : distinct (crsp_portno, ym) report months
  ent_YYYY.parquet : per (crsp_portno, permno) with nbr_shares > 0 and permno not
                     null: first and last report month and the number of report months
with ym = 12*year + month - 1. Written to CRSPMF_AGG_DIR (default: $WRDS_STORE/Fund_Holdings/CRSP_MutualFunds/agg).
Credentials come from the libpq pgpass file; none appear here.
"""
import os, sys, time
import pandas as pd
import psycopg2

_ws = os.environ.get("WRDS_STORE", "").strip()
OUT = os.environ.get("CRSPMF_AGG_DIR", f"{_ws}/Fund_Holdings/CRSP_MutualFunds/agg" if _ws else "").strip()
if not OUT:
    raise RuntimeError("Set CRSPMF_AGG_DIR (or WRDS_STORE) before running this script.")
os.makedirs(OUT, exist_ok=True)
YEARS = range(2015, 2025)
t0 = time.time()
def say(*a):
    print(f"[{time.time()-t0:7.0f}s]", *a, flush=True)

todo = [y for y in YEARS if not (os.path.exists(f"{OUT}/rep_{y}.parquet") and os.path.exists(f"{OUT}/ent_{y}.parquet"))]
if not todo:
    say("all years already present; nothing to do"); sys.exit(0)
say("years to pull:", todo)

WRDS_USER = os.environ.get("WRDS_USER", "").strip()
if not WRDS_USER:
    raise RuntimeError("WRDS_USER is not set. Set WRDS_USER to your WRDS username.")
say(f"connecting to WRDS as {WRDS_USER} (single attempt; approve the Duo push if prompted)")
try:
    con = psycopg2.connect(host="wrds-pgdata.wharton.upenn.edu", port=9737, dbname="wrds",
                           user=WRDS_USER, sslmode="require", connect_timeout=120)
except Exception as e:
    say("CONNECTION FAILED (no retry):", repr(e)); sys.exit(2)
say("connected")

YM = "(extract(year from report_dt)::int*12 + extract(month from report_dt)::int - 1)"
try:
    for y in todo:
        lo, hi = f"{y}-01-01", f"{y+1}-01-01"
        q_rep = f"""select distinct crsp_portno, {YM} as ym
                    from crsp_q_mutualfunds.holdings
                    where report_dt >= '{lo}' and report_dt < '{hi}' and crsp_portno is not null"""
        rep = pd.read_sql(q_rep, con)
        q_ent = f"""select crsp_portno, permno, min({YM}) as ym_first, max({YM}) as ym_last,
                           count(distinct {YM}) as n_rep
                    from crsp_q_mutualfunds.holdings
                    where report_dt >= '{lo}' and report_dt < '{hi}' and crsp_portno is not null
                      and permno is not null and nbr_shares > 0
                    group by crsp_portno, permno"""
        ent = pd.read_sql(q_ent, con)
        rep.to_parquet(f"{OUT}/rep_{y}.parquet", index=False)
        ent.to_parquet(f"{OUT}/ent_{y}.parquet", index=False)
        mon = rep.groupby("crsp_portno").ym.nunique()
        say(f"{y}: report months {len(rep):,} (portfolios {rep.crsp_portno.nunique():,}, "
            f"reporting 10+ months {int((mon >= 10).sum()):,}); pairs {len(ent):,}")
except Exception as e:
    say("QUERY FAILED (no reconnect):", repr(e)); con.close(); sys.exit(3)
con.close(); say("done")
