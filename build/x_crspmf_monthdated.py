"""Stage x_crspmf_monthdated: month-dated fund entries and monthly stock returns.

Inputs (WRDS tables held in a local parquet store, WRDS_STORE below; pulled from
crsp_q_mutualfunds.holdings, crsp_a_stock.dsf, and crsp_a_indexes.dsp500list):
  <WRDS_STORE>/Fund_Holdings/CRSP_MutualFunds/holdings/holdings_YYYY.parquet
        CRSP mutual-fund portfolio holdings (crsp_portno, report_dt, permno, nbr_shares),
        2009-2014; a growing share of portfolios report monthly from about 2010
  <WRDS_STORE>/Fund_Holdings/CRSP_MutualFunds/agg/rep_YYYY.parquet, ent_YYYY.parquet
        the same report months and pair entries for 2015-2024, aggregated on the WRDS
        server by x_crspmf_monthdated_pull_2015_2024.py (run that script first)
  <WRDS_STORE>/Equity_Accounting/CRSP/dsf/dsf_YYYY.parquet   CRSP daily stock file
  <WRDS_STORE>/_core_full/crsp_a_indexes/dsp500list/dsp500list_all.parquet
        S&P 500 membership spells (permno, start, ending)
Outputs (build/):
  crspmf_report_months   distinct (crsp_portno, ym) report months, 2009-2024
  crspmf_pair_entries    per (crsp_portno, permno): first and last report month with a
                         positive holding, number of reports
  crsp_monthly_logret    (permno, ym, lr) monthly log returns 2009-2024 compounded from dsf
  sp500_list             the S&P 500 membership spells
Used by 14_selection_timing.R (month-dated entries), a35_entry_dates.R, a36_listing_index.R.

Francesco Nicolai & Simona Risteska
"""
import glob, os, time
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import build_io as B

WRDS_STORE = os.environ.get("WRDS_STORE", "").strip()
if not WRDS_STORE:
    raise RuntimeError("WRDS_STORE is not set. Set WRDS_STORE to the local WRDS archive containing CRSP MF holdings and daily returns.")
t0 = time.time()

# (a) CRSP mutual-fund holdings: report months and first/last holding month per pair
fs = sorted(f for f in glob.glob(f"{WRDS_STORE}/Fund_Holdings/CRSP_MutualFunds/holdings/holdings_*.parquet")
            if 2009 <= int(f.split("_")[-1][:4]) <= 2014)
rep, ent = [], []
for f in fs:
    d = pq.read_table(f, columns=["crsp_portno", "report_dt", "permno", "nbr_shares"]).to_pandas()
    d = d.dropna(subset=["crsp_portno", "report_dt"])
    d["report_dt"] = pd.to_datetime(d["report_dt"]); d["ym"] = d.report_dt.dt.year * 12 + d.report_dt.dt.month - 1
    rep.append(d[["crsp_portno", "ym"]].drop_duplicates())
    ent.append(d[d.permno.notna() & (d.nbr_shares > 0)].groupby(["crsp_portno", "permno"], as_index=False)
               .agg(ym_first=("ym", "min"), ym_last=("ym", "max"), n_rep=("ym", "nunique")))
    print(os.path.basename(f), f"{len(d):,} rows", f"{time.time()-t0:.0f}s", flush=True)
AGG = f"{WRDS_STORE}/Fund_Holdings/CRSP_MutualFunds/agg"
for y in range(2015, 2025):
    r = pd.read_parquet(f"{AGG}/rep_{y}.parquet"); e = pd.read_parquet(f"{AGG}/ent_{y}.parquet")
    rep.append(r[["crsp_portno", "ym"]]); ent.append(e[["crsp_portno", "permno", "ym_first", "ym_last", "n_rep"]])
    print("agg", y, f"{len(r):,} report months, {len(e):,} pairs", flush=True)
rep = pd.concat(rep); rep["crsp_portno"] = rep.crsp_portno.astype("int64"); rep["ym"] = rep.ym.astype("int64"); rep = rep.drop_duplicates()
ent = pd.concat(ent)
for c in ["crsp_portno", "permno", "ym_first", "ym_last", "n_rep"]: ent[c] = ent[c].astype("int64")
ent = ent.groupby(["crsp_portno", "permno"], as_index=False).agg(ym_first=("ym_first", "min"), ym_last=("ym_last", "max"), n_rep=("n_rep", "sum"))
B.save(rep, "crspmf_report_months"); B.save(ent, "crspmf_pair_entries")

# (b) monthly log returns from the daily file
out = []
for y in range(2009, 2025):
    f = f"{WRDS_STORE}/Equity_Accounting/CRSP/dsf/dsf_{y}.parquet"
    d = pq.read_table(f, columns=["permno", "date", "ret"]).to_pandas().dropna(subset=["ret"])
    d["date"] = pd.to_datetime(d["date"]); d["ym"] = d.date.dt.year * 12 + d.date.dt.month - 1
    d["lr"] = np.log1p(d.ret.clip(-0.8, 3))
    out.append(d.groupby(["permno", "ym"], as_index=False).lr.sum())
    print("dsf", y, f"{time.time()-t0:.0f}s", flush=True)
B.save(pd.concat(out), "crsp_monthly_logret")

# (c) S&P 500 membership spells
sp = pd.read_parquet(f"{WRDS_STORE}/_core_full/crsp_a_indexes/dsp500list/dsp500list_all.parquet")
B.save(sp, "sp500_list")
print(f"done in {time.time()-t0:.0f}s")
