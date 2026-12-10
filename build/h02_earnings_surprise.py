"""Build the quarterly earnings-surprise (fundamental-news) panel per (permno, yq).

SUE = (reported quarterly EPS - last quarterly consensus before the announcement)
      / price, and a standardized version / dispersion of estimates. The consensus
is the IBES fpi=6 (next-quarter) mean forecast, matched to the actual on the
fiscal period end and the latest statistics date on or before the announcement.

  abs_sue   = |actual - consensus| / price        (price-scaled news magnitude)
  abs_sue_s = |actual - consensus| / stdev(est)   (standardized unexpected earnings)

The scaling price is the month-end price BEFORE the announcement month (pre-
announcement, so the denominator does not embed the announcement return); the
consensus is the last statistics date strictly before the announcement; IBES
links are screened to score <= 2.

Output: build/earnings_surprise.parquet

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

D = B.DATA / "ibes"

# IBES ticker -> permno link (valid-date interval, high-quality links only)
link = pd.read_parquet(D / "ibcrsphist.parquet",
                       columns=["ticker", "permno", "sdate", "edate", "score"])
link = link[link["score"] <= 2].drop(columns=["score"])
link["sdate"] = pd.to_datetime(link["sdate"]); link["edate"] = pd.to_datetime(link["edate"])

def to_permno(df, datecol):
    df = df.merge(link, on="ticker", how="inner")
    df = df[(df[datecol] >= df["sdate"]) & (df[datecol] <= df["edate"])]
    return df.drop(columns=["sdate", "edate"])

# reported quarterly actuals
act = pd.read_parquet(D / "actu_epsus.parquet", columns=["ticker", "pends", "anndats", "value"])
act["pends"] = pd.to_datetime(act["pends"]); act["anndats"] = pd.to_datetime(act["anndats"])
act = to_permno(act, "anndats").rename(columns={"value": "actual"})

# fpi=6 quarterly consensus (already downloaded in statsumu_epsus)
con = pd.read_parquet(D / "statsumu_epsus.parquet",
                      columns=["ticker", "statpers", "fpi", "fpedats", "meanest", "stdev"])
con = con[con["fpi"].astype(str) == "6"].copy()
con["statpers"] = pd.to_datetime(con["statpers"]); con["fpedats"] = pd.to_datetime(con["fpedats"])
con = to_permno(con, "statpers")[["permno", "fpedats", "statpers", "meanest", "stdev"]]

# match: consensus period-end == actual period-end, last statpers strictly before
# the announcement (a whole-row tail, so consensus vintages are never mixed)
m = act.merge(con, left_on=["permno", "pends"], right_on=["permno", "fpedats"], how="inner")
m = m[m["statpers"] < m["anndats"]]
m = m.sort_values("statpers").groupby(["permno", "pends"], as_index=False).tail(1)

m["surprise"] = m["actual"] - m["meanest"]
m["yq"] = B.to_q(m["anndats"])

# PRE-announcement price: the month-end price in the month before the announcement
msf = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno", "date", "prc"])
msf["date"] = pd.to_datetime(msf["date"])
msf["mkey"] = msf["date"].dt.year * 12 + msf["date"].dt.month
prc = (msf.assign(prc=msf["prc"].abs()).sort_values(["permno", "date"])
          .drop_duplicates(["permno", "mkey"], keep="last")[["permno", "mkey", "prc"]])
prc = prc[prc["prc"] > 0]
m["mkey"] = m["anndats"].dt.year * 12 + m["anndats"].dt.month - 1
m = m.merge(prc, on=["permno", "mkey"], how="left")

m["abs_sue"]   = (m["surprise"].abs() / m["prc"]).clip(0, 1.0)
m["sue"]       = (m["surprise"] / m["prc"]).clip(-1.0, 1.0)
m["abs_sue_s"] = (m["surprise"].abs() / m["stdev"].clip(lower=0.01)).clip(0, 50)

# one row per (permno, yq): average across any multiple announcements
out = (m.dropna(subset=["abs_sue"])
        .groupby(["permno", "yq"], as_index=False)
        .agg(abs_sue=("abs_sue", "mean"), sue=("sue", "mean"),
             abs_sue_s=("abs_sue_s", "mean"), n_ann=("abs_sue", "size")))

B.save(out, "earnings_surprise")
print("\n--- h02 diagnostics ---")
print(f"  rows (permno-qtr): {len(out):,}  permnos: {out.permno.nunique():,}")
print(f"  from {B.q_label(out.yq.min())} to {B.q_label(out.yq.max())}")
print(f"  abs_sue   mean={out.abs_sue.mean():.4f}  median={out.abs_sue.median():.4f}")
print(f"  abs_sue_s mean={out.abs_sue_s.mean():.3f}  median={out.abs_sue_s.median():.3f}")
