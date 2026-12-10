"""Quarterly stock turnover and dollar volume from the CRSP monthly stock file.

Output: build/stock_turnover.parquet
  permno, yq, qvol (quarterly share volume, in SHARES), qdvol (quarterly dollar
  volume, in $), turnover (share volume / average shares outstanding).

Units. In the CRSP monthly file, vol is in HUNDREDS of shares and shrout in
THOUSANDS of shares, so shares traded = vol*100 and shares outstanding =
shrout*1000; turnover = (vol*100) / (shrout*1000). NASDAQ (exchcd 3) volume is
deflated for inter-dealer double counting following Gao and Ritter (2010):
divide by 2.0 before February 2001, 1.8 for the rest of 2001, 1.6 in 2002-2003,
and 1.0 thereafter. Exchange codes come from the stocknames history, matched on
the namedt..nameenddt validity window. Quarters with no non-missing monthly
volume are set to missing (not zero).

Used by the disagreement consequence (trading-volume) results.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

d = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno", "date", "vol", "prc", "shrout"])
d["date"] = pd.to_datetime(d["date"])
d["yq"] = B.to_q(d["date"])

# exchange code at each month from the stocknames validity windows
sn = B.load_glob("crsp_stock", "stocknames.parquet",
                 columns=["permno", "namedt", "nameenddt", "exchcd"])
sn["namedt"] = pd.to_datetime(sn["namedt"])
sn["nameenddt"] = pd.to_datetime(sn["nameenddt"])
d = d.merge(sn, on="permno", how="left")
ok = ((d["date"] >= d["namedt"]) & (d["date"] <= d["nameenddt"])).fillna(False)
d.loc[~ok, "exchcd"] = np.nan
d["ok"] = ok
d = (d.sort_values(["permno", "date", "ok"])               # a valid window, if any, sorts last
       .drop_duplicates(["permno", "date"], keep="last")
       .drop(columns=["ok", "namedt", "nameenddt"]))

# Gao-Ritter NASDAQ double-counting deflator
nasdaq = d["exchcd"].isin([3, 33])
div = np.select(
    [nasdaq & (d["date"] < "2001-02-01"),
     nasdaq & (d["date"] < "2002-01-01"),
     nasdaq & (d["date"] < "2004-01-01")],
    [2.0, 1.8, 1.6], default=1.0)
d["vol"] = pd.to_numeric(d["vol"], errors="coerce").clip(lower=0)
d["shr_traded"] = d["vol"] * 100.0 / div                    # vol is in 100s of shares
d["dvol"] = d["shr_traded"] * d["prc"].abs()                # dollars

g = (d.groupby(["permno", "yq"])
       .agg(qvol=("shr_traded", lambda x: x.sum(min_count=1)),
            qdvol=("dvol", lambda x: x.sum(min_count=1)),
            shrout=("shrout", "mean"))
       .reset_index())
g["turnover"] = g["qvol"] / (g["shrout"].replace(0, np.nan) * 1000.0)  # shrout in 1000s
out = g.loc[g["yq"] >= 1980 * 4, ["permno", "yq", "qvol", "qdvol", "turnover"]]
B.save(out, "stock_turnover")
print(out[["turnover", "qdvol"]].describe().round(4).to_string())
