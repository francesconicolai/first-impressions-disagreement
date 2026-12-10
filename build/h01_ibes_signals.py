"""Build the external-signal (IBES) panel per (permno, quarter).

Signals (the manager's 'external data sources'):
  PTIR    = mean analyst price target / price - 1   (implied expected return)
  REC     = 3 - mean recommendation                 (1=SB..5=SS -> higher=bullish)
  FEPS    = mean FY1 EPS forecast / price            (forward earnings yield)
  EPS_REV = quarter change in FY1 mean EPS / price   (forecast revision)
  DISP    = stdev of FY1 EPS / |mean EPS|            (analyst disagreement / risk)

EPS_REV compares consecutive quarters only when both consensus levels target the
SAME fiscal period end (fpedats), killing FY1-rollover pseudo-revisions, and
split-adjusts the prior level with the CRSP cfacshr ratio. DISP requires at
least two estimates. Linked IBES ticker -> CRSP permno via wrdsapps ibcrsphist
(valid-date interval, link score <= 2).
Output: build/ibes_signals.parquet

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

D = B.DATA / "ibes"
link = pd.read_parquet(D / "ibcrsphist.parquet")
link["sdate"] = pd.to_datetime(link["sdate"]); link["edate"] = pd.to_datetime(link["edate"])
link = link[link["score"] <= 2]                            # high-quality links only
link = link[["ticker", "permno", "sdate", "edate"]]

# quarter-end price and share-adjustment factor from msf
msf = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno", "date", "prc", "cfacshr"])
msf["date"] = pd.to_datetime(msf["date"]); msf["yq"] = B.to_q(msf["date"])
prc = (msf.assign(prc=msf["prc"].abs()).sort_values(["permno", "date"])
          .drop_duplicates(["permno", "yq"], keep="last")[["permno", "yq", "prc", "cfacshr"]])
prc = prc[prc["prc"] > 0]


def to_permno(df, statcol="statpers"):
    df[statcol] = pd.to_datetime(df[statcol])
    df = df.merge(link, on="ticker", how="inner")
    df = df[(df[statcol] >= df["sdate"]) & (df[statcol] <= df["edate"])]
    df["yq"] = B.to_q(df[statcol])
    return df.sort_values(statcol).drop_duplicates(["permno", "yq"], keep="last")

# price targets
ptg = pd.read_parquet(D / "ptgsumu.parquet", columns=["ticker", "statpers", "meanptg", "numest"])
ptg = to_permno(ptg)[["permno", "yq", "meanptg"]]
# recommendations
rec = pd.read_parquet(D / "recdsum.parquet", columns=["ticker", "statpers", "meanrec", "numrec"])
rec = to_permno(rec)[["permno", "yq", "meanrec"]]
# EPS FY1 consensus (fpedats = the fiscal period the consensus targets)
eps = pd.read_parquet(D / "statsumu_epsus.parquet",
                      columns=["ticker", "statpers", "fpi", "meanest", "stdev", "numest", "fpedats"])
eps = eps[eps["fpi"].astype(str) == "1"]
eps = to_permno(eps)[["permno", "yq", "meanest", "stdev", "numest", "fpedats"]]

# assemble
s = prc.merge(ptg, on=["permno", "yq"], how="left").merge(rec, on=["permno", "yq"], how="left") \
       .merge(eps, on=["permno", "yq"], how="left")
s["PTIR"] = (s["meanptg"] / s["prc"] - 1).clip(-0.9, 3.0)
s["REC"] = 3.0 - s["meanrec"]
s["FEPS"] = (s["meanest"] / s["prc"]).clip(-0.5, 0.5)
s = s.sort_values(["permno", "yq"])
g = s.groupby("permno")
prev_est, prev_yq = g["meanest"].shift(1), g["yq"].shift(1)
prev_fac, prev_fpe = g["cfacshr"].shift(1), g["fpedats"].shift(1)
adj = s["cfacshr"] / prev_fac                              # split factor between quarters
ok = (s["yq"] - prev_yq == 1) & (s["fpedats"] == prev_fpe) # adjacent, same fiscal target
s["EPS_REV"] = (((s["meanest"] - prev_est * adj) / s["prc"]).where(ok)).clip(-0.5, 0.5)
s["DISP"] = (s["stdev"] / s["meanest"].abs().clip(lower=0.01)).where(s["numest"] >= 2).clip(0, 5)

out = s[["permno", "yq", "PTIR", "REC", "FEPS", "EPS_REV", "DISP"]]
B.save(out, "ibes_signals")
print("\n--- h01 diagnostics ---")
for c in ["PTIR", "REC", "FEPS", "EPS_REV", "DISP"]:
    cov = out[c].notna()
    yq0 = out.loc[cov, "yq"].min()
    print(f"  {c:8s} n={cov.sum():>9,}  from {B.q_label(yq0)}  mean={out[c].mean():+.3f}")
