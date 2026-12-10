"""Analyst coverage (number of FY1 EPS estimates) per stock-quarter, for the
information-quality horse race (Xiouros-Zapatero defense). Same IBES->permno
linking as h01_ibes_signals. Output: build/ibes_coverage.parquet (permno, yq, numest).
Francesco Nicolai & Simona Risteska
"""
import pandas as pd
import build_io as B

D = B.DATA / "ibes"
link = pd.read_parquet(D / "ibcrsphist.parquet", columns=["ticker","permno","sdate","edate","score"])
link = link[link["score"] <= 2].drop(columns=["score"])    # high-quality links only
link["sdate"] = pd.to_datetime(link["sdate"]); link["edate"] = pd.to_datetime(link["edate"])

eps = pd.read_parquet(D / "statsumu_epsus.parquet", columns=["ticker","statpers","fpi","numest"])
eps = eps[eps["fpi"].astype(str) == "1"].copy()
eps["statpers"] = pd.to_datetime(eps["statpers"])
eps = eps.merge(link, on="ticker", how="inner")
eps = eps[(eps.statpers >= eps.sdate) & (eps.statpers <= eps.edate)]
eps["yq"] = B.to_q(eps["statpers"])
out = (eps.sort_values("statpers").drop_duplicates(["permno","yq"], keep="last")[["permno","yq","numest"]])
B.save(out, "ibes_coverage")
print(f"ibes_coverage: {len(out):,} rows, median numest {out.numest.median():.0f}")
