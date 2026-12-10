"""Trailing and forward 12-month realized volatility from CRSP monthly returns.

Output: build/stock_rvol.parquet
  permno, yq, rvol_trail (annualized SD of the trailing 12 monthly returns),
  rvol_fwd (the same measure 12 months ahead = next-year realized volatility).

Used by the disagreement consequence (volatility) results.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

d = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno", "date", "ret"])
d["date"] = pd.to_datetime(d["date"])
d["ret"] = pd.to_numeric(d["ret"], errors="coerce")
d = d.sort_values(["permno", "date"])
d["rvol_trail"] = (d.groupby("permno")["ret"]
                     .transform(lambda s: s.rolling(12, min_periods=8).std()) * np.sqrt(12))
d["rvol_fwd"] = d.groupby("permno")["rvol_trail"].shift(-12)        # next-12m realized vol
d["yq"] = B.to_q(d["date"])
q = (d.sort_values("date").groupby(["permno", "yq"]).tail(1)
       [["permno", "yq", "rvol_trail", "rvol_fwd"]])
q = q[q["yq"] >= 1980 * 4]
B.save(q, "stock_rvol")
print(q[["rvol_trail", "rvol_fwd"]].describe().round(3).to_string())
