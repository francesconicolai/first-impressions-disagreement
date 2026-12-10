"""Stock-quarter liquidity panel from the CRSP monthly stock file (msf).

Computes quarterly Amihud-style illiquidity, log dollar volume, monthly-return
dispersion, and turnover per (permno, yq) from CRSP msf. Used by
R/v5_iad_where.R (Panel C: Amihud illiquidity terciles at entry).

Output: build/liquidity.parquet (permno, yq, illiq, logdvol, ivol, turn)

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

msf = B.load_glob("crsp_stock", "msf/*.parquet",
                  columns=["permno", "date", "ret", "prc", "vol", "shrout"])
msf["date"] = pd.to_datetime(msf["date"])
msf["yq"] = B.to_q(msf["date"])
msf["ret"] = pd.to_numeric(msf["ret"], errors="coerce")
msf["vol"] = pd.to_numeric(msf["vol"], errors="coerce")
msf["prc"] = pd.to_numeric(msf["prc"], errors="coerce").abs()
msf["shrout"] = pd.to_numeric(msf["shrout"], errors="coerce")

msf["dvol"] = msf["vol"] * msf["prc"]                           # $100s (vol in 100s)
msf["amihud_m"] = np.where(msf["dvol"] > 0, msf["ret"].abs() * 1e6 / msf["dvol"], np.nan)
msf["turn_m"] = np.where(msf["shrout"] > 0, msf["vol"] / msf["shrout"], np.nan)

g = (msf.groupby(["permno", "yq"], as_index=False)
        .agg(amihud=("amihud_m", "mean"),
             dvol_mean=("dvol", "mean"),
             ivol=("ret", "std"),
             turn=("turn_m", "mean")))
g["illiq"] = np.log(g["amihud"].where(g["amihud"] > 0))
g["logdvol"] = np.log(g["dvol_mean"].where(g["dvol_mean"] > 0))
g["ivol"] = g["ivol"].clip(0.0, 1.0)
g["turn"] = g["turn"].clip(0.0, 5.0)

out = g[["permno", "yq", "illiq", "logdvol", "ivol", "turn"]].sort_values(["permno", "yq"])
B.save(out, "liquidity")
print(f"liquidity: {len(out):,} stock-quarters, {out['permno'].nunique():,} stocks, "
      f"{B.q_label(int(out['yq'].min()))}..{B.q_label(int(out['yq'].max()))}")
