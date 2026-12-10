"""Stock-quarter book-equity and book-debt panel from Compustat (for the Johnson
leverage robustness and the value/optimism interaction). Annual fundamentals linked
to permno via CCM, made available with a six-month reporting lag, then assigned to
calendar quarters (most recent available, forward-filled).

Output: build/comp_chars.parquet (permno, yq, debt, be)
  debt = dltt + dlc (book debt);  be = seq + txditc - preferred (Fama-French book equity)
R forms market leverage = debt/(debt+ME) and book-to-market = be/ME using CRSP ME.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

f = pd.read_parquet(B.DATA / "compustat" / "funda.parquet",
                    columns=["gvkey","datadate","indfmt","datafmt","popsrc","consol",
                             "seq","ceq","txditc","pstkrv","pstkl","pstk","dltt","dlc"])
f = f[(f.indfmt=="INDL") & (f.datafmt=="STD") & (f.popsrc=="D") & (f.consol=="C")].copy()
f["datadate"] = pd.to_datetime(f["datadate"])
PS  = f["pstkrv"].fillna(f["pstkl"]).fillna(f["pstk"])
SE  = f["seq"].fillna(f["ceq"] + PS.fillna(0))
f["be"]   = SE + f["txditc"].fillna(0) - PS.fillna(0)
f["debt"] = f["dltt"].fillna(0) + f["dlc"].fillna(0)
f = f.dropna(subset=["be"]).sort_values(["gvkey","datadate"]).drop_duplicates(["gvkey","datadate"], keep="last")

# CCM link gvkey -> permno (primary, valid-date)
ccm = pd.read_parquet(B.DATA / "ccm" / "ccmxpf_lnkhist.parquet")
ccm = ccm[ccm.linktype.isin(["LU","LC"]) & ccm.linkprim.isin(["P","C"])].copy()
ccm["linkdt"] = pd.to_datetime(ccm["linkdt"])
ccm["linkenddt"] = pd.to_datetime(ccm["linkenddt"]).fillna(pd.Timestamp("2099-12-31"))
m = f.merge(ccm[["gvkey","lpermno","linkdt","linkenddt"]], on="gvkey", how="inner")
m = m[(m.datadate >= m.linkdt) & (m.datadate <= m.linkenddt)].copy()
m["permno"] = m["lpermno"].astype(int)

# availability: fiscal-year data usable six months after the fiscal year-end
m["avail"]    = m["datadate"] + pd.DateOffset(months=6)
m["avail_yq"] = B.to_q(m["avail"])
m = (m[["permno","avail_yq","be","debt"]].dropna(subset=["avail_yq"])
       .sort_values(["permno","avail_yq"]).drop_duplicates(["permno","avail_yq"], keep="last"))

# assign to the CRSP quarterly grid: most recent available annual obs (merge_asof)
grid = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno","yq"]).drop_duplicates()
grid = grid.sort_values(["yq","permno"]); m = m.sort_values(["avail_yq","permno"])
out = pd.merge_asof(grid, m, by="permno", left_on="yq", right_on="avail_yq", direction="backward", tolerance=6)
out = out.dropna(subset=["be"])[["permno","yq","debt","be"]]

B.save(out, "comp_chars")
print(f"comp_chars: {len(out):,} permno-quarters, {out.permno.nunique():,} stocks, "
      f"{B.q_label(int(out.yq.min()))}..{B.q_label(int(out.yq.max()))}")
print(f"  be<=0 share {100*(out.be<=0).mean():.1f}%  median debt {out.debt.median():.1f}  median be {out.be.median():.1f}")
