"""Short-interest ratio per stock-quarter (alternative short-sale-constraint proxy
for the conditional-Miller robustness). Compustat sec_shortint linked to permno via
CCM, scaled by CRSP shares outstanding. Coverage begins 2006. Output:
build/short_interest.parquet (permno, yq, sir).
Francesco Nicolai & Simona Risteska
"""
import pandas as pd
import build_io as B

si = pd.read_parquet(B.DATA / "compustat" / "sec_shortint.parquet")
si["datadate"] = pd.to_datetime(si["datadate"])
# raw (unadjusted) short interest matches the unadjusted CRSP shrout basis; the
# split-adjusted field is kept only as a fallback for stores pulled before the
# 07c column widening
if "shortint" not in si.columns:
    print("WARNING: raw shortint not in store; falling back to shortintadj (re-run 07c)")
    si["shortint"] = si["shortintadj"]

ccm = pd.read_parquet(B.DATA / "ccm" / "ccmxpf_lnkhist.parquet")
ccm = ccm[ccm.linktype.isin(["LU","LC"]) & ccm.linkprim.isin(["P","C"])].copy()
ccm["linkdt"] = pd.to_datetime(ccm["linkdt"]); ccm["linkenddt"] = pd.to_datetime(ccm["linkenddt"]).fillna(pd.Timestamp("2099-12-31"))
# match the SECURITY, not just the company: the CCM link identifies the Compustat
# issue (liid) each permno refers to
m = si.merge(ccm[["gvkey","liid","lpermno","linkdt","linkenddt"]], on="gvkey", how="inner")
m = m[(m["iid"] == m["liid"]) & (m.datadate >= m.linkdt) & (m.datadate <= m.linkenddt)].copy()
m["permno"] = m["lpermno"].astype(int); m["yq"] = B.to_q(m["datadate"])
m = m.sort_values("datadate").drop_duplicates(["permno","yq"], keep="last")   # last reading in quarter

# shares outstanding (quarter-end) from CRSP msf
msf = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno","date","shrout"])
msf["date"] = pd.to_datetime(msf["date"]); msf["yq"] = B.to_q(msf["date"])
sh = (msf.sort_values("date").drop_duplicates(["permno","yq"], keep="last")[["permno","yq","shrout"]])
m = m.merge(sh, on=["permno","yq"], how="left")
m["sir"] = (m["shortint"] / (m["shrout"] * 1e3)).clip(0, 1)
out = m.dropna(subset=["sir"])[["permno","yq","sir"]]

B.save(out, "short_interest")
print(f"short_interest: {len(out):,} rows, {out.permno.nunique():,} stocks, "
      f"{out.yq.min()//4}..{out.yq.max()//4}; median SIR {out.sir.median():.4f}")
