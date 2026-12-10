"""Crosswalk Morningstar share classes to Thomson-Reuters s12 (the holdings key).

Chain:  Morningstar CUSIP[:8] -> CRSP fund_hdr.cusip8 -> crsp_fundno
        -> wficn (MFLINKS mflink1) -> s12 fundno (MFLINKS mflink2).
CUSIP primary, ticker backup.

Inputs:
  - Morningstar Direct export (survivorship-free US open-end), with columns
    SecId, FundId, Name, CUSIP, Ticker, US Category Group,
    Active/Passive Strategy Type, Manager History  (see README for the pull).
  - crsp_mf/fund_hdr.parquet (CRSP mutual-fund header: crsp_fundno, cusip8, ticker)
  - mflinks/mflink1.parquet (crsp_fundno -> wficn), mflink2.parquet (wficn -> fundno)

Output: manager/xwalk_ms_crsp.parquet (one row per matched Morningstar share class).

Francesco Nicolai & Simona Risteska
"""
import pandas as pd
import build_io as B

D = str(B.DATA)
MS = D + "/morningstar/morningstar_funds.parquet"     # <- Morningstar Direct export (see README)
(B.DATA / "manager").mkdir(exist_ok=True)
OUT = D + "/manager/xwalk_ms_crsp.parquet"

ms = pd.read_parquet(MS, columns=["SecId", "FundId", "Name", "CUSIP", "Ticker",
                                  "US Category Group", "Active/Passive Strategy Type",
                                  "Manager History"])
hdr = pd.read_parquet(D + "/crsp_mf/fund_hdr.parquet",
                      columns=["crsp_fundno", "cusip8", "ticker", "fund_name"])
ml1 = pd.read_parquet(D + "/mflinks/mflink1.parquet")                       # crsp_fundno -> wficn
ml2 = pd.read_parquet(D + "/mflinks/mflink2.parquet", columns=["wficn", "fundno"]).dropna().drop_duplicates()
print(f"Morningstar SC {len(ms):,} | CRSP hdr {len(hdr):,} | mflink1 {len(ml1):,} | mflink2 pairs {len(ml2):,}")

# (1) CUSIP8 primary match (share-class level). A header CUSIP reused across
# different crsp_fundno is ambiguous and dropped outright (same rule as tickers),
# which also makes the match deterministic across fresh CRSP pulls.
ms["cusip8"] = ms["CUSIP"].str[:8]
hc = hdr.dropna(subset=["cusip8"])
hc = hc[~hc["cusip8"].duplicated(keep=False)]                                 # drop reused CUSIPs
m_cu = ms.dropna(subset=["cusip8"]).merge(hc[["crsp_fundno", "cusip8"]], on="cusip8", how="inner")
m_cu["method"] = "cusip8"

# (2) ticker backup for share classes not matched by cusip8 (reused tickers
# dropped on BOTH sides)
done = set(m_cu["SecId"])
ht = hdr.dropna(subset=["ticker"]); ht = ht[~ht["ticker"].duplicated(keep=False)]   # drop reused tickers
rem = ms[~ms["SecId"].isin(done) & ms["Ticker"].notna()]
rem = rem[~rem["Ticker"].duplicated(keep=False)]
m_tk = rem.merge(ht[["crsp_fundno", "ticker"]].rename(columns={"ticker": "Ticker"}), on="Ticker", how="inner")
m_tk["method"] = "ticker"

xw = pd.concat([m_cu, m_tk], ignore_index=True).drop_duplicates("SecId")
xw = xw.merge(ml1, on="crsp_fundno", how="left")                            # + wficn

tot = len(ms)
print(f"\nmatched SC: {len(xw):,} / {tot:,} ({len(xw)/tot:.0%}); of matched have wficn: {xw['wficn'].notna().mean():.0%}")
ms_wficn = set(xw["wficn"].dropna())
s12 = ml2[ml2["wficn"].isin(ms_wficn)]
print(f"s12 fundno reachable from Morningstar: {s12['fundno'].nunique():,} / {ml2['fundno'].nunique():,}")
xw.to_parquet(OUT, index=False)
print(f"saved crosswalk -> {OUT} ({len(xw):,} rows)")
