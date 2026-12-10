"""Managers' tenure spells and careers, from Morningstar Manager History (dated
spells) keyed to wficn via the m01 crosswalk so they attach to the holdings panel.

Inputs: manager/xwalk_ms_crsp.parquet (m01); the Morningstar export (Manager
History field); crsp_mf/fund_hdr.parquet (CRSP current manager, corroboration).

Outputs (manager/):
  manager_spells.parquet  -- one row per (manager, fund) tenure spell
  manager_careers.parquet -- one row per manager: funds, span, total tenure

Francesco Nicolai & Simona Risteska
"""
import re
import pandas as pd
import build_io as B

D = str(B.DATA)
MS = D + "/morningstar/morningstar_funds.parquet"
SNAPSHOT = pd.Timestamp("2026-06-29")                    # Morningstar export date (open spells end here)

xw = pd.read_parquet(D + "/manager/xwalk_ms_crsp.parquet", columns=["FundId", "crsp_fundno", "wficn"])
# FundId -> modal wficn (resolves funds mapping to >1 wficn)
f2w = (xw.dropna(subset=["wficn"]).groupby("FundId")["wficn"]
         .agg(lambda s: s.value_counts().index[0]).rename("wficn").reset_index())

ms = pd.read_parquet(MS, columns=["FundId", "Name", "Manager History"]).dropna(subset=["Manager History"])
ms = ms.drop_duplicates("FundId")                        # history is fund-level

# parse "[YYYY-MM-DD -- YYYY-MM-DD] Name;..." (open end = still active)
PAT = re.compile(r"\[(\d{4}-\d{2}-\d{2})\s*--\s*(\d{4}-\d{2}-\d{2})?\s*\]\s*([^;\[]+)")
rows = []
for fid, hist in zip(ms["FundId"], ms["Manager History"]):
    for s, e, nm in PAT.findall(hist):
        nm = nm.strip().strip(";").strip()
        if nm:
            rows.append((fid, nm, s, e if e else None))
sp = pd.DataFrame(rows, columns=["FundId", "manager", "start", "end"])
sp["start"] = pd.to_datetime(sp["start"], errors="coerce")
sp["end"] = pd.to_datetime(sp["end"], errors="coerce")
sp = sp.merge(f2w, on="FundId", how="left")
print(f"parsed spells {len(sp):,} | managers {sp.manager.nunique():,} | with wficn {sp.wficn.notna().mean():.0%}")

sp["end_eff"] = sp["end"].fillna(SNAPSHOT)
sp["tenure_yrs"] = (sp["end_eff"] - sp["start"]).dt.days / 365.25
car = (sp.groupby("manager")
         .agg(n_funds=("FundId", "nunique"), n_spells=("FundId", "size"),
              first_start=("start", "min"), last_end=("end_eff", "max"),
              total_tenure_yrs=("tenure_yrs", "sum"),
              still_active=("end", lambda s: s.isna().any()))
         .reset_index())
car["career_span_yrs"] = (car["last_end"] - car["first_start"]).dt.days / 365.25

sp.to_parquet(D + "/manager/manager_spells.parquet", index=False)
car.to_parquet(D + "/manager/manager_careers.parquet", index=False)
print(f"saved manager_spells ({len(sp):,}) + manager_careers ({len(car):,})")
