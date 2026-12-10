"""Manager x fund x quarter panel: attach to each fund-quarter in the belief
universe the individual manager(s) active that quarter, by date-filtering the
Morningstar tenure spells, keyed to the Thomson s12 fundno (the holdings key).
Team placeholders are dropped (individual-manager analysis).

Inputs: manager/manager_spells.parquet (m02); mflinks/mflink2.parquet
(wficn -> s12 fundno); build/active_panel.parquet (the belief fund-quarters).

Output: manager/manager_fund_quarter.parquet
  fundno, yq, manager, wficn, mgr_start_yq, n_holdings, has_passive

Francesco Nicolai & Simona Risteska
"""
import pandas as pd
import build_io as B

D = str(B.DATA)
NOW_YQ = 2026 * 4 + 1
TEAM = {"Management Team", "Team Managed", "Multiple Managers", "Multiple",
        "Team", "Et al", "et al", "Management team"}

def to_yq(d):
    d = pd.to_datetime(d, errors="coerce")
    return (d.dt.year * 4 + (d.dt.month - 1) // 3).astype("Int64")

sp = pd.read_parquet(D + "/manager/manager_spells.parquet", columns=["manager", "wficn", "start", "end"])
sp = sp[sp["wficn"].notna() & ~sp["manager"].isin(TEAM)].copy()
sp["start_yq"] = to_yq(sp["start"])
sp["end_yq"] = to_yq(sp["end"]).fillna(NOW_YQ).astype("Int64")
sp = sp.dropna(subset=["start_yq"])

# wficn -> s12 fundno with fdate VALIDITY: Thomson recycles fundnos, so a link
# is applied only to quarters within its observed fdate range (padded one year
# each side), not to every quarter the wficn ever existed.
ml2 = (pd.read_parquet(D + "/mflinks/mflink2.parquet", columns=["wficn", "fundno", "fdate"])
         .dropna(subset=["wficn", "fundno"]))
ml2["fyq"] = to_yq(ml2["fdate"])
PAD = 4
lk = (ml2.groupby(["wficn", "fundno"], as_index=False)
         .agg(link_lo=("fyq", "min"), link_hi=("fyq", "max")))
lk["link_lo"] = lk["link_lo"] - PAD
lk["link_hi"] = lk["link_hi"] + PAD
spf = sp.merge(lk, on="wficn", how="inner")              # (manager, wficn, fundno, spell + link windows)
print(f"spells (indiv mgrs, w/ fundno): {len(spf):,} | managers {spf.manager.nunique():,} | funds {spf.fundno.nunique():,}")

fq = (pd.read_parquet(D + "/build/active_panel.parquet", columns=["fundno", "yq", "n_holdings", "has_passive"])
        .drop_duplicates(["fundno", "yq"]))
fq["fundno"] = pd.to_numeric(fq["fundno"], errors="coerce")

p = fq.merge(spf[["fundno", "manager", "wficn", "start_yq", "end_yq", "link_lo", "link_hi"]],
             on="fundno", how="inner")
p = p[(p["yq"] >= p["start_yq"]) & (p["yq"] <= p["end_yq"])
      & (p["yq"] >= p["link_lo"]) & (p["yq"] <= p["link_hi"])].copy()
p = p.rename(columns={"start_yq": "mgr_start_yq"})
p = (p.sort_values(["fundno", "yq", "manager", "mgr_start_yq"])   # earliest spell wins, deterministically
       [["fundno", "yq", "manager", "wficn", "mgr_start_yq", "n_holdings", "has_passive"]]
       .drop_duplicates(["fundno", "yq", "manager"]))

fqm = p.groupby(["fundno", "yq"]).size()
print(f"\nmanager x fund x quarter: {len(p):,} rows | managers {p.manager.nunique():,} | "
      f"fund-quarters {fqm.size:,} | mean {fqm.mean():.2f} mgrs/fund-qtr | solo {(fqm==1).mean():.0%}")
p.to_parquet(D + "/manager/manager_fund_quarter.parquet", index=False)
print("saved manager_fund_quarter")
