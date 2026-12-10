"""Stage b03: holding spells + holding-period age on the weight panel, and a
quarterly stock-return / market-cap series. These feed the learning-shape check.

Stock returns are DELISTING-ADJUSTED: the CRSP delisting return is compounded
into the delisting month (and used alone when the monthly return is missing).

A 'spell' = a contiguous run of the fund's reports in which it holds the stock.
Following the reporting-gap rule in the data appendix, a position that
disappears for exactly ONE of the fund's reports and reappears with an
unchanged split-adjusted share count is treated as a reporting gap, not a sale
and a rebuy: the spell continues (the row is flagged bridge_prev for b04).
Any other hole starts a new spell. holding_age = 1,2,3,... counts the fund's
observed reports within a spell.

The market benchmark weight (mktwt) is computed within the CRSP COMMON-STOCK
universe (share codes 10/11, from the stocknames history), matching the w^mkt
of the inversion and the share-code screen applied to the fund books.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

# ----------------------------------------------------------------------------- #
# quarterly stock returns + market cap from monthly msf (delisting-adjusted)
# ----------------------------------------------------------------------------- #
msf = B.load_glob("crsp_stock", "msf/*.parquet",
                  columns=["permno", "date", "ret", "prc", "shrout"])
msf["date"] = pd.to_datetime(msf["date"])
msf["yq"] = B.to_q(msf["date"])
msf["ret"] = pd.to_numeric(msf["ret"], errors="coerce")

# delisting returns: compound into the delisting month; use alone if ret missing
dl = B.load_glob("crsp_stock", "msedelist.parquet", columns=["permno", "dlstdt", "dlret"])
dl["dlstdt"] = pd.to_datetime(dl["dlstdt"])
dl["mkey"] = dl["dlstdt"].dt.year * 12 + dl["dlstdt"].dt.month
dl = (dl.dropna(subset=["dlret"]).sort_values(["permno", "dlstdt"])
        .drop_duplicates(["permno", "mkey"], keep="last")[["permno", "mkey", "dlret"]])
msf["mkey"] = msf["date"].dt.year * 12 + msf["date"].dt.month
msf = msf.merge(dl, on=["permno", "mkey"], how="left")
has_dl = msf["dlret"].notna()
msf.loc[has_dl, "ret"] = np.where(msf.loc[has_dl, "ret"].notna(),
                                  (1 + msf.loc[has_dl, "ret"]) * (1 + msf.loc[has_dl, "dlret"]) - 1,
                                  msf.loc[has_dl, "dlret"])
print(f"delisting returns applied      : {int(has_dl.sum()):,} stock-months")

msf["lgr"] = np.log1p(msf["ret"])
msf = msf.sort_values(["permno", "date"])                  # deterministic 'last' aggregation
q = (msf.groupby(["permno", "yq"])
        .agg(qlgr=("lgr", "sum"), nmo=("lgr", "count"),
             prc=("prc", "last"), shrout=("shrout", "last"),
             date=("date", "last"))
        .reset_index())
q["qret"] = np.expm1(q["qlgr"])
q.loc[q["nmo"] < 1, "qret"] = np.nan                       # all-missing quarter -> NA, not 0%
q["mktcap"] = q["prc"].abs() * q["shrout"]                 # $thousands
q["logme"] = np.log(q["mktcap"].where(q["mktcap"] > 0))

# common-stock flag at quarter-end from the stocknames history (shrcd 10/11)
sn = B.load_glob("crsp_stock", "stocknames.parquet",
                 columns=["permno", "namedt", "nameenddt", "shrcd"])
sn["namedt"] = pd.to_datetime(sn["namedt"]); sn["nameenddt"] = pd.to_datetime(sn["nameenddt"])
qq = q[["permno", "yq", "date"]].merge(sn, on="permno", how="left")
okw = ((qq["date"] >= qq["namedt"]) & (qq["date"] <= qq["nameenddt"])).fillna(False)
qq.loc[~okw, "shrcd"] = np.nan
qq["okw"] = okw
qq = (qq.sort_values(["permno", "yq", "okw"]).drop_duplicates(["permno", "yq"], keep="last")
        [["permno", "yq", "shrcd"]])
q = q.merge(qq, on=["permno", "yq"], how="left")
# market value weight (benchmark b_i,t) within the CRSP COMMON-STOCK universe/qtr
q["mcap_common"] = q["mktcap"].where(q["shrcd"].isin([10, 11]))
q["mktwt"] = q["mcap_common"] / q.groupby("yq")["mcap_common"].transform("sum")
B.save(q[["permno", "yq", "qret", "mktcap", "logme", "mktwt"]], "stock_qret")

# ----------------------------------------------------------------------------- #
# spells + holding age, measured in the FUND'S OWN reporting periods
# (funds report quarterly or semi-annually; age must count reports, not calendar
#  quarters, else semi-annual funds get shattered into singleton spells).
# ----------------------------------------------------------------------------- #
h = pd.read_parquet(B.BUILD / "holdings_weights.parquet")

# fund reporting calendar: index each fund's report quarters 0,1,2,...
rep = (h[["fundno", "yq"]].drop_duplicates().sort_values(["fundno", "yq"]))
rep["ridx"] = rep.groupby("fundno").cumcount()
# typical reporting gap (quarters) per fund, to convert report-age <-> calendar
rep["repgap"] = rep.groupby("fundno")["yq"].diff()
h = h.merge(rep, on=["fundno", "yq"], how="left")

# spells in report-index space. A one-report hole with an unchanged
# split-adjusted share count is a REPORTING GAP (same spell, flagged); any other
# hole starts a new spell.
h = h.sort_values(["fundno", "permno", "ridx"]).reset_index(drop=True)
grp = h.groupby(["fundno", "permno"], sort=False)
prev_ridx = grp["ridx"].shift()
prev_adj = grp["adjshares"].shift()
gap = h["ridx"] - prev_ridx
same_shares = ((h["adjshares"] - prev_adj).abs()
               <= 1e-6 * prev_adj.abs().clip(lower=1e-12)).fillna(False)
bridge = (gap == 2) & same_shares
new_spell = prev_ridx.isna() | (gap > 2) | ((gap == 2) & ~same_shares)
h["spell_id"] = new_spell.cumsum().astype("int64")
h["bridge_prev"] = bridge.fillna(False)                    # previous appearance 2 reports back
h["holding_age"] = h.groupby("spell_id", sort=False).cumcount() + 1   # in observed reports
h["spell_start_yq"] = h.groupby("spell_id", sort=False)["yq"].transform("first")
h["spell_len"] = h.groupby("spell_id", sort=False)["yq"].transform("size")

B.save(h, "holdings_panel")

modgap = rep.groupby("fundno")["repgap"].median()
print("\n--- b03 diagnostics ---")
print(f"stock-quarters in qret       : {len(q):,}")
print(f"holdings rows                : {len(h):,}")
print(f"funds reporting ~quarterly   : {(modgap==1).mean():.2f}  "
      f"~semiannually: {(modgap==2).mean():.2f}")
print(f"distinct spells              : {h['spell_id'].nunique():,}")
print(f"bridged reporting gaps       : {int(h['bridge_prev'].sum()):,} rows")
print(f"median spell length (reports): {h.groupby('spell_id').size().median():.0f}")
print(f"mean holding age (reports)   : {h['holding_age'].mean():.1f}")
print(f"share of rows with age>=8    : {(h['holding_age']>=8).mean():.3f}")
