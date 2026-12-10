"""Stage b02: Thomson s12 holdings -> clean equity-book portfolio weights.

Memory-safe two-pass, year-chunked build (raw s12 is ~170M rows once SEC N-PORT
monthly snapshots inflate 2018+; we keep ONE report per fund-quarter).

Correctness steps distilled from Sammon-Shim:
  (1) each report is dated by its RDATE quarter (the holdings snapshot); vintages
      filed more than RDATE_FDATE_MAXGAP months after the snapshot are dropped;
      STALE re-files (rdate not advancing) are dropped so weight CHANGES reflect
      real decisions; keeping one vintage per (fund,quarter) also collapses the
      N-PORT monthly duplicates.
  (2) link CUSIP->permno: historical ncusip primary, header cusip backup (b01),
      both carrying share/exchange codes.
  (3) quarter-end CRSP price merge, contemporaneous with the rdate quarter, so
      dollar held = raw shares x same-quarter price (no split mismatch);
      split-adjusted shares (adjshares) are kept for the reporting-gap rule in b03.
  (4) aggregate duplicate positions.
  (5) weight w = shares*|prc| / sum over the fund's common-equity book.
Output: build/holdings_weights.parquet.

Francesco Nicolai & Simona Risteska
"""
import os
import glob
import numpy as np
import pandas as pd
import build_io as B


def yr(f):
    return int(os.path.basename(f).split("_")[-1].split(".")[0])

EQUITY_SHRCD = {10, 11}
RDATE_FDATE_MAXGAP = 3   # keep vintages filed within 3 months of the holdings snapshot
YEAR_MAX = 2024          # last year with full CRSP coverage (msf/factors end 2024)
MATCH_MIN = 0.80         # Sammon-style fund-quarter match-quality filter: keep only
#                          fund-quarters where >=80% of reported $ is US-CRSP common
#                          equity -> selects domestic-equity funds (post-N-PORT s12
#                          carries foreign names that legitimately do not match CRSP).
S12_COLS = ["fundno", "fdate", "rdate", "cusip", "shares", "prc"]

# read one extra FDATE year: under rdate dating, 2024Q4 reports first filed in
# Jan-Mar 2025 live in s12_2025 but belong to the (in-sample) 2024Q4
files = [f for f in sorted(glob.glob(str(B.DATA / "tr_s12" / "holdings" / "s12_*.parquet")))
         if yr(f) <= YEAR_MAX + 1]
print(f"s12 year files: {len(files)}  ({yr(files[0])}..{yr(files[-1])})")

# --------------------------------------------------------------------------- #
# PASS 1: fund-quarter true-quarter + stale flag (narrow read, distinct only)
# --------------------------------------------------------------------------- #
fq = pd.concat([pd.read_parquet(f, columns=["fundno", "fdate", "rdate"]).drop_duplicates()
                for f in files], ignore_index=True).drop_duplicates()
fq["fdate"] = pd.to_datetime(fq["fdate"]); fq["rdate"] = pd.to_datetime(fq["rdate"])
gap = (fq["fdate"].dt.year * 12 + fq["fdate"].dt.month) - (fq["rdate"].dt.year * 12 + fq["rdate"].dt.month)
# Date every report by its RDATE quarter (the holdings snapshot date), keeping
# vintages filed within RDATE_FDATE_MAXGAP months of the snapshot; later
# re-files are dropped as stale below, reports older than the window are dropped.
fq["trueyq"] = np.where((gap >= 0) & (gap <= RDATE_FDATE_MAXGAP), B.to_q(fq["rdate"]), np.nan)
fq = fq.dropna(subset=["trueyq"]); fq["trueyq"] = fq["trueyq"].astype(int)
fq = fq[fq["trueyq"] <= YEAR_MAX * 4 + 3]                 # analysis sample ends YEAR_MAX Q4
fq = fq.sort_values(["fundno", "trueyq", "fdate"])
fq["stale"] = (fq["rdate"] <= fq.groupby("fundno")["rdate"].shift()).fillna(False)
n_kept, n_stale = (~fq["stale"]).sum(), fq["stale"].sum()
fq_keep = (fq[~fq["stale"]].drop_duplicates(["fundno", "trueyq"], keep="last")
           [["fundno", "fdate", "rdate", "trueyq"]])
print(f"fund-quarters kept / stale: {n_kept:,} / {n_stale:,}")

# --------------------------------------------------------------------------- #
# crosswalk + quarter-end CRSP prices (loaded once)
# --------------------------------------------------------------------------- #
c1 = pd.read_parquet(B.BUILD / "xwalk_ncusip.parquet")
c2 = pd.read_parquet(B.BUILD / "xwalk_cusip.parquet")
msf = B.load_glob("crsp_stock", "msf/*.parquet",
                  columns=["permno", "date", "prc", "cfacshr", "cfacpr", "shrout", "ret"])
msf["yq"] = B.to_q(msf["date"])
msf = (msf.sort_values(["permno", "date"]).drop_duplicates(["permno", "yq"], keep="last")
          .rename(columns={"prc": "prc_crsp", "yq": "trueyq"})
          [["permno", "trueyq", "prc_crsp", "cfacshr", "cfacpr", "shrout", "ret"]])

# --------------------------------------------------------------------------- #
# PASS 2: process holdings year by year, accumulate equity-book weights
# --------------------------------------------------------------------------- #
def process_year(f):
    h = pd.read_parquet(f, columns=S12_COLS)
    h["fdate"] = pd.to_datetime(h["fdate"]); h["rdate"] = pd.to_datetime(h["rdate"])
    h = h.merge(fq_keep, on=["fundno", "fdate", "rdate"], how="inner")   # one report/fund-qtr
    if not len(h):
        return None
    # total reported $ per fund-quarter (ALL lines, s12 price) = match-quality denominator
    h["d_s12"] = (h["shares"] * h["prc"].abs()).fillna(0.0)
    tot = h.groupby(["fundno", "trueyq"])["d_s12"].sum().rename("tot_d").reset_index()
    # CUSIP -> permno (ncusip primary, header cusip backup)
    h["cusip8"] = h["cusip"].astype("string").str.strip().str.upper().str[:8]
    h = h.merge(c1.rename(columns={"yq": "trueyq"}), on=["trueyq", "cusip8"], how="left")
    h = h.merge(c2.rename(columns={"yq": "trueyq"}), on=["trueyq", "cusip8"], how="left")
    h["permno"] = h["permno_nc"].fillna(h["permno_hc"])
    h["shrcd"] = h["shrcd"].fillna(h["shrcd_hc"])       # backup-match share/exchange codes
    h["exchcd"] = h["exchcd"].fillna(h["exchcd_hc"])
    matched = h["permno"].notna().mean()
    h = h.dropna(subset=["permno"]); h["permno"] = h["permno"].astype(int)
    h = h.merge(msf, on=["permno", "trueyq"], how="left")
    h["price"] = h["prc_crsp"].abs()
    h["price"] = h["price"].where(h["price"].notna() & (h["price"] > 0), h["prc"].abs())
    h["adjshares"] = h["shares"] * h["cfacshr"]
    h = h.sort_values(["fundno", "trueyq", "permno", "cusip8"])   # deterministic 'first' aggregation
    h = (h.groupby(["fundno", "trueyq", "permno"], as_index=False)
           .agg(shares=("shares", "sum"), adjshares=("adjshares", "sum"),
                price=("price", "first"), shrcd=("shrcd", "first"),
                exchcd=("exchcd", "first"), shrout=("shrout", "first"), ret=("ret", "first"),
                d_s12=("d_s12", "sum")))
    h["dheld"] = h["shares"] * h["price"]
    eq = h[h["shrcd"].isin(EQUITY_SHRCD) & (h["dheld"] > 0)].copy()
    # Sammon-style fund-quarter match-quality filter: keep fund-quarters where matched
    # US-common-equity is >= MATCH_MIN of total reported $ (selects domestic-equity funds)
    mq = (eq.groupby(["fundno", "trueyq"])["d_s12"].sum().rename("eq_d").reset_index()
            .merge(tot, on=["fundno", "trueyq"]))
    mq["mq"] = mq["eq_d"] / mq["tot_d"].where(mq["tot_d"] > 0)
    eq = eq.merge(mq.loc[mq["mq"] >= MATCH_MIN, ["fundno", "trueyq"]], on=["fundno", "trueyq"], how="inner")
    if not len(eq):
        return None
    eq["w"] = eq["dheld"] / eq.groupby(["fundno", "trueyq"])["dheld"].transform("sum")
    eq["n_holdings"] = eq.groupby(["fundno", "trueyq"])["permno"].transform("size")
    return eq, matched


parts, mrates = [], []
for f in files:
    out = process_year(f)
    if out is None:
        continue
    eq, mr = out
    parts.append(eq); mrates.append(mr)
    print(f"  {yr(f)}: {len(eq):>9,} equity holdings  (match {mr:.2f})")

eq = pd.concat(parts, ignore_index=True).rename(columns={"trueyq": "yq"})
eq = eq.sort_values(["fundno", "yq", "w"], ascending=[True, True, False])
B.save(eq[["fundno", "yq", "permno", "shares", "adjshares", "price", "dheld",
           "w", "n_holdings", "shrcd", "exchcd", "shrout", "ret"]], "holdings_weights")

print("\n--- b02 diagnostics ---")
print(f"CUSIP->permno match rate (mean): {np.mean(mrates):.3f}")
print(f"equity-book holdings rows      : {len(eq):,}")
print(f"fund-quarters in panel         : {eq.groupby(['fundno','yq']).ngroups:,}")
print(f"yq coverage                    : {B.q_label(eq.yq.min())}..{B.q_label(eq.yq.max())}")
print(f"within-fund weight sum  mean   : {eq.groupby(['fundno','yq'])['w'].sum().mean():.4f}")
print(f"median holdings per fund-qtr   : {eq.groupby(['fundno','yq']).size().median():.0f}")
