"""Stage b01: quarterly CUSIP -> permno crosswalk (Sammon-Shim 3_merge_s12_crsp).

Primary match on historical ncusip, header cusip as backup. One row per
(yq, cusip8) -> permno, valid at quarter-end. Built from CRSP stocknames
(which carries ncusip/cusip validity ranges) intersected with the msf calendar.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

# ---- stocknames: permno with ncusip/cusip valid between namedt and nameenddt ----
sn = B.load_glob("crsp_stock", "stocknames.parquet",
                 columns=["permno", "namedt", "nameenddt", "ncusip", "cusip", "shrcd", "exchcd"])
sn["namedt"] = pd.to_datetime(sn["namedt"])
sn["nameenddt"] = pd.to_datetime(sn["nameenddt"])

# Quarter-end calendar actually populated in msf (1978Q1..2024Q4)
msf_dates = B.load_glob("crsp_stock", "msf/*.parquet", columns=["date"])
qends = (pd.to_datetime(msf_dates["date"]).dt.to_period("Q").dt.end_time
         .dt.normalize().drop_duplicates().sort_values())
qtab = pd.DataFrame({"qend": qends})
qtab["yq"] = B.to_q(qtab["qend"])

# Cross stocknames spans with quarter-ends they cover (interval join via merge_asof
# would miss multi-quarter spans, so do an explicit range expand per quarter-end).
sn = sn.sort_values("namedt").reset_index(drop=True)
rows = []
for qe, yq in qtab[["qend", "yq"]].itertuples(index=False):
    m = sn[(sn["namedt"] <= qe) & (sn["nameenddt"] >= qe)]
    if len(m):
        sub = m[["permno", "ncusip", "cusip", "shrcd", "exchcd"]].copy()
        sub["yq"] = yq
        rows.append(sub)
xwalk = pd.concat(rows, ignore_index=True)


def norm8(s):
    s = s.astype("string").str.strip().str.upper()
    return s.str[:8].where(s.str.len() >= 8, pd.NA)


# c1: (yq, ncusip8) -> permno  (primary)
c1 = xwalk.dropna(subset=["ncusip"]).copy()
c1["cusip8"] = norm8(c1["ncusip"])
c1 = (c1.dropna(subset=["cusip8"])
        .drop_duplicates(["yq", "cusip8"])[["yq", "cusip8", "permno", "shrcd", "exchcd"]]
        .rename(columns={"permno": "permno_nc"}))

# c2: (yq, cusip8) -> permno  (backup, header cusip). Carries shrcd/exchcd so a
# backup-only match survives the common-equity screen in b02 (without them every
# backup match had missing shrcd and died at the share-code filter).
c2 = xwalk.dropna(subset=["cusip"]).copy()
c2["cusip8"] = norm8(c2["cusip"])
c2 = (c2.dropna(subset=["cusip8"])
        .drop_duplicates(["yq", "cusip8"])[["yq", "cusip8", "permno", "shrcd", "exchcd"]]
        .rename(columns={"permno": "permno_hc", "shrcd": "shrcd_hc", "exchcd": "exchcd_hc"}))

B.save(c1, "xwalk_ncusip")
B.save(c2, "xwalk_cusip")
print(f"  quarter-ends covered: {qtab.yq.min()}..{qtab.yq.max()} "
      f"({B.q_label(qtab.yq.min())}..{B.q_label(qtab.yq.max())})")
print(f"  c1 (ncusip) rows: {len(c1):,}   c2 (cusip) rows: {len(c2):,}")
