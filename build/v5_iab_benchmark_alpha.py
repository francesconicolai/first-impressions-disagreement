"""v5_iab_benchmark_alpha.py -- inputs for Internet Appendix tab:rb_universe
(Panels A-B), used by replication/R/v5_iab_rb_universe.R.

Port (2026-09-25, V_Revision_5 replication sync) of
Paper/V_Revision_5/revision_notes/20260923_benchmark_lookback/build_benchmark_alpha.py;
only the input root (MF_DATA_ROOT) and the output folder (derived/v5_iab_rbu) differ.
Original description follows.

Fund-specific benchmark inversion and zero-position lookback inputs.

1. Each Thomson fund is assigned the US-equity index named as the primary
   prospectus benchmark of its Morningstar share classes (modal across classes);
   where none is a US-equity index, the Morningstar category is mapped to the
   corresponding Russell/S&P index; otherwise the benchmark stays the CRSP market.
   Morningstar fields are a current snapshot, so the assignment is time-invariant.
2. Each index is replicated every quarter from CRSP common stocks: S&P 500 from
   its dated constituent list; Russell indexes by market-capitalization rank (1000,
   2000, midcap 201-1000, 2500 = 501-3000, top 200, 3000); S&P 400 and 600 by rank
   among non-S&P 500 stocks (1-400, 401-1000); growth and value halves split the
   index at half of its capitalization by book-to-market (value = high B/M).
   Weights are capitalization weights within the index.
3. Perceived alpha is re-inverted relative to the fund's benchmark B (van
   Binsbergen, Brandt and Koijen, 2008):
       alpha_i = beta_i . Sf (beta_fund - beta_B) + ivar_i (w_i - b_Bi),
   with the f02/f03 conventions (betas capped at +-4, ivar at [1e-4, 0.25],
   beta_B = weight-average beta over constituents with betas).
   Check: assigning every fund the market reproduces the stored alpha.
4. For every zero position, the number of quarters since the fund last held the
   stock (lookback test), and zero rows last held 12-20 quarters earlier (L = 20),
   inverted relative to the market exactly as in f03.
Outputs (in derived/v5_iab_rbu/): alpha_bench_A.parquet, data/fund_benchmark.parquet,
data/zero_gap_A.parquet, data/zeros_L20_extra.parquet, build_benchmark_alpha.log.
"""
import re, sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

import os
D = os.environ.get("MF_DATA_ROOT", "").strip()
if not D:
    raise RuntimeError("MF_DATA_ROOT is not set. Set MF_DATA_ROOT to your local data directory.")
B = D + "/build"
OUT = D + "/derived/v5_iab_rbu"
os.makedirs(OUT, exist_ok=True)
FACT = ["mktrf", "smb", "hml", "umd"]; BC = ["b_" + f for f in FACT]

# ------------------------------------------------ 1. fund -> benchmark code ----
def code_from_name(s):
    if s is None or not isinstance(s, str): return None
    t = s.lower()
    gv = "G" if "growth" in t else ("V" if "value" in t else "")
    if "s&p 500" in t or "s&p500" in t: return "SP500" + gv
    if "russell top 200" in t: return "RT200" + gv
    if "russell 1000" in t: return "R1" + gv
    if "russell 2000" in t: return "R2" + gv
    if "russell 2500" in t: return "R25" + gv
    if "russell mid" in t: return "RM" + gv
    if "russell 3000" in t: return "R3" + gv
    if "midcap 400" in t or "mid cap 400" in t: return "SP400" + gv
    if "smallcap 600" in t or "small cap 600" in t: return "SP600" + gv
    if any(k in t for k in ["wilshire 5000", "total stock market", "crsp us total", "msci usa imi", "s&p composite 1500", "s&p total market"]): return "MKT"
    return None

def code_from_category(c):
    if not isinstance(c, str): return None
    t = c.lower()
    m = {"large growth": "R1G", "large value": "R1V", "large blend": "SP500",
         "mid-cap growth": "RMG", "mid-cap value": "RMV", "mid-cap blend": "RM",
         "small growth": "R2G", "small value": "R2V", "small blend": "R2"}
    for k, v in m.items():
        if t.endswith(k) or t == "us fund " + k: return v
    return None

ms = pd.read_parquet(D + "/morningstar/morningstar_funds.parquet", columns=["SecId", "Primary Prospectus Benchmark", "Morningstar Category"])
xw = pd.read_parquet(D + "/manager/xwalk_ms_crsp.parquet", columns=["SecId", "wficn"]).dropna()
l2 = pd.read_parquet(D + "/mflinks/mflink2.parquet", columns=["wficn", "fundno"]).dropna().drop_duplicates()
ms["code_p"] = ms["Primary Prospectus Benchmark"].map(code_from_name)
ms["code_c"] = ms["Morningstar Category"].map(code_from_category)
m = ms.merge(xw, on="SecId").merge(l2, on="wficn")
m["fundno"] = m["fundno"].astype("int64")
def modal(s):
    s = s.dropna()
    return s.value_counts().index[0] if len(s) else None
fb = m.groupby("fundno").agg(code_p=("code_p", modal), code_c=("code_c", modal)).reset_index()
fb["code"] = fb["code_p"].fillna(fb["code_c"])
fb["source"] = np.where(fb["code_p"].notna(), "prospectus", np.where(fb["code_c"].notna(), "category", "market"))
fb["code"] = fb["code"].fillna("MKT")
fb.to_parquet(OUT + "/fund_benchmark.parquet", index=False)
print("Thomson funds linked to Morningstar:", len(fb)); print(fb["source"].value_counts().to_string()); print(fb["code"].value_counts().head(25).to_string())
CODES = sorted(set(fb["code"]) | {"MKT"})

# ------------------------------------------------ 2. index replication ---------
sq = pd.read_parquet(B + "/stock_qret.parquet", columns=["permno", "yq", "mktcap", "mktwt"])
sq = sq[(sq["mktwt"] > 0) & (sq["mktcap"] > 0)].copy()
cc = pd.read_parquet(B + "/comp_chars.parquet", columns=["permno", "yq", "be"])
sq = sq.merge(cc, on=["permno", "yq"], how="left")
sq["bm"] = np.where(sq["be"] > 0, sq["be"] / sq["mktcap"], np.nan)
sp = pd.read_parquet(B + "/sp500_list.parquet")
sp["s"] = pd.to_datetime(sp["start"]); sp["e"] = pd.to_datetime(sp["ending"])
def q_end(yq): y, q = divmod(int(yq), 4); return pd.Timestamp(year=y, month=3 * q + 3, day=1) + pd.offsets.MonthEnd(0)

def members(g):
    """g: one quarter of sq. Returns dict code -> Series(permno -> weight)."""
    g = g.sort_values("mktcap", ascending=False).reset_index(drop=True); g["r"] = np.arange(1, len(g) + 1)
    qe = q_end(g["yq"].iat[0])
    spm = set(sp.loc[(sp["s"] <= qe) & (sp["e"] >= qe), "permno"])
    g["sp"] = g["permno"].isin(spm)
    ns = g[~g["sp"]].copy(); ns["rn"] = np.arange(1, len(ns) + 1)
    base = {"MKT": g, "SP500": g[g["sp"]], "R1": g[g["r"] <= 1000], "R2": g[(g["r"] > 1000) & (g["r"] <= 3000)],
            "RM": g[(g["r"] > 200) & (g["r"] <= 1000)], "R25": g[(g["r"] > 500) & (g["r"] <= 3000)],
            "RT200": g[g["r"] <= 200], "R3": g[g["r"] <= 3000],
            "SP400": ns[ns["rn"] <= 400], "SP600": ns[(ns["rn"] > 400) & (ns["rn"] <= 1000)]}
    out = {}
    for k, x in base.items():
        out[k] = x
        y = x[x["bm"].notna()].sort_values("bm", ascending=False)
        cum = y["mktcap"].cumsum() / y["mktcap"].sum()
        out[k + "V"] = y[cum <= 0.5]; out[k + "G"] = y[cum > 0.5]
    res = {}
    for k in CODES:
        x = out[k]
        if k == "MKT": res[k] = x.set_index("permno")["mktwt"]
        else: res[k] = x.set_index("permno")["mktcap"] / x["mktcap"].sum()
    return res

betas = pd.read_parquet(B + "/factor_betas.parquet")
for c in BC: betas[c] = betas[c].clip(-4, 4)
betas["ivar"] = betas["ivar"].clip(1e-4, 0.25)
cov = pd.read_parquet(B + "/factor_cov.parquet")

# ------------------------------------------------ 3. re-inversion by quarter ---
ap = pq.ParquetFile(B + "/alpha_panel_A.parquet")
cols = ["fundno", "yq", "permno", "w", "alpha", "held", "n_holdings"]
A = pd.read_parquet(B + "/alpha_panel_A.parquet", columns=cols)
A["fundno"] = A["fundno"].astype("int64")
A = A.merge(fb[["fundno", "code"]], on="fundno", how="left"); A["code"] = A["code"].fillna("MKT")
print("alpha_panel_A rows:", len(A), "| share of rows with a non-market benchmark:", round((A["code"] != "MKT").mean(), 3))
# 2026-09-25: stages 3 and 4 are skipped when their output exists (restartable)
if not os.path.exists(OUT + "/alpha_bench_A.parquet"):
    outs, maxerr = [], 0.0
    for yq, g in A.groupby("yq", sort=True):
        sqq = sq[sq["yq"] == yq]
        if sqq.empty: continue
        W = members(sqq)
        bq = betas[betas["yq"] == yq].set_index("permno")
        sf = cov[cov["yq"] == yq]
        if sf.empty: continue
        S = sf[[f"sf_{i}{j}" for i in range(4) for j in range(4)]].to_numpy().reshape(4, 4)
        betaB = {}
        for k, wk in W.items():
            j = wk.to_frame("w").join(bq[BC], how="inner")
            betaB[k] = (j[BC].to_numpy() * j[["w"]].to_numpy()).sum(0) / j["w"].sum()
        g = g.join(bq[BC + ["ivar"]], on="permno", how="inner")
        h = g[g["held"]]
        bf = (h[BC].to_numpy() * h[["w"]].to_numpy())
        bf = pd.DataFrame(bf, columns=BC).assign(fundno=h["fundno"].to_numpy()).groupby("fundno")[BC].sum()
        fc = g[["fundno", "code"]].drop_duplicates().set_index("fundno")["code"]
        bf = bf.join(fc)
        aB = bf[BC].to_numpy() - np.vstack([betaB[k] for k in bf["code"]])
        aM = bf[BC].to_numpy() - betaB["MKT"]
        sfaB = pd.DataFrame(aB @ S.T, index=bf.index, columns=[f"s{i}" for i in range(4)])
        sfaM = pd.DataFrame(aM @ S.T, index=bf.index, columns=[f"m{i}" for i in range(4)])
        g = g.join(sfaB, on="fundno").join(sfaM, on="fundno")
        bw = np.zeros(len(g))
        for k in g["code"].unique():
            sel = (g["code"] == k).to_numpy()
            bw[sel] = g.loc[sel, "permno"].map(W[k]).fillna(0.0).to_numpy()
        mw = g["permno"].map(W["MKT"]).fillna(0.0).to_numpy()
        B_ = g[BC].to_numpy()
        g["alpha_bench"] = (B_ * g[[f"s{i}" for i in range(4)]].to_numpy()).sum(1) + g["ivar"].to_numpy() * (g["w"].to_numpy() - bw)
        alpha_mkt = (B_ * g[[f"m{i}" for i in range(4)]].to_numpy()).sum(1) + g["ivar"].to_numpy() * (g["w"].to_numpy() - mw)
        ok = np.isfinite(alpha_mkt) & np.isfinite(g["alpha"].to_numpy())
        maxerr = max(maxerr, float(np.nanmax(np.abs(alpha_mkt[ok] - g["alpha"].to_numpy()[ok]))) if ok.any() else 0.0)
        g["bw"] = bw
        outs.append(g[["fundno", "yq", "permno", "alpha_bench", "bw", "code"]])
    R = pd.concat(outs, ignore_index=True)
    print(f"reproduction of stored alpha with the market benchmark: max abs error {maxerr:.2e}")
    Rm = R.merge(A[["fundno", "yq", "permno", "alpha"]], on=["fundno", "yq", "permno"])
    nm = Rm["code"] != "MKT"
    print("corr(alpha_bench, alpha) all rows %.3f | non-market funds %.3f | rows %d" % (Rm["alpha_bench"].corr(Rm["alpha"]), Rm.loc[nm, "alpha_bench"].corr(Rm.loc[nm, "alpha"]), len(R)))
    R.to_parquet(OUT + "/alpha_bench_A.parquet", index=False)
    del R, Rm, outs

# ------------------------------------------------ 4. zero-position gaps --------
if not os.path.exists(OUT + "/zero_gap_A.parquet"):
    hp = pd.read_parquet(B + "/holdings_panel.parquet", columns=["fundno", "yq", "permno"])
    hp["fundno"] = hp["fundno"].astype("int64"); hp = hp.drop_duplicates()
    Z = A.loc[~A["held"], ["fundno", "yq", "permno"]].copy()
    hp = hp.sort_values("yq"); Z = Z.sort_values("yq")
    Z["qq"] = Z["yq"] - 1
    hp2 = hp.rename(columns={"yq": "last_held"}); hp2["qq"] = hp2["last_held"]
    Zg = pd.merge_asof(Z.sort_values("qq"), hp2.sort_values("qq")[["fundno", "permno", "qq", "last_held"]], on="qq", by=["fundno", "permno"], direction="backward")
    Zg["gap"] = Zg["yq"] - Zg["last_held"]
    print("zero rows:", len(Zg), "| gap quantiles:", Zg["gap"].quantile([.1, .25, .5, .75, .9]).to_dict(), "| max", Zg["gap"].max())
    Zg[["fundno", "yq", "permno", "gap"]].to_parquet(OUT + "/zero_gap_A.parquet", index=False)
    del hp, hp2, Z, Zg

# ------------------------------------------------ 5. L = 20 extra zero rows ----
held = A.loc[A["held"], ["fundno", "yq", "permno"]]
nh = A[["fundno", "yq", "n_holdings"]].drop_duplicates()
cal = A[["fundno", "yq"]].drop_duplicates()
# 2026-09-25: the union of the shifted copies is restricted to fund reports at t
# copy by copy and de-duplicated incrementally (the same row set as concatenating
# all nine copies, de-duplicating, then merging with the calendar, in less memory)
ext = None
for k in range(12, 21):
    x = held.copy(); x["yq"] = x["yq"] + k
    x = x.merge(cal, on=["fundno", "yq"])                       # fund reports at t
    ext = x if ext is None else pd.concat([ext, x]).drop_duplicates()
    del x
ext = ext.drop_duplicates()
cur = A[["fundno", "yq", "permno"]].drop_duplicates()
ext = ext.merge(cur, on=["fundno", "yq", "permno"], how="left", indicator=True)
ext = ext[ext["_merge"] == "left_only"].drop(columns="_merge")   # not held and not already an A zero
ext = ext.merge(nh, on=["fundno", "yq"])
sfa = pd.read_parquet(B + "/fund_sfa.parquet"); sfa["fundno"] = sfa["fundno"].astype("int64")
ext = ext.merge(sfa, on=["fundno", "yq"]).merge(betas, on=["permno", "yq"])
mw = sq[["permno", "yq", "mktwt"]]
ext = ext.merge(mw, on=["permno", "yq"], how="left"); ext["mktwt"] = ext["mktwt"].fillna(0.0)
scols = [c for c in sfa.columns if c not in ("fundno", "yq")]
print("fund_sfa columns:", scols)
ext["alpha_fac"] = sum(ext[BC[i]] * ext[scols[i]] for i in range(4))
ext["alpha_idio"] = ext["ivar"] * (0.0 - ext["mktwt"])
ext["alpha"] = ext["alpha_fac"] + ext["alpha_idio"]
ext["held"] = False; ext["w"] = 0.0
print("L=20 extra zero rows:", len(ext))
ext[["fundno", "yq", "permno", "w", "alpha", "alpha_fac", "alpha_idio", "ivar", "n_holdings", "held"]].to_parquet(OUT + "/zeros_L20_extra.parquet", index=False)
print("done")
