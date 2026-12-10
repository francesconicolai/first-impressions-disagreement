"""v5_iab_risk_variants.py -- inputs for Internet Appendix tab:rb_universe
(Panel C), used by replication/R/v5_iab_rb_universe.R.

Port (2026-09-25, V_Revision_5 replication sync) of
Paper/V_Revision_5/revision_notes/20260923_risk_model/build_risk_variants.py;
only the input root (MF_DATA_ROOT), the output folder (derived/v5_iab_rbu) and the
source of the completed fund-manager rows (built here from the manager panel
instead of read from a revision-folder cache) differ.
Original description follows.

Risk-model variants for the inversion.

(a) Rolling windows of 36 and 120 months (baseline 60) for the FF4 betas,
    idiosyncratic variance, and factor covariance, with f01's conventions (min 24
    monthly observations, covariance-method betas, NaN-aware); the full f02/f03
    inversion is redone with each (fund exposure, market benchmark, caps). The
    60-month run must reproduce the stored alpha.
(b) Own-history risk: the stock's betas and idiosyncratic variance estimated only
    over the months since the fund's first purchase of the stock (fund level) or the
    manager's career-first purchase (manager level), through the belief quarter,
    with at least 12 monthly observations; the fund's factor exposure term keeps
    the baseline Sf a. alpha = beta_own . (Sf a) + ivar_own (w - mktwt).
Outputs in derived/v5_iab_rbu/: alpha_window_A.parquet (fundno, yq, permno, alpha_w36, alpha_w120),
alpha_own_fund_A.parquet, alpha_own_mgr_A.parquet.
"""
import numpy as np, pandas as pd, pyarrow.parquet as pq, glob

import os
D = os.environ.get("MF_DATA_ROOT", "").strip()
if not D:
    raise RuntimeError("MF_DATA_ROOT is not set. Set MF_DATA_ROOT to your local data directory.")
B = D + "/build"
OUT = D + "/derived/v5_iab_rbu"
os.makedirs(OUT, exist_ok=True)
FACT = ["mktrf", "smb", "hml", "umd"]; BC = ["b_" + f for f in FACT]; MINOBS = 24

ff = pd.read_parquet(D + "/ff/factors_monthly.parquet"); ff["date"] = pd.to_datetime(ff["date"])
ff["ym"] = ff["date"].dt.year * 12 + (ff["date"].dt.month - 1); ff = ff[["ym", "rf"] + FACT].dropna()
msf = pd.concat([pd.read_parquet(f, columns=["permno", "date", "ret"]) for f in glob.glob(D + "/crsp_stock/msf/*.parquet")])
msf["date"] = pd.to_datetime(msf["date"]); msf["ym"] = msf["date"].dt.year * 12 + (msf["date"].dt.month - 1)
msf["ret"] = pd.to_numeric(msf["ret"], errors="coerce")
msf = msf.merge(ff[["ym", "rf"]], on="ym"); msf["exc"] = msf["ret"] - msf["rf"]
msf = msf.dropna(subset=["exc"])[["permno", "ym", "exc"]]
ffi = ff.set_index("ym")
qends = sorted(ym for ym in msf["ym"].unique() if (ym % 12 + 1) in (3, 6, 9, 12)); qends = [ym for ym in qends if ym >= 1980 * 12 + 2]
CRSP_MIN = int(msf["ym"].min())

def f01(WIN):
    brows, crows = [], []
    for qe in qends:
        win = [m for m in range(max(qe - WIN + 1, CRSP_MIN), qe + 1) if m in ffi.index]
        if len(win) < MINOBS: continue
        F = ffi.loc[win, FACT].to_numpy(); Fc = F - F.mean(0); Sf = Fc.T @ Fc / (len(win) - 1); Si = np.linalg.inv(Sf)
        sub = msf[(msf["ym"] >= win[0]) & (msf["ym"] <= qe)]
        R = sub.pivot(index="ym", columns="permno", values="exc").reindex(win)
        pm = R.columns.to_numpy(); Rv = R.to_numpy(); mk = ~np.isnan(Rv); n = mk.sum(0).astype(float); k = n >= MINOBS
        Rv, mk, n, pm = Rv[:, k], mk[:, k], n[k], pm[k]; R0 = np.where(mk, Rv, 0.0); rb = R0.sum(0) / n
        cross = R0.T @ Fc - rb[:, None] * (mk.T @ Fc); beta = (cross / (n - 1)[:, None]) @ Si
        vr = (np.where(mk, Rv * Rv, 0.0).sum(0) - n * rb ** 2) / (n - 1)
        iv = np.clip(vr - np.einsum("ij,jk,ik->i", beta, Sf, beta), 1e-6, None)
        yq = (qe // 12) * 4 + (qe % 12 // 3)
        df = pd.DataFrame(beta, columns=BC); df.insert(0, "permno", pm); df.insert(1, "yq", yq); df["ivar"] = iv; brows.append(df)
        crows.append([yq] + Sf.flatten().tolist())
    return pd.concat(brows, ignore_index=True), pd.DataFrame(crows, columns=["yq"] + [f"sf_{i}{j}" for i in range(4) for j in range(4)])

mw = pd.read_parquet(B + "/stock_qret.parquet", columns=["permno", "yq", "mktwt"]); mw["mktwt"] = mw["mktwt"].fillna(0.0)
A = pd.read_parquet(B + "/alpha_panel_A.parquet", columns=["fundno", "yq", "permno", "w", "alpha", "held", "n_holdings"])
A["fundno"] = A["fundno"].astype("int64")

def invert(betas, cov):
    b = betas.copy()
    for c in BC: b[c] = b[c].clip(-4, 4)
    b["ivar"] = b["ivar"].clip(1e-4, 0.25)
    bench = b.merge(mw, on=["permno", "yq"], how="left").dropna(subset=["mktwt"])
    for c in BC: bench[c] = bench[c] * bench["mktwt"]
    bench = bench.groupby("yq").agg({**{c: "sum" for c in BC}, "mktwt": "sum"}).reset_index()
    for c in BC: bench[c] = bench[c] / bench["mktwt"]
    h = A[A["held"]].merge(b, on=["permno", "yq"])
    for c in BC: h[c] = h[c] * h["w"]
    bf = h.groupby(["fundno", "yq"])[BC].sum().reset_index().merge(bench[["yq"] + BC].rename(columns={c: c + "_b" for c in BC}), on="yq")
    for c in BC: bf["a_" + c] = bf[c] - bf[c + "_b"]
    bf = bf.merge(cov, on="yq"); av = bf[["a_" + c for c in BC]].to_numpy()
    for i in range(4): bf[f"s{i}"] = sum(bf[f"sf_{i}{j}"] * av[:, j] for j in range(4))
    x = A[["fundno", "yq", "permno", "w", "alpha"]].merge(b, on=["permno", "yq"], how="left").merge(bf[["fundno", "yq", "s0", "s1", "s2", "s3"]], on=["fundno", "yq"], how="left")
    x = x.merge(mw, on=["permno", "yq"], how="left"); x["mktwt"] = x["mktwt"].fillna(0.0)
    return sum(x[BC[i]] * x[f"s{i}"] for i in range(4)) + x["ivar"] * (x["w"] - x["mktwt"]), x

out = A[["fundno", "yq", "permno"]].copy()
# 2026-09-25: skipped when its output exists (restartable)
for W in ((36, 120) if not os.path.exists(OUT + "/alpha_window_A.parquet") else ()):  # W=60 reproduction verified in the first run (max abs error 0)
    bt, cv = f01(W); a, x = invert(bt, cv)
    assert (x[["fundno", "yq", "permno"]].to_numpy() == out[["fundno", "yq", "permno"]].to_numpy()).all()
    if W == 60:
        ok = np.isfinite(a) & np.isfinite(x["alpha"])
        print(f"W=60 reproduction: rows {ok.sum():,} of {len(a):,}, max abs error {np.abs(a[ok] - x['alpha'][ok]).max():.2e}", flush=True)
    else:
        out[f"alpha_w{W}"] = a.to_numpy()
        ok = np.isfinite(a) & np.isfinite(x["alpha"])
        print(f"W={W}: finite rows {np.isfinite(a).sum():,}; corr with baseline {np.corrcoef(a[ok], x['alpha'][ok])[0,1]:.3f}", flush=True)
    del bt, cv, a, x
if not os.path.exists(OUT + "/alpha_window_A.parquet"): out.to_parquet(OUT + "/alpha_window_A.parquet", index=False)
del out

# ---------------- (b) own-history risk ----------------
m = msf.merge(ff[["ym"] + FACT], on="ym").sort_values(["permno", "ym"]).reset_index(drop=True)
F = m[FACT].to_numpy(); r = m["exc"].to_numpy()
cols = {"n": np.ones(len(m)), "r": r, "rr": r * r}
for i in range(4):
    cols[f"F{i}"] = F[:, i]; cols[f"rF{i}"] = r * F[:, i]
    for j in range(i, 4): cols[f"FF{i}{j}"] = F[:, i] * F[:, j]
C = pd.DataFrame(cols); C["permno"] = m["permno"].to_numpy(); C["ym"] = m["ym"].to_numpy()
csum = C.groupby("permno")[list(cols)].cumsum(); csum["permno"] = C["permno"]; csum["ym"] = C["ym"]
KEYS = list(cols)

def window_stats(q):
    """q: DataFrame with permno, a (first month), b (last month). Returns beta (N x 4), ivar."""
    idx = csum[["permno", "ym"]].copy(); idx["pos"] = np.arange(len(idx))
    q = q.copy(); q["a1"] = q["a"] - 1
    def lookup(month_col, side):
        t = q[["permno", month_col]].rename(columns={month_col: "ym"}).copy(); t["o"] = np.arange(len(t))
        # 2026-09-25: int64 keys on both sides (merge_asof rejects int32/int64 pairs)
        t = t.astype({"permno": "int64", "ym": "int64"}); ii = idx.astype({"permno": "int64", "ym": "int64"})
        t = t.sort_values("ym"); ii = ii.sort_values("ym")
        mm = pd.merge_asof(t, ii, on="ym", by="permno", direction="backward").sort_values("o")
        return mm["pos"].to_numpy()
    pb = lookup("b", "end"); pa = lookup("a1", "start")
    V = csum[KEYS].to_numpy()
    top = np.where(np.isfinite(pb)[:, None], V[np.nan_to_num(pb, nan=0).astype(int)], np.nan)
    bot = np.where(np.isfinite(pa)[:, None], V[np.nan_to_num(pa, nan=0).astype(int)], 0.0)
    # a lookup that falls on another permno's rows cannot happen: merge_asof is by permno
    S = top - bot; d = dict(zip(KEYS, S.T)); n = d["n"]
    Sf = np.zeros((len(q), 4, 4)); crf = np.zeros((len(q), 4))
    for i in range(4):
        crf[:, i] = (d[f"rF{i}"] - d["r"] * d[f"F{i}"] / n) / (n - 1)
        for j in range(i, 4):
            v = (d[f"FF{i}{j}"] - d[f"F{i}"] * d[f"F{j}"] / n) / (n - 1); Sf[:, i, j] = v; Sf[:, j, i] = v
    good = np.isfinite(n) & (n >= 12)
    good &= np.isfinite(Sf).all(axis=(1, 2)) & np.isfinite(crf).all(axis=1)
    good[good] &= np.abs(np.linalg.det(Sf[good])) > 1e-18
    beta = np.full((len(q), 4), np.nan); iv = np.full(len(q), np.nan)
    g = np.where(good)[0]
    if len(g):
        bb = np.linalg.solve(Sf[g], crf[g][:, :, None])[:, :, 0]
        vr = (d["rr"][g] - d["r"][g] ** 2 / n[g]) / (n[g] - 1)
        beta[g] = np.clip(bb, -4, 4); iv[g] = np.clip(vr - np.einsum("ij,ijk,ik->i", bb, Sf[g], bb), 1e-4, 0.25)
    return beta, iv, n

sfa = pd.read_parquet(B + "/fund_sfa.parquet"); sfa["fundno"] = sfa["fundno"].astype("int64")
ym0 = lambda yq: (yq // 4) * 12 + (yq % 4) * 3
def own(rows, first_col):
    q = pd.DataFrame({"permno": rows["permno"].to_numpy(), "a": ym0(rows[first_col].to_numpy()), "b": ym0(rows["yq"].to_numpy()) + 2})
    beta, iv, n = window_stats(q)
    x = rows.merge(sfa, on=["fundno", "yq"], how="left").merge(mw, on=["permno", "yq"], how="left")
    x["mktwt"] = x["mktwt"].fillna(0.0)
    fac = sum(beta[:, i] * x[f"sfa_{i}"].to_numpy() for i in range(4))
    return fac + iv * (x["w"].to_numpy() - x["mktwt"].to_numpy()), n

S_ = A[(A["n_holdings"] >= 10) & (A["n_holdings"] <= 499) & A["alpha"].notna()].copy()
S_["first_ever"] = S_["yq"].where(S_["held"]).groupby([S_["fundno"], S_["permno"]]).transform("min")
S_ = S_[S_["first_ever"].notna() & (S_["yq"] >= S_["first_ever"] + 4)].copy(); S_["first_ever"] = S_["first_ever"].astype(int)
print("fund-level predetermined rows:", len(S_), flush=True)
parts = []
for lo in range(S_["yq"].min(), S_["yq"].max() + 1, 20):
    s = S_[(S_["yq"] >= lo) & (S_["yq"] < lo + 20)]
    if s.empty: continue
    a, n = own(s[["fundno", "yq", "permno", "w", "first_ever"]].reset_index(drop=True), "first_ever")
    parts.append(pd.DataFrame({"fundno": s["fundno"].to_numpy(), "yq": s["yq"].to_numpy(), "permno": s["permno"].to_numpy(), "alpha_own": a, "n_months": n}))
    print("  fund own-history through", lo + 19, flush=True)
P = pd.concat(parts, ignore_index=True); print("fund own-history finite share:", np.isfinite(P["alpha_own"]).mean(), flush=True)
P.to_parquet(OUT + "/alpha_own_fund_A.parquet", index=False); del P, parts, S_

# completed-history fund-manager rows (the tab:disagorigin population), built here
# from the solo-manager panel exactly as appendix_harmonization/disagreement/build_manager_cache.R
cm = pd.read_parquet(D + "/derived/manager_belief_panel_A.parquet",
                     columns=["manager", "fundno", "permno", "yq", "mgr_first_ever", "alpha_static", "alpha_idio", "alpha_fac", "ret_mgr", "ret_mgr1"])
fin = lambda c: np.isfinite(cm[c].astype(float))
cm = cm[fin("alpha_static") & fin("alpha_idio") & fin("alpha_fac") & fin("ret_mgr") & fin("ret_mgr1") & (cm["yq"] >= cm["mgr_first_ever"] + 5)]
cm = cm[["manager", "fundno", "permno", "yq", "mgr_first_ever"]].reset_index(drop=True)
cm["fundno"] = cm["fundno"].astype("int64")
cm = cm.merge(A[["fundno", "yq", "permno", "w"]], on=["fundno", "yq", "permno"], how="left")
a, n = own(cm.reset_index(drop=True), "mgr_first_ever")
pd.DataFrame({"manager": cm["manager"], "fundno": cm["fundno"], "permno": cm["permno"], "yq": cm["yq"], "alpha_own": a, "n_months": n}).to_parquet(OUT + "/alpha_own_mgr_A.parquet", index=False)
print("manager own-history finite share:", np.isfinite(a).mean(), "| done", flush=True)
