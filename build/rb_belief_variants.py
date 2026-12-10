"""Storage convention (2026-09-18): alpha columns are monthly gamma=1 indexes.
Published raw perceived alphas apply the shared calibration in R/00_alpha_calibration.R
once, separately from annualization. Standardized calculations use these indexes
and are invariant to the common calibration. Diagnostic moments below describe
the stored intermediate index, not calibrated expected-return forecasts.

Robustness: re-invert perceived alpha under alternative factor models and
alternative inertia parameters lambda, for the belief-measure robustness appendix.

Factor models (the inversion's risk model): CAPM, FF3, FF4 (baseline), FF5, FF6.
We compute the trailing 60-month cross-products against the UNION six-factor set
once per quarter (NaN-aware covariance method, exactly as in f01), then derive each
model's betas and idiosyncratic variance by submatrix inversion -- so every model
is internally consistent and FF4 reproduces the baseline alpha_panel.

Inertia sweep: holding the FF4 risk model fixed, recompute the Garleanu-Pedersen
inertia-free belief at lambda in {0.10,0.15,0.18,0.25,0.50,1.00} (1.00 = static).

Outputs (build/robust/): alpha_<model>.parquet and gp_<lam>.parquet, each
(fundno, yq, permno, alpha, n_holdings, spell_id).

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

OUT = B.BUILD / "robust"; OUT.mkdir(parents=True, exist_ok=True)
FACT6 = ["mktrf", "smb", "hml", "rmw", "cma", "umd"]
MODELS = {"capm": ["mktrf"],
          "ff3":  ["mktrf", "smb", "hml"],
          "ff4":  ["mktrf", "smb", "hml", "umd"],
          "ff5":  ["mktrf", "smb", "hml", "rmw", "cma"],
          "ff6":  ["mktrf", "smb", "hml", "rmw", "cma", "umd"]}
WIN, MINOBS = 60, 24

# ---- factors: mktrf/smb/hml/umd/rf from ff.factors_monthly (bit-identical to
# f01, so FF4 reproduces the baseline); rmw/cma joined from the five-factor file
f4 = pd.read_parquet(B.DATA / "ff" / "factors_monthly.parquet")
f4["date"] = pd.to_datetime(f4["date"]); f4["ym"] = f4["date"].dt.year * 12 + (f4["date"].dt.month - 1)
f5 = pd.read_parquet(B.DATA / "ff" / "fivefactors_monthly.parquet")
f5["date"] = pd.to_datetime(f5["date"]); f5["ym"] = f5["date"].dt.year * 12 + (f5["date"].dt.month - 1)
ff = (f4[["ym", "rf", "mktrf", "smb", "hml", "umd"]]
        .merge(f5[["ym", "rmw", "cma"]], on="ym", how="inner"))
ff = ff[["ym", "rf"] + FACT6].dropna()

msf = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno", "date", "ret"])
msf["date"] = pd.to_datetime(msf["date"]); msf["ym"] = msf["date"].dt.year * 12 + (msf["date"].dt.month - 1)
msf["ret"] = pd.to_numeric(msf["ret"], errors="coerce")
msf = msf.merge(ff[["ym", "rf"]], on="ym", how="inner")
msf["exc"] = msf["ret"] - msf["rf"]
msf = msf.dropna(subset=["exc"])[["permno", "ym", "exc"]]

ffi = ff.set_index("ym")
CRSP_MIN = int(msf["ym"].min())          # align Sf window with available stock months (as f01)
qends = sorted(ym for ym in msf["ym"].unique() if (ym % 12 + 1) in (3, 6, 9, 12))
qends = [ym for ym in qends if ym >= (1980 * 12 + 2)]

# ---- one rolling pass over the union; accumulate per-model betas + cov -------
idx = {m: [] for m in MODELS}                 # beta rows per model
covr = {m: [] for m in MODELS}                # cov rows per model
for qe in qends:
    win = [m for m in range(max(qe - WIN + 1, CRSP_MIN), qe + 1) if m in ffi.index]
    if len(win) < MINOBS:
        continue
    F = ffi.loc[win, FACT6].to_numpy(); Fc = F - F.mean(0)
    Sf6 = Fc.T @ Fc / (len(win) - 1)
    sub = msf[(msf["ym"] >= win[0]) & (msf["ym"] <= qe)]
    R = sub.pivot(index="ym", columns="permno", values="exc").reindex(win)
    permnos = R.columns.to_numpy(); Rv = R.to_numpy(); mask = ~np.isnan(Rv)
    n = mask.sum(0).astype(float); keep = n >= MINOBS
    Rv, mask, n, permnos = Rv[:, keep], mask[:, keep], n[keep], permnos[keep]
    R0 = np.where(mask, Rv, 0.0); rbar = R0.sum(0) / n
    cross = R0.T @ Fc - rbar[:, None] * (mask.T @ Fc)        # N x 6
    cov_rF6 = cross / (n - 1)[:, None]
    var_r = (np.where(mask, Rv * Rv, 0.0).sum(0) - n * rbar ** 2) / (n - 1)
    yq = (qe // 12) * 4 + (qe % 12 // 3)
    for m, fl in MODELS.items():
        j = [FACT6.index(f) for f in fl]
        Sf = Sf6[np.ix_(j, j)]
        beta = cov_rF6[:, j] @ np.linalg.inv(Sf)             # N x |S|
        ivar = np.clip(var_r - np.einsum("ij,jk,ik->i", beta, Sf, beta), 1e-6, None)
        df = pd.DataFrame(beta, columns=["b_" + f for f in fl])
        df.insert(0, "permno", permnos); df.insert(1, "yq", yq); df["ivar"] = ivar
        idx[m].append(df)
        covr[m].append([yq] + Sf.flatten().tolist())
    print(f"  {B.q_label(yq)} done", end="\r")
print("\nrolling pass complete.")

# ---- inversion (generic over factor count), per model -----------------------
hold = pd.read_parquet(B.BUILD / "holdings_panel.parquet",
                       columns=["fundno", "yq", "permno", "w", "shrcd", "n_holdings",
                                "spell_id", "holding_age"])
hold = hold[(hold["yq"] <= 2024 * 4 + 3) & hold["shrcd"].isin([10, 11])].copy()
mw = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno", "yq", "mktwt"])

def invert(betas, cov, fl, weights, wcol="w"):
    K = len(fl); BC = ["b_" + f for f in fl]
    betas = betas.copy()
    for c in BC:
        betas[c] = betas[c].clip(-4, 4)
    betas["ivar"] = betas["ivar"].clip(1e-4, 0.25)
    h = weights.merge(betas, on=["permno", "yq"], how="inner").merge(mw, on=["permno", "yq"], how="left")
    h["mktwt"] = h["mktwt"].fillna(0.0)
    bench = betas.merge(mw, on=["permno", "yq"], how="left").dropna(subset=["mktwt"])
    for c in BC:
        bench[c] = bench[c] * bench["mktwt"]
    bench = bench.groupby("yq").agg({**{c: "sum" for c in BC}, "mktwt": "sum"}).reset_index()
    for c in BC:
        bench[c] = bench[c] / bench["mktwt"]
    bench = bench[["yq"] + BC].rename(columns={c: c + "_bn" for c in BC})
    for c in BC:
        h[c + "_wf"] = h[wcol] * h[c]
    bf = h.groupby(["fundno", "yq"])[[c + "_wf" for c in BC]].sum().reset_index()
    bf.columns = ["fundno", "yq"] + [c + "_fd" for c in BC]
    bf = bf.merge(bench, on="yq", how="left").merge(cov, on="yq", how="left")
    av = np.column_stack([bf[BC[i] + "_fd"] - bf[BC[i] + "_bn"] for i in range(K)])
    for i in range(K):
        bf[f"sfa_{i}"] = sum(bf[f"sf_{i}{jj}"] * av[:, jj] for jj in range(K))
    h = h.merge(bf[["fundno", "yq"] + [f"sfa_{i}" for i in range(K)]], on=["fundno", "yq"], how="left")
    h["alpha"] = sum(h[BC[i]] * h[f"sfa_{i}"] for i in range(K)) + h["ivar"] * (h[wcol] - h["mktwt"])
    return h

for m, fl in MODELS.items():
    K = len(fl)
    betas = pd.concat(idx[m], ignore_index=True)
    cov = pd.DataFrame(covr[m], columns=["yq"] + [f"sf_{i}{j}" for i in range(K) for j in range(K)])
    h = invert(betas, cov, fl, hold)
    out = h[["fundno", "yq", "permno", "alpha", "ivar", "n_holdings", "spell_id"]]
    out.to_parquet(OUT / f"alpha_{m}.parquet", index=False)
    print(f"  {m:5s}: rows={len(out):,}  monthly gamma=1 index mean={h['alpha'].mean():+.5f} sd={h['alpha'].std():.5f}")

# ---- inertia sweep on the FF4 risk model ------------------------------------
fl = MODELS["ff4"]; K = 4
betas4 = pd.concat(idx["ff4"], ignore_index=True)
cov4 = pd.DataFrame(covr["ff4"], columns=["yq"] + [f"sf_{i}{j}" for i in range(K) for j in range(K)])
act = pd.read_parquet(B.BUILD / "active_panel.parquet",
                      columns=["fundno", "yq", "permno", "w", "w_passive", "active_w",
                               "shrcd", "n_holdings", "spell_id"])
act = act[(act["yq"] <= 2024 * 4 + 3) & act["shrcd"].isin([10, 11])].copy()
for lam in [0.10, 0.15, 0.18, 0.25, 0.50, 1.00]:
    a = act.copy()
    a["aim"] = (a["w_passive"] + a["active_w"] / lam).clip(lower=0.0)
    a["aim"] = a["aim"] / a.groupby(["fundno", "yq"])["aim"].transform("sum")
    h = invert(betas4, cov4, fl, a, wcol="aim")
    out = h[["fundno", "yq", "permno", "alpha", "ivar", "n_holdings", "spell_id"]]
    tag = f"{int(round(lam*100)):03d}"
    out.to_parquet(OUT / f"gp_{tag}.parquet", index=False)
    print(f"  lambda={lam:.2f}: rows={len(out):,}  monthly gamma=1 index sd={h['alpha'].std():.5f}")
print("rb_belief_variants done.")
