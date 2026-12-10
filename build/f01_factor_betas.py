"""Stage f01: factor model for the Best-Ideas inversion.

For each quarter-end, trailing 60-month FF4 (mkt, smb, hml, umd) betas and
idiosyncratic variance per stock, plus the 4x4 factor covariance. Betas via the
covariance method (beta = Sf^-1 cov(r,F)) computed NaN-aware so stocks with
partial history in the window are kept (min 24 monthly obs).

The estimation window is truncated at the start of the CRSP monthly sample, so
the factor covariance Sf and the stock regressions always use the same months:
early-sample (1980-82) windows are 24-59 months rather than mixing a 60-month
Sf with shorter stock histories.

Outputs: build/factor_betas.parquet (permno, yq, b_mkt,b_smb,b_hml,b_umd, ivar)
         build/factor_cov.parquet    (yq, 16 entries of Sf + factor means)

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

FACT = ["mktrf", "smb", "hml", "umd"]
WIN, MINOBS = 60, 24

ff = pd.read_parquet(B.DATA / "ff" / "factors_monthly.parquet")
ff["date"] = pd.to_datetime(ff["date"])
ff["ym"] = ff["date"].dt.year * 12 + (ff["date"].dt.month - 1)
ff = ff[["ym", "rf"] + FACT].dropna()

msf = B.load_glob("crsp_stock", "msf/*.parquet", columns=["permno", "date", "ret"])
msf["date"] = pd.to_datetime(msf["date"])
msf["ym"] = msf["date"].dt.year * 12 + (msf["date"].dt.month - 1)
msf["ret"] = pd.to_numeric(msf["ret"], errors="coerce")
msf = msf.merge(ff[["ym", "rf"]], on="ym", how="inner")
msf["exc"] = msf["ret"] - msf["rf"]
msf = msf.dropna(subset=["exc"])[["permno", "ym", "exc"]]

ff = ff.set_index("ym")
qends = sorted(ym for ym in msf["ym"].unique() if (ym % 12 + 1) in (3, 6, 9, 12))
qends = [ym for ym in qends if ym >= (1980 * 12 + 2)]

CRSP_MIN = int(msf["ym"].min())          # align Sf window with available stock months
beta_rows, cov_rows = [], []
for qe in qends:
    win = [m for m in range(max(qe - WIN + 1, CRSP_MIN), qe + 1) if m in ff.index]
    if len(win) < MINOBS:
        continue
    F = ff.loc[win, FACT].to_numpy()                       # W x K
    Fc = F - F.mean(0)
    Sf = Fc.T @ Fc / (len(win) - 1)
    Sf_inv = np.linalg.inv(Sf)
    sub = msf[(msf["ym"] >= win[0]) & (msf["ym"] <= qe)]
    R = sub.pivot(index="ym", columns="permno", values="exc").reindex(win)  # W x N
    permnos = R.columns.to_numpy()
    Rv = R.to_numpy()
    mask = ~np.isnan(Rv)
    n = mask.sum(0).astype(float)                          # obs per stock
    keep = n >= MINOBS
    Rv, mask, n, permnos = Rv[:, keep], mask[:, keep], n[keep], permnos[keep]
    R0 = np.where(mask, Rv, 0.0)
    rbar = R0.sum(0) / n                                   # N
    # cov(r_i, F_k) NaN-aware (factor means over full window)
    cross = R0.T @ Fc - rbar[:, None] * (mask.T @ Fc)      # N x K
    cov_rF = cross / (n - 1)[:, None]
    beta = cov_rF @ Sf_inv                                 # N x K
    var_r = (np.where(mask, Rv * Rv, 0.0).sum(0) - n * rbar ** 2) / (n - 1)
    ivar = var_r - np.einsum("ij,jk,ik->i", beta, Sf, beta)
    ivar = np.clip(ivar, 1e-6, None)
    yq = (qe // 12) * 4 + (qe % 12 // 3)
    df = pd.DataFrame(beta, columns=["b_" + f for f in FACT])
    df.insert(0, "permno", permnos); df.insert(1, "yq", yq); df["ivar"] = ivar
    beta_rows.append(df)
    cov_rows.append([yq] + Sf.flatten().tolist() + F.mean(0).tolist())

betas = pd.concat(beta_rows, ignore_index=True)
cov = pd.DataFrame(cov_rows, columns=["yq"] + [f"sf_{i}{j}" for i in range(4) for j in range(4)]
                   + ["fbar_" + f for f in FACT])
B.save(betas, "factor_betas")
B.save(cov, "factor_cov")
print("\n--- f01 diagnostics ---")
print(f"quarters: {betas.yq.min()}..{betas.yq.max()}  ({B.q_label(betas.yq.min())}..{B.q_label(betas.yq.max())})")
print(f"stock-quarters: {len(betas):,}")
print(betas[["b_mktrf", "b_smb", "b_hml", "b_umd", "ivar"]].describe().round(3).to_string())
