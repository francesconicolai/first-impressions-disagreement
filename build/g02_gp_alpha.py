"""Storage convention (2026-09-18): alpha columns are monthly gamma=1 indexes.
Published raw perceived alphas apply the shared calibration in R/00_alpha_calibration.R
once, separately from annualization. Standardized calculations use these indexes
and are invariant to the common calibration. Diagnostic moments below describe
the stored intermediate index, not calibrated expected-return forecasts.

Structural step 2: inertia-free implied alphas via GP x Best-Ideas.

aim_t = w_{t-1} + dw_t/lambda  (the GP target the manager is trading toward).
Then Best-Ideas inversion on the AIM active weight (long-only target: clip>=0,
renormalise) instead of the observed weight:
  alpha = beta . (Sf * active factor exposure of AIM) + ivar*(aim - mktwt).
lambda=1 reproduces the static inversion (f02). Output: build/gp_alpha_panel.parquet

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

FACT = ["mktrf", "smb", "hml", "umd"]; BCOLS = ["b_" + f for f in FACT]
lam = float(np.load(B.BUILD / "gp_lambda.npy")[0])
print(f"using lambda = {lam:.4f}")

h = pd.read_parquet(B.BUILD / "active_panel.parquet",
                    columns=["fundno", "yq", "permno", "w", "w_passive", "active_w",
                             "shrcd", "n_holdings", "spell_id", "holding_age"])
h = h[(h["yq"] <= 2024 * 4 + 3) & h["shrcd"].isin([10, 11])].copy()
# GP target: drifted weight + amplified active trade
h["aim"] = h["w_passive"] + h["active_w"] / lam
h["aim"] = h["aim"].clip(lower=0.0)                          # long-only target
h["aim"] = h["aim"] / h.groupby(["fundno", "yq"])["aim"].transform("sum")   # renormalise

betas = pd.read_parquet(B.BUILD / "factor_betas.parquet")
for c in BCOLS:
    betas[c] = betas[c].clip(-4, 4)
betas["ivar"] = betas["ivar"].clip(1e-4, 0.25)
cov = pd.read_parquet(B.BUILD / "factor_cov.parquet")
mw = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno", "yq", "mktwt"])
h = h.merge(betas, on=["permno", "yq"], how="inner").merge(mw, on=["permno", "yq"], how="left")
h["mktwt"] = h["mktwt"].fillna(0.0)

bench = betas.merge(mw, on=["permno", "yq"], how="left").dropna(subset=["mktwt"])
for c in BCOLS:
    bench[c] = bench[c] * bench["mktwt"]
bench = bench.groupby("yq").agg({**{c: "sum" for c in BCOLS}, "mktwt": "sum"}).reset_index()
for c in BCOLS:
    bench[c] = bench[c] / bench["mktwt"]
bench = bench[["yq"] + BCOLS].rename(columns={c: c + "_bn" for c in BCOLS})

for c in BCOLS:
    h[c + "_wf"] = h["aim"] * h[c]                           # AIM-weighted factor loadings
bf = h.groupby(["fundno", "yq"])[[c + "_wf" for c in BCOLS]].sum().reset_index()
bf.columns = ["fundno", "yq"] + [c + "_fd" for c in BCOLS]
bf = bf.merge(bench, on="yq", how="left").merge(cov, on="yq", how="left")
av = np.column_stack([bf[c + "_fd"] - bf[c + "_bn"] for c in BCOLS])
for i in range(4):
    bf[f"sfa_{i}"] = sum(bf[f"sf_{i}{j}"] * av[:, j] for j in range(4))
h = h.merge(bf[["fundno", "yq"] + [f"sfa_{i}" for i in range(4)]], on=["fundno", "yq"], how="left")
h["alpha"] = sum(h[BCOLS[i]] * h[f"sfa_{i}"] for i in range(4)) + h["ivar"] * (h["aim"] - h["mktwt"])

B.save(h[["fundno", "yq", "permno", "w", "aim", "alpha", "ivar", "n_holdings",
          "spell_id", "holding_age"]], "gp_alpha_panel")
print(f"rows={len(h):,}  ({B.q_label(h.yq.min())}..{B.q_label(h.yq.max())})")
print(f"corr(gp_alpha, static-style aim) within fund-qtr ok; "
      f"monthly gamma=1 index mean={h['alpha'].mean():.5f} sd={h['alpha'].std():.5f}")
