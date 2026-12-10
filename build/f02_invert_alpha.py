"""Storage convention (2026-09-18): alpha columns are monthly gamma=1 indexes.
Published raw perceived alphas apply the shared calibration in R/00_alpha_calibration.R
once, separately from annualization. Standardized calculations use these indexes
and are invariant to the common calibration. Diagnostic moments below describe
the stored intermediate index, not calibrated expected-return forecasts.

Stage f02: Best-Ideas inversion. Recover perceived alpha by scaling the
benchmark-relative active weights up through the factor-model covariance:

    alpha_i = beta_i . (Sf a)  +  ivar_i (w_i - b_i),     a = beta_fund - beta_bench

with benchmark = the (cap-weighted) market. The factor term is the stock's loading
on the fund's active factor bets; the idiosyncratic term is the Best-Ideas
conviction (overweight scaled by idiosyncratic variance). The common risk-aversion calibration is applied only when reporting raw units. Output: build/alpha_panel.parquet.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

FACT = ["mktrf", "smb", "hml", "umd"]
BCOLS = ["b_" + f for f in FACT]

h = pd.read_parquet(B.BUILD / "holdings_panel.parquet",
                    columns=["fundno", "yq", "permno", "w", "shrcd", "n_holdings",
                             "spell_id", "holding_age"])
h = h[(h["yq"] <= 2024 * 4 + 3) & h["shrcd"].isin([10, 11])].copy()
betas = pd.read_parquet(B.BUILD / "factor_betas.parquet")
# shares of stock-quarters the caps bind on (quoted in the paper's inversion footnote)
share_b = (betas[BCOLS].abs() > 4).any(axis=1).mean()
share_v = ((betas["ivar"] < 1e-4) | (betas["ivar"] > 0.25)).mean()
print(f"caps bind: any |beta| > 4 on {share_b:.1%} of stock-quarters; "
      f"ivar outside [1e-4, 0.25] on {share_v:.1%}")
for c in BCOLS:                                   # winsorise noisy short-window estimates
    betas[c] = betas[c].clip(-4, 4)
betas["ivar"] = betas["ivar"].clip(1e-4, 0.25)
cov = pd.read_parquet(B.BUILD / "factor_cov.parquet")
mw = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno", "yq", "mktwt"])

h = h.merge(betas, on=["permno", "yq"], how="inner").merge(mw, on=["permno", "yq"], how="left")
h["mktwt"] = h["mktwt"].fillna(0.0)

# benchmark (market) factor loadings per quarter: cap-weighted average beta
bench = betas.merge(mw, on=["permno", "yq"], how="left").dropna(subset=["mktwt"])
for c in BCOLS:
    bench[c] = bench[c] * bench["mktwt"]
bench = bench.groupby("yq").agg({**{c: "sum" for c in BCOLS}, "mktwt": "sum"}).reset_index()
for c in BCOLS:
    bench[c] = bench[c] / bench["mktwt"]
bench = bench[["yq"] + BCOLS].rename(columns={c: c + "_bench" for c in BCOLS})

# fund active factor exposure  a = beta_fund - beta_bench
for c in BCOLS:
    h[c + "_wf"] = h["w"] * h[c]
bf = h.groupby(["fundno", "yq"])[[c + "_wf" for c in BCOLS]].sum().reset_index()
bf.columns = ["fundno", "yq"] + [c + "_fund" for c in BCOLS]
bf = bf.merge(bench, on="yq", how="left")
for c in BCOLS:
    bf["a_" + c] = bf[c + "_fund"] - bf[c + "_bench"]

# Sf a  (per fund-quarter): multiply factor cov by the active exposure
bf = bf.merge(cov[["yq"] + [f"sf_{i}{j}" for i in range(4) for j in range(4)]], on="yq", how="left")
av = bf[["a_" + c for c in BCOLS]].to_numpy()
for i in range(4):
    bf[f"sfa_{i}"] = sum(bf[f"sf_{i}{j}"] * av[:, j] for j in range(4))
sfa = bf[["fundno", "yq"] + [f"sfa_{i}" for i in range(4)]]

# alpha = beta_i . (Sf a) + ivar_i (w_i - b_i)
h = h.merge(sfa, on=["fundno", "yq"], how="left")
h["alpha_fac"] = sum(h[BCOLS[i]] * h[f"sfa_{i}"] for i in range(4))
h["alpha_idio"] = h["ivar"] * (h["w"] - h["mktwt"])
h["alpha"] = h["alpha_fac"] + h["alpha_idio"]

B.save(h[["fundno", "yq", "permno", "w", "alpha", "alpha_fac", "alpha_idio",
          "ivar", "n_holdings", "spell_id", "holding_age"]], "alpha_panel")
print("\n--- f02 diagnostics: monthly gamma=1 intermediate index ---")
print(f"rows: {len(h):,}  ({B.q_label(h.yq.min())}..{B.q_label(h.yq.max())})")
print(h[["alpha", "alpha_fac", "alpha_idio"]].describe().round(5).to_string())
print(f"corr(alpha, w within fund-qtr): "
      f"{h.groupby(['fundno','yq']).apply(lambda d: d['alpha'].corr(d['w'])).mean():.3f}")
