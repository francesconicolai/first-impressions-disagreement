"""Structural step 1: estimate the GP trading speed lambda (partial adjustment).

GP with quadratic costs => trade  dw_t = lambda*(w*_t - w_{t-1}),  w*_t = belief-
implied Best-Ideas target.  Regress the TRADE on the lagged weight + target
determinants (experienced-return buckets, size, 1/ivar) within fund x quarter FE:
   dw = -lambda*w_lag + lambda*(c_t + target determinants) + e
=> lambda = -coef(w_lag) is the partial-adjustment speed (1=frictionless, 0=never
trade).  SE clustered by stock & quarter.  (OLS-FE baseline; Nickell bias O(1/T)
addressed by Anderson-Hsiao IV as robustness in the verification stage.)

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

# use the DRIFT-NETTED quantities (b04): GP starting point is the buy-and-hold
# weight w_passive; the trade is the active weight (w - w_passive). This strips
# the mechanical price drift that would contaminate a raw dw-on-w_lag regression.
a = pd.read_parquet(B.BUILD / "active_panel.parquet",
                    columns=["fundno", "yq", "permno", "w", "w_passive", "active_w",
                             "has_passive", "spell_id", "holding_age", "n_holdings"])
iv = pd.read_parquet(B.BUILD / "alpha_panel.parquet", columns=["fundno", "yq", "permno", "ivar"])
q = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno", "yq", "qret", "logme"])
a = a.merge(iv, on=["fundno", "yq", "permno"], how="left").merge(q, on=["permno", "yq"], how="left")
a = a[a["n_holdings"].between(10, 499) & a["qret"].notna() & a["logme"].notna()
      & a["has_passive"] & a["ivar"].notna()].copy()
a = a.sort_values(["spell_id", "yq"]).reset_index(drop=True)
a["dw"] = a["active_w"]; a["w_lag"] = a["w_passive"]    # active trade vs drifted weight
# experienced-return buckets (target determinants) within the spell
a["lgr"] = np.log1p(a["qret"].clip(-0.8, 3.0))
def G(c):
    return a.groupby("spell_id", sort=False)[c]
a["cumlg"] = G("lgr").cumsum()
a["er_rec4"] = a["cumlg"] - G("cumlg").shift(4).fillna(0.0)
a["lgr_init"] = np.where(a["holding_age"] <= 4, a["lgr"], 0.0)
a["er_init4"] = G("lgr_init").transform("sum")
a["logivar"] = np.log(a["ivar"].clip(1e-4, 0.25))

a = a[a["holding_age"] >= 2].copy()      # need a lagged report
print(f"N={len(a):,}  ({B.q_label(a.yq.min())}..{B.q_label(a.yq.max())})")

fxq = a.groupby(["fundno", "yq"], sort=False).ngroup().to_numpy()
cl = pd.factorize(a["permno"].to_numpy())[0]
clq = a["yq"].to_numpy()


def dm(x):
    cnt = np.bincount(fxq).astype(float)
    return x - (np.bincount(fxq, weights=x) / cnt)[fxq]


def ols_2way(y, X):
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ (X.T @ y); u = (y - X @ b)[:, None] * X
    def meat(g):
        n = g.max() + 1
        s = np.column_stack([np.bincount(g, weights=u[:, j], minlength=n) for j in range(X.shape[1])])
        return s.T @ s
    gp = pd.factorize(cl + 1j * clq)[0]
    V = XtXi @ (meat(cl) + meat(clq) - meat(gp)) @ XtXi      # two-way cluster
    return b, np.sqrt(np.diag(V))


cols = ["w_lag", "er_init4", "er_rec4", "logme", "logivar"]
M = np.column_stack([dm(a[c].to_numpy()) for c in ["dw"] + cols])
b, se = ols_2way(M[:, 0], M[:, 1:])
lam = -b[0]; lam_se = se[0]
print("\n=== GP partial-adjustment (trade on lagged weight + target), fund x qtr FE ===")
for i, c in enumerate(cols):
    print(f"  {c:10s} b={b[i]:+.4f}  (se {se[i]:.4f})  t={b[i]/se[i]:+.1f}")
print(f"\n  lambda (trading speed) = {lam:.4f}  (se {lam_se:.4f})")
print(f"  => half-life of adjustment ~ {np.log(0.5)/np.log(1-lam):.1f} reports; "
      f"frictionless lambda=1 {'REJECTED' if (1-lam)/lam_se > 2 else 'not rejected'}")
np.save(B.BUILD / "gp_lambda.npy", np.array([lam, lam_se]))
