"""Stage b04: passive (buy-and-hold) weight and active weight.

For each fund report at quarter k, project the PRIOR report's holdings forward by
their realized total returns and renormalize:
    w_passive_{i,k} = w_{i,k-1}(1+R_{i,k-1->k}) / sum_j w_{j,k-1}(1+R_{j,k-1->k})
    active_w_{i,k}  = w_{i,k} - w_passive_{i,k}
Returns R come from a cumulative gross-return index (split/dividend adjusted), so
no share/price split artefacts. active_w removes MECHANICAL price drift but keeps
common belief-driven trading.

Reporting-gap bridges: a position flagged bridge_prev by b03 (absent for exactly
one report, unchanged split-adjusted shares) gets its passive weight carried from
its LAST appearance two reports back, grown over both periods and scaled by the
product of the fund's two per-period gross factors, so a bridged reappearance is
not misclassified as a full active purchase.

Output: build/active_panel.parquet.

Francesco Nicolai & Simona Risteska
"""
import numpy as np
import pandas as pd
import build_io as B

YQ_MAX = 2024 * 4 + 3

h = pd.read_parquet(B.BUILD / "holdings_panel.parquet",
                    columns=["fundno", "yq", "permno", "w", "shrcd", "n_holdings",
                             "spell_id", "holding_age", "bridge_prev"])
h = h[h["yq"] <= YQ_MAX].copy()

# cumulative gross-return index per stock (split/div adjusted)
sq = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno", "yq", "qret"])
sq["gross"] = 1.0 + sq["qret"].clip(-0.8, 3.0).fillna(0.0)
sq = sq.sort_values(["permno", "yq"])
sq["cgr"] = sq.groupby("permno")["gross"].cumprod()
cgr = sq[["permno", "yq", "cgr"]]

# fund reporting calendar -> next and next-next report quarters
cal = h[["fundno", "yq"]].drop_duplicates().sort_values(["fundno", "yq"])
cal["next_yq"] = cal.groupby("fundno")["yq"].shift(-1)
cal["next2_yq"] = cal.groupby("fundno")["yq"].shift(-2)
h = h.merge(cal, on=["fundno", "yq"], how="left")

# returns from this report to the next report:  cgr(next)/cgr(now) - 1
h = h.merge(cgr.rename(columns={"cgr": "cgr0"}), on=["permno", "yq"], how="left")
h = h.merge(cgr.rename(columns={"yq": "next_yq", "cgr": "cgr1"}),
            on=["permno", "next_yq"], how="left")
h["w_fwd"] = h["w"] * (h["cgr1"] / h["cgr0"])              # forward-valued weight (unnormalised)

# passive weight that each stock WOULD have at the fund's next report
h["Gself"] = h.groupby(["fundno", "yq"])["w_fwd"].transform("sum")  # fund gross-return factor
h["w_pass_next"] = h["w_fwd"] / h["Gself"]

# carry the passive weight to the actual next-report holding and difference
passive = (h.loc[h["next_yq"].notna(), ["fundno", "permno", "next_yq", "w_pass_next"]]
             .rename(columns={"next_yq": "yq", "w_pass_next": "w_passive"}))
h = h.merge(passive, on=["fundno", "permno", "yq"], how="left")

# second-hop carry for bridged reporting gaps (b03 bridge_prev): the position's
# last appearance is TWO reports back; grow it over both periods and chain the
# fund's two per-period gross factors.
gtab = (h.groupby(["fundno", "yq"], as_index=False)["w_fwd"].sum(min_count=1)
          .rename(columns={"w_fwd": "Gf"}))
h = h.merge(gtab.rename(columns={"yq": "next_yq", "Gf": "G_next"}), on=["fundno", "next_yq"], how="left")
h = h.merge(cgr.rename(columns={"yq": "next2_yq", "cgr": "cgr2"}), on=["permno", "next2_yq"], how="left")
den = (h["Gself"] * h["G_next"]).where(lambda x: x > 0)   # guard exact-zero factors
h["w_pass_next2"] = (h["w"] * (h["cgr2"] / h["cgr0"])) / den
passive2 = (h.loc[h["next2_yq"].notna(), ["fundno", "permno", "next2_yq", "w_pass_next2"]]
              .rename(columns={"next2_yq": "yq", "w_pass_next2": "w_passive2"}))
h = h.merge(passive2, on=["fundno", "permno", "yq"], how="left")
use2 = h["bridge_prev"].fillna(False) & ~(h["w_passive"] > 0)
h.loc[use2, "w_passive"] = h.loc[use2, "w_passive2"]
print(f"bridged passive carries        : {int(use2.sum()):,} rows")

h["w_passive"] = h["w_passive"].fillna(0.0)               # new positions: no passive part
h["active_w"] = h["w"] - h["w_passive"]
h["has_passive"] = (h["w_passive"] > 0)                   # continuing position flag

B.save(h[["fundno", "yq", "permno", "w", "w_passive", "active_w", "has_passive",
          "shrcd", "n_holdings", "spell_id", "holding_age"]], "active_panel")

print("\n--- b04 diagnostics ---")
print(f"rows                         : {len(h):,}  ({B.q_label(h.yq.min())}..{B.q_label(h.yq.max())})")
print(f"continuing positions (passive>0): {h['has_passive'].mean():.3f}")
cont = h[h["has_passive"]]
print(f"corr(w, w_passive) on continuing: {cont['w'].corr(cont['w_passive']):.3f}")
print(f"active_w  mean={h['active_w'].mean():+.5f}  sd={h['active_w'].std():.5f}")
print(f"|active_w| median (continuing)  : {cont['active_w'].abs().median():.5f}")
print(f"share continuing where |active|<10% of w: "
      f"{(cont['active_w'].abs() < 0.1*cont['w']).mean():.3f}  (most drift is mechanical)")
