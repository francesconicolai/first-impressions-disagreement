"""Storage convention (2026-09-18): alpha columns are monthly gamma=1 indexes.
Published raw perceived alphas apply the shared calibration in R/00_alpha_calibration.R
once, separately from annualization. Standardized calculations use these indexes
and are invariant to the common calibration. Diagnostic moments below describe
the stored intermediate index, not calibrated expected-return forecasts.

Stage f03: investment-universe expansion (zero weights), the baseline panel.

The f02 inversion is computed for stocks a fund holds. Conditioning on holding
drops funds that have sold a stock. We retain these funds with eligible zero
weights; with a binding short-sale constraint, a zero does not identify a unique
expected return. The inversion assigns the return that makes zero optimal in
the unconstrained model. Following Koijen and Yogo (2019),
a fund's investment universe at quarter t is the set of stocks it held in the
recent past; universe stocks it does not hold at t enter with w = 0 and are
inverted with the SAME formula as f02,

    alpha_i = beta_i . (Sf a)  +  ivar_i (0 - b_i),     a = beta_fund - beta_bench,

where the fund's active factor exposure a is unchanged by the zero-weight names
(they carry no weight), so nothing is re-estimated: Sf a is recomputed per
fund-quarter from the held weights exactly as in f02 (validated against the
stored alpha_fac) and applied to the universe stocks.

Universes (both exclude the stocks held at t, which come from alpha_panel):
    A  (baseline)    held by the fund in any of the past 11 quarters [t-11, t-1]
    B  (robustness)  held in any quarter of [t-11, t+11]  (look-ahead; a symmetric
                     universe check, not a predetermined measure)
Held-only (positive weights) is the third variant and is alpha_panel itself.

Output: build/alpha_panel_A.parquet, build/alpha_panel_B.parquet -- the held rows
of alpha_panel (held = True) plus the zero rows (held = False, w = 0, spell_id
and holding_age missing, n_holdings = the fund-quarter's count so the R-layer
screen applies to zeros and held rows alike); build/fund_sfa.parquet (Sf a).

Usage: python f03_expand_universe.py [A|B|AB]      (default AB)

Francesco Nicolai & Simona Risteska
"""
import sys
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import build_io as B

FACT = ["mktrf", "smb", "hml", "umd"]
BCOLS = ["b_" + f for f in FACT]
LOOK = 11                                   # quarters of the universe window
which = (sys.argv[1] if len(sys.argv) > 1 else "AB").upper()

# ---------------------------------------------------------------- inputs -----
src = B.BUILD / "alpha_panel.parquet"
h = pd.read_parquet(src, columns=["fundno", "yq", "permno", "w", "alpha_fac", "n_holdings"])
h["fundno"] = h["fundno"].astype("int32"); h["yq"] = h["yq"].astype("int32"); h["permno"] = h["permno"].astype("int32")
print(f"alpha_panel (held): {len(h):,} rows")
betas = pd.read_parquet(B.BUILD / "factor_betas.parquet")
betas["yq"] = betas["yq"].astype("int32"); betas["permno"] = betas["permno"].astype("int32")
for c in BCOLS:                                   # same caps as f02
    betas[c] = betas[c].clip(-4, 4)
betas["ivar"] = betas["ivar"].clip(1e-4, 0.25)
cov = pd.read_parquet(B.BUILD / "factor_cov.parquet")
mw = pd.read_parquet(B.BUILD / "stock_qret.parquet", columns=["permno", "yq", "mktwt"])
mw["yq"] = mw["yq"].astype("int32"); mw["permno"] = mw["permno"].astype("int32")
mw["mktwt"] = mw["mktwt"].fillna(0.0)

# ------------------------------------------ Sf a per fund-quarter (as in f02) -----
hb = h.merge(betas[["permno", "yq"] + BCOLS], on=["permno", "yq"], how="inner")
for c in BCOLS:
    hb[c] = hb[c] * hb["w"]
bf = hb.groupby(["fundno", "yq"])[BCOLS].sum().reset_index()
bench = betas.merge(mw, on=["permno", "yq"], how="left").dropna(subset=["mktwt"])
for c in BCOLS:
    bench[c] = bench[c] * bench["mktwt"]
bench = bench.groupby("yq").agg({**{c: "sum" for c in BCOLS}, "mktwt": "sum"}).reset_index()
for c in BCOLS:
    bench[c] = bench[c] / bench["mktwt"]
bf = bf.merge(bench[["yq"] + BCOLS].rename(columns={c: c + "_bench" for c in BCOLS}), on="yq", how="left")
for c in BCOLS:
    bf["a_" + c] = bf[c] - bf[c + "_bench"]
cov["yq"] = cov["yq"].astype("int32")
bf = bf.merge(cov[["yq"] + [f"sf_{i}{j}" for i in range(4) for j in range(4)]], on="yq", how="left")
av = bf[["a_" + c for c in BCOLS]].to_numpy()
for i in range(4):
    bf[f"sfa_{i}"] = sum(bf[f"sf_{i}{j}"] * av[:, j] for j in range(4))
sfa = bf[["fundno", "yq"] + [f"sfa_{i}" for i in range(4)]].copy()
B.save(sfa, "fund_sfa")
# validate against the stored factor component of the held alpha
v = hb[["fundno", "yq", "alpha_fac"] + BCOLS].copy()
for c in BCOLS:                                   # undo the weight scaling used for bf
    v[c] = v[c] / hb["w"].to_numpy()
v = v.merge(sfa, on=["fundno", "yq"], how="inner")
v["fac2"] = sum(v[BCOLS[i]] * v[f"sfa_{i}"] for i in range(4))
r = np.corrcoef(v["alpha_fac"].to_numpy(), v["fac2"].to_numpy())[0, 1]
print(f"validate Sf a: corr(stored alpha_fac, recomputed) = {r:.6f}")
assert r > 0.9999, "Sf a recomputation does not reproduce f02"
del hb, v, bf

# ------------------------------------------------ universe zero rows -----------
fq = h[["fundno", "yq"]].drop_duplicates()                       # fund-quarters analyzed
nh = h[["fundno", "yq", "n_holdings"]].drop_duplicates(["fundno", "yq"])
held = h[["fundno", "permno", "yq"]].sort_values(["fundno", "permno", "yq"]).reset_index(drop=True)
same_next = (held["fundno"].shift(-1) == held["fundno"]) & (held["permno"].shift(-1) == held["permno"])
nxt = np.where(same_next, held["yq"].shift(-1), 10**6).astype("int64")
gap = nxt - held["yq"].to_numpy()                                # quarters to the next held quarter
same_prev = (held["fundno"].shift(1) == held["fundno"]) & (held["permno"].shift(1) == held["permno"])
first_of_pair = ~same_prev.to_numpy()

def expand(base_yq, counts, direction, start):
    """rows (fundno, permno, base_yq + direction*(start+k)) for k in 0..counts-1"""
    rep = np.repeat(np.arange(len(base_yq)), counts)
    k = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
    return pd.DataFrame({"fundno": held["fundno"].to_numpy()[rep], "permno": held["permno"].to_numpy()[rep],
                         "yq": (base_yq[rep] + direction * (start + k)).astype("int32")})

def zeros_for(opt):
    yq = held["yq"].to_numpy()
    n_after = np.minimum(LOOK, gap - 1).clip(min=0)                 # after each held quarter, up to the next one
    parts = [expand(yq, n_after, +1, 1)]
    if opt == "B":
        n_pre = np.where(first_of_pair, LOOK, 0)                   # 11 quarters before the pair's first purchase
        parts.append(expand(yq, n_pre, -1, 1))
        n_tail = np.minimum(LOOK, gap - 1 - LOOK).clip(min=0)       # the last 11 quarters before the next purchase
        parts.append(expand(nxt.astype("int64"), n_tail, -1, 1))
    z = pd.concat(parts, ignore_index=True).drop_duplicates()
    z = z.merge(fq, on=["fundno", "yq"], how="inner")             # the fund is analyzed at t
    z = z.merge(betas[["permno", "yq"] + BCOLS + ["ivar"]], on=["permno", "yq"], how="inner")   # invertible
    z = z.merge(mw, on=["permno", "yq"], how="left"); z["mktwt"] = z["mktwt"].fillna(0.0)
    z = z.merge(sfa, on=["fundno", "yq"], how="inner").merge(nh, on=["fundno", "yq"], how="left")
    z["alpha_fac"] = sum(z[BCOLS[i]] * z[f"sfa_{i}"] for i in range(4))
    z["alpha_idio"] = z["ivar"] * (0.0 - z["mktwt"])
    z["alpha"] = z["alpha_fac"] + z["alpha_idio"]
    z["w"] = 0.0
    out = pd.DataFrame({
        "fundno": z["fundno"].astype("float64"), "yq": z["yq"].astype("int64"), "permno": z["permno"].astype("int64"),
        "w": z["w"], "alpha": z["alpha"], "alpha_fac": z["alpha_fac"], "alpha_idio": z["alpha_idio"], "ivar": z["ivar"],
        "n_holdings": z["n_holdings"].astype("int64"), "spell_id": pd.array([pd.NA] * len(z), dtype="Int64"),
        "holding_age": pd.array([pd.NA] * len(z), dtype="Int64"), "held": False})
    return out

SCHEMA = pa.schema([("fundno", pa.float64()), ("yq", pa.int64()), ("permno", pa.int64()), ("w", pa.float64()),
                    ("alpha", pa.float64()), ("alpha_fac", pa.float64()), ("alpha_idio", pa.float64()),
                    ("ivar", pa.float64()), ("n_holdings", pa.int64()), ("spell_id", pa.int64()),
                    ("holding_age", pa.int64()), ("held", pa.bool_())])
COLS = [f.name for f in SCHEMA][:-1]

for opt in [o for o in "AB" if o in which]:
    z = zeros_for(opt)
    out = B.BUILD / f"alpha_panel_{opt}.parquet"
    with pq.ParquetWriter(out, SCHEMA, compression="snappy") as wtr:
        pf = pq.ParquetFile(src)                                   # held rows, streamed, flagged held = True
        n_held = 0
        for batch in pf.iter_batches(batch_size=5_000_000, columns=COLS):
            t = pa.Table.from_batches([batch]).select(COLS)
            t = t.append_column("held", pa.array(np.ones(t.num_rows, dtype=bool)))
            wtr.write_table(t.cast(SCHEMA)); n_held += t.num_rows
        wtr.write_table(pa.Table.from_pandas(z, schema=SCHEMA, preserve_index=False))
    print(f"saved alpha_panel_{opt}: {n_held:,} held + {len(z):,} zero rows "
          f"({len(z) / (n_held + len(z)):.1%} zeros) -> {out}")
    print(f"  zero rows: monthly gamma=1 index mean {z['alpha'].mean():.5f}, sd {z['alpha'].std():.5f}; "
          f"fund-quarters with zeros {z[['fundno','yq']].drop_duplicates().shape[0]:,}")
    del z
