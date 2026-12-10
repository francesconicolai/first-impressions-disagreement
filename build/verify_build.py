"""Verify built analysis panels and generate DATA_MANIFEST.md.

Reads parquet metadata and targeted columns from MF_DATA_ROOT to report exact
row counts, date ranges, entity counts, and key summary statistics for every
raw input store and every built panel consumed by the R replication layer.

Usage:
    python verify_build.py                   # print verification summary
    python verify_build.py --write-manifest  # also write build/DATA_MANIFEST.md

Francesco Nicolai & Simona Risteska
"""
import argparse
import glob
import os
import pathlib
import sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_io as B  # noqa: E402


def fmt_yq(yq):
    yq = int(yq)
    return f"{yq // 4}Q{yq % 4 + 1}"


def dir_stats(rel_glob):
    files = sorted(glob.glob(str(B.DATA / rel_glob)))
    if not files:
        return None
    n_rows = 0
    size_mb = 0.0
    cols = None
    for f in files:
        size_mb += os.path.getsize(f) / (1024 * 1024)
        pf = pq.ParquetFile(f)
        n_rows += pf.metadata.num_rows
        if cols is None:
            cols = pf.schema_arrow.names
    return {"files": len(files), "rows": n_rows, "mb": size_mb, "cols": cols}


RAW_SOURCES = [
    ("LSEG / Thomson-Reuters s12 holdings", "tr_s12/holdings/s12_*.parquet", "WRDS (`tr_mutualfunds.s12type1`, `s12names`)"),
    ("CRSP monthly stock file (`msf`)", "crsp_stock/msf/*.parquet", "WRDS (`crsp_a_stock.msf`)"),
    ("CRSP stock names (`stocknames`)", "crsp_stock/stocknames.parquet", "WRDS (`crsp_a_stock.stocknames`)"),
    ("CRSP delistings (`msedelist`)", "crsp_stock/msedelist.parquet", "WRDS (`crsp_a_stock.msedelist`)"),
    ("CRSP Mutual Fund headers (`fund_hdr`)", "crsp_mf/fund_hdr.parquet", "WRDS (`crsp_q_mutualfunds.fund_hdr`)"),
    ("CRSP Mutual Fund monthly TNA/returns", "crsp_mf/monthly_tna_ret_nav.parquet", "WRDS (`crsp_q_mutualfunds.monthly_tna_ret_nav`)"),
    ("MFLINKS link 1 (`crsp_fundno -> wficn`)", "mflinks/mflink1.parquet", "WRDS (`mfl.mflink1`)"),
    ("MFLINKS link 2 (`wficn -> s12 fundno`)", "mflinks/mflink2.parquet", "WRDS (`mfl.mflink2`)"),
    ("Fama-French-Carhart monthly factors", "ff/factors_monthly.parquet", "WRDS (`ff.factors_monthly`)"),
    ("IBES EPS summary (`statsumu_epsus`)", "ibes/statsumu_epsus.parquet", "WRDS (`ibes.statsumu_epsus`)"),
    ("IBES price targets (`ptgsumu`)", "ibes/ptgsumu.parquet", "WRDS (`ibes.ptgsumu`)"),
    ("IBES recommendations (`recdsum`)", "ibes/recdsum.parquet", "WRDS (`ibes.recdsum`)"),
    ("IBES reported actuals (`actu_epsus`)", "ibes/actu_epsus.parquet", "WRDS (`ibes.actu_epsus`)"),
    ("IBES-CRSP link (`ibcrsphist`)", "ibes/ibcrsphist.parquet", "WRDS (`wrdsapps_link_crsp_ibes.ibcrsphist`)"),
    ("Compustat annual fundamentals (`funda`)", "compustat/funda.parquet", "WRDS (`comp.funda`)"),
    ("Compustat short interest (`sec_shortint`)", "compustat/sec_shortint.parquet", "WRDS (`comp.sec_shortint`)"),
    ("CRSP-Compustat link (`ccmxpf_lnkhist`)", "ccm/ccmxpf_lnkhist.parquet", "WRDS (`crsp_a_ccm.ccmxpf_lnkhist`)"),
    ("Morningstar Direct open-end export", "morningstar/morningstar_funds.parquet", "Morningstar Direct (survivorship-free U.S. open-end)"),
    ("StockTwits quarterly disagreement", "external/cookson/stocktwits_quarterly.parquet", "Cookson and Niessner (2020) public replication data"),
]

# (rel_path, producer_script, key_id_cols, key_stat_cols)
BUILT_PANELS = [
    ("build/xwalk_ncusip.parquet", "b01_crosswalk.py", ["permno_nc"], []),
    ("build/xwalk_cusip.parquet", "b01_crosswalk.py", ["permno_hc"], []),
    ("build/holdings_weights.parquet", "b02_s12_weights.py", ["fundno", "permno"], ["w", "n_holdings"]),
    ("build/holdings_panel.parquet", "b03_spells.py", ["fundno", "permno"], ["w", "holding_age"]),
    ("build/stock_qret.parquet", "b03_spells.py", ["permno"], ["qret", "logme", "mktwt"]),
    ("build/active_panel.parquet", "b04_active_weight.py", ["fundno", "permno"], ["w", "w_passive", "active_w"]),
    ("build/factor_betas.parquet", "f01_factor_betas.py", ["permno"], ["b_mktrf", "b_smb", "b_hml", "b_umd", "ivar"]),
    ("build/factor_cov.parquet", "f01_factor_betas.py", [], []),
    ("build/alpha_panel.parquet", "f02_invert_alpha.py", ["fundno", "permno"], ["alpha", "alpha_fac", "alpha_idio"]),
    ("build/alpha_panel_A.parquet", "f03_expand_universe.py", ["fundno", "permno"], ["alpha", "w"]),
    ("build/alpha_panel_B.parquet", "f03_expand_universe.py", ["fundno", "permno"], ["alpha", "w"]),
    ("build/fund_sfa.parquet", "f03_expand_universe.py", ["fundno"], []),
    ("build/gp_alpha_panel.parquet", "g02_gp_alpha.py", ["fundno", "permno"], ["alpha"]),
    ("build/ibes_signals.parquet", "h01_ibes_signals.py", ["permno"], ["PTIR", "REC", "FEPS", "EPS_REV", "DISP"]),
    ("build/earnings_surprise.parquet", "h02_earnings_surprise.py", ["permno"], ["abs_sue", "sue"]),
    ("manager/xwalk_ms_crsp.parquet", "m01_xwalk_morningstar.py", ["SecId", "wficn"], []),
    ("manager/manager_spells.parquet", "m02_manager_careers.py", ["manager", "FundId"], ["tenure_yrs"]),
    ("manager/manager_careers.parquet", "m02_manager_careers.py", ["manager"], ["n_funds", "total_tenure_yrs"]),
    ("manager/manager_fund_quarter.parquet", "m03_manager_fund_quarter.py", ["manager", "fundno"], []),
    ("build/stock_turnover.parquet", "p01_stock_turnover.py", ["permno"], ["turnover", "qdvol"]),
    ("build/stock_rvol.parquet", "p02_stock_rvol.py", ["permno"], ["rvol_trail", "rvol_fwd"]),
    ("build/daily_ann_windows_long.parquet", "p03_daily_announcement_windows.py", ["permno"], []),
    ("build/comp_chars.parquet", "xb_compustat_panel.py", ["permno"], ["be", "debt"]),
    ("build/ibes_coverage.parquet", "xb_ibes_coverage.py", ["permno"], ["numest"]),
    ("build/short_interest.parquet", "xb_short_interest.py", ["permno"], ["sir"]),
    ("build/liquidity.parquet", "xb_liquidity.py", ["permno"], ["illiq", "logdvol"]),
    ("build/crspmf_report_months.parquet", "x_crspmf_monthdated.py", [], []),
    ("build/crspmf_pair_entries.parquet", "x_crspmf_monthdated.py", [], []),
    ("build/crsp_monthly_logret.parquet", "x_crspmf_monthdated.py", ["permno"], []),
    ("build/sp500_list.parquet", "x_crspmf_monthdated.py", ["permno"], []),
]


def inspect_panel(rel_path, id_cols, stat_cols):
    fp = B.DATA / rel_path
    if not fp.exists():
        return None
    pf = pq.ParquetFile(fp)
    nrows = pf.metadata.num_rows
    mb = os.path.getsize(fp) / (1024 * 1024)
    schema_cols = pf.schema_arrow.names
    want = [c for c in (["yq"] + id_cols + stat_cols) if c in schema_cols]
    df = pd.read_parquet(fp, columns=want) if want else pd.DataFrame()

    span = "--"
    if "yq" in df.columns and df["yq"].notna().any():
        span = f"{fmt_yq(df['yq'].min())}--{fmt_yq(df['yq'].max())}"

    counts = {}
    for c in id_cols:
        if c in df.columns:
            counts[c] = int(df[c].nunique(dropna=True))

    stats = []
    for c in stat_cols:
        if c in df.columns:
            s = pd.to_numeric(df[c], errors="coerce").dropna()
            if len(s):
                stats.append((c, len(s), float(s.mean()), float(s.std()), float(s.median())))
    return {
        "rows": nrows, "mb": mb, "cols": schema_cols,
        "span": span, "counts": counts, "stats": stats
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-manifest", action="store_true", help="Write build/DATA_MANIFEST.md")
    args = ap.parse_args()

    lines = [
        "# Data Manifest and Verification Benchmarks",
        "",
        "Generated by `replication/build/verify_build.py` from the local data store (`MF_DATA_ROOT`).",
        "An external replicator running `download/` + `build/run_build.py` can run `python verify_build.py`",
        "and compare row counts, date spans, entity counts, and summary statistics against this manifest.",
        "",
        "Note on alpha units: `alpha`, `alpha_fac`, `alpha_idio`, and `gp_alpha_panel.alpha` are stored",
        "as monthly unit-risk-aversion (`gamma = 1`) intermediate indexes. Published raw-unit tables apply",
        "the shared calibration (`ALPHA_GAMMA`) and annualization (`ALPHA_ANN = 12`) in `R/00_alpha_calibration.R`.",
        "",
        "## 1. Raw input stores",
        "",
        "| Input dataset | Source | Files | Rows | Size (MB) |",
        "|---|---|---:|---:|---:|",
    ]

    missing_raw = 0
    for label, pattern, src in RAW_SOURCES:
        st = dir_stats(pattern)
        if st is None:
            missing_raw += 1
            lines.append(f"| {label} | {src} | 0 | MISSING | 0.0 |")
        else:
            lines.append(f"| {label} | {src} | {st['files']} | {st['rows']:,} | {st['mb']:.1f} |")

    lines += [
        "",
        "## 2. Built analysis panels (`build/` and `manager/`)",
        "",
        "| Output file | Producer script | Rows | Size (MB) | Quarter span | Entity counts |",
        "|---|---|---:|---:|---|---|",
    ]

    stat_rows = []
    missing_built = 0
    for rel, prod, id_cols, stat_cols in BUILT_PANELS:
        info = inspect_panel(rel, id_cols, stat_cols)
        if info is None:
            missing_built += 1
            lines.append(f"| `{rel}` | `{prod}` | MISSING | -- | -- | -- |")
            continue
        ent = ", ".join(f"{k}: {v:,}" for k, v in info["counts"].items()) or "--"
        lines.append(f"| `{rel}` | `{prod}` | {info['rows']:,} | {info['mb']:.1f} | {info['span']} | {ent} |")
        for cname, n_obs, mean, sd, med in info["stats"]:
            stat_rows.append((rel, cname, n_obs, mean, sd, med))

    lines += [
        "",
        "## 3. Key variable summary statistics (for build verification)",
        "",
        "| Panel | Variable | Non-missing N | Mean | SD | Median |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for rel, cname, n_obs, mean, sd, med in stat_rows:
        lines.append(f"| `{rel}` | `{cname}` | {n_obs:,} | {mean:.5f} | {sd:.5f} | {med:.5f} |")

    md = "\n".join(lines) + "\n"
    print(f"Raw inputs checked: {len(RAW_SOURCES)} (missing: {missing_raw})")
    print(f"Built panels checked: {len(BUILT_PANELS)} (missing: {missing_built})")
    print(f"Summary-stat rows computed: {len(stat_rows)}")

    if args.write_manifest:
        out = HERE / "DATA_MANIFEST.md"
        out.write_text(md, encoding="utf-8")
        print(f"Wrote {out}")
    else:
        print("\nRun with --write-manifest to save build/DATA_MANIFEST.md.")

    if missing_raw or missing_built:
        sys.exit(1)


if __name__ == "__main__":
    main()
