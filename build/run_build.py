"""Master driver for the Python build layer (WRDS + Morningstar -> analysis panels).

Runs every panel-construction script in topological order, skipping stages whose
output files already exist unless --force is passed. WRDS downloads in download/
and x_crspmf_monthdated_pull_2015_2024.py are never run automatically because
WRDS requires interactive Duo authentication.

Usage:
    python run_build.py                       # build core panels (skip existing)
    python run_build.py --dry-run             # show execution plan without running
    python run_build.py --force               # rebuild all core panels from scratch
    python run_build.py --all                 # include month-dated and variant panels
    python run_build.py --stage f02_invert_alpha.py

Environment variables:
    MF_DATA_ROOT  Root directory containing raw WRDS/Morningstar folders and
                  receiving build/ and manager/ outputs.
    WRDS_STORE    Optional local WRDS parquet store for x_crspmf_monthdated.py.

Francesco Nicolai & Simona Risteska
"""
import argparse
import os
import subprocess
import sys
import time
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build_io as B  # noqa: E402

# (script, list of output paths relative to MF_DATA_ROOT, group)
STAGES = [
    # 1. Core holdings, returns, spells, and active weights
    ("b01_crosswalk.py",              ["build/xwalk_ncusip.parquet", "build/xwalk_cusip.parquet"], "core"),
    ("b02_s12_weights.py",            ["build/holdings_weights.parquet"], "core"),
    ("b03_spells.py",                 ["build/holdings_panel.parquet", "build/stock_qret.parquet"], "core"),
    ("b04_active_weight.py",          ["build/active_panel.parquet"], "core"),
    # 2. Risk model, Best-Ideas inversion, and Koijen-Yogo zero-weight universes
    ("f01_factor_betas.py",           ["build/factor_betas.parquet", "build/factor_cov.parquet"], "core"),
    ("f02_invert_alpha.py",           ["build/alpha_panel.parquet"], "core"),
    ("f03_expand_universe.py",        ["build/alpha_panel_A.parquet", "build/alpha_panel_B.parquet", "build/fund_sfa.parquet"], "core"),
    # 3. Garleanu-Pedersen inertia-free belief
    ("g01_gp_lambda.py",              ["build/gp_lambda.npy"], "core"),
    ("g02_gp_alpha.py",               ["build/gp_alpha_panel.parquet"], "core"),
    # 4. External IBES signals and earnings surprises
    ("h01_ibes_signals.py",           ["build/ibes_signals.parquet"], "core"),
    ("h02_earnings_surprise.py",      ["build/earnings_surprise.parquet"], "core"),
    # 5. Morningstar manager careers and fund-quarter assignment
    ("m01_xwalk_morningstar.py",      ["manager/xwalk_ms_crsp.parquet"], "core"),
    ("m02_manager_careers.py",        ["manager/manager_spells.parquet", "manager/manager_careers.parquet"], "core"),
    ("m03_manager_fund_quarter.py",   ["manager/manager_fund_quarter.parquet"], "core"),
    # 6. Market outcomes and stock characteristics
    ("p01_stock_turnover.py",         ["build/stock_turnover.parquet"], "core"),
    ("p02_stock_rvol.py",             ["build/stock_rvol.parquet"], "core"),
    ("p03_daily_announcement_windows.py", ["build/daily_ann_windows_long.parquet"], "core"),
    ("xb_compustat_panel.py",         ["build/comp_chars.parquet"], "core"),
    ("xb_ibes_coverage.py",           ["build/ibes_coverage.parquet"], "core"),
    ("xb_short_interest.py",          ["build/short_interest.parquet"], "core"),
    ("xb_liquidity.py",               ["build/liquidity.parquet"], "core"),
    # 7. Month-dated CRSP MF entries (requires WRDS_STORE + 2015-2024 pull)
    ("x_crspmf_monthdated.py",        ["build/crspmf_report_months.parquet", "build/crspmf_pair_entries.parquet",
                                       "build/crsp_monthly_logret.parquet", "build/sp500_list.parquet"], "monthdated"),
    # 8. Optional robustness variants (memory-intensive; run one at a time)
    ("rb_belief_variants.py",         ["build/alpha_panel.parquet"], "variants"),
    ("v5_iab_benchmark_alpha.py",     ["derived/v5_iab/benchmark_alpha_A.parquet"], "variants"),
    ("v5_iab_risk_variants.py",       ["derived/v5_iab/risk_variants_A.parquet"], "variants"),
]


def outputs_exist(outs):
    return all((B.DATA / o).exists() for o in outs)


def main():
    ap = argparse.ArgumentParser(description="Run the MF Learning Python build pipeline.")
    ap.add_argument("--dry-run", action="store_true", help="Print plan without executing.")
    ap.add_argument("--force", action="store_true", help="Rebuild even if outputs exist.")
    ap.add_argument("--include-monthdated", action="store_true", help="Include x_crspmf_monthdated.py.")
    ap.add_argument("--include-variants", action="store_true", help="Include robustness variant builders.")
    ap.add_argument("--all", action="store_true", help="Include core, monthdated, and variant stages.")
    ap.add_argument("--stage", type=str, default=None, help="Run a single named script.")
    args = ap.parse_args()

    groups = {"core"}
    if args.include_monthdated or args.all:
        groups.add("monthdated")
    if args.include_variants or args.all:
        groups.add("variants")

    selected = [s for s in STAGES if (args.stage and s[0] == args.stage) or (not args.stage and s[2] in groups)]
    if not selected:
        print(f"No matching stage for --stage={args.stage}")
        sys.exit(1)

    print(f"MF_DATA_ROOT = {B.DATA}")
    print(f"Selected {len(selected)} stage(s); force={args.force}; dry_run={args.dry_run}\n")

    t_all = time.time()
    for script, outs, grp in selected:
        present = outputs_exist(outs)
        if present and not args.force and not args.stage:
            print(f"[SKIP] {script:<38s} (outputs present)")
            continue
        if args.dry_run:
            print(f"[RUN ] {script:<38s} -> {', '.join(outs)}")
            continue
        print(f"\n==================== {script} ====================", flush=True)
        t0 = time.time()
        res = subprocess.run([sys.executable, str(HERE / script)], cwd=str(HERE))
        elapsed = (time.time() - t0) / 60.0
        if res.returncode != 0:
            print(f"[FAIL] {script} exited with code {res.returncode} after {elapsed:.1f} min")
            sys.exit(res.returncode)
        print(f"[ OK ] {script} ({elapsed:.1f} min)")

    print(f"\nBuild driver finished in {(time.time() - t_all)/60.0:.1f} min.")


if __name__ == "__main__":
    main()
