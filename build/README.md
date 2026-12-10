# Build Layer (Python): Data Construction and Panel Generation

This folder constructs all analysis panels consumed by the R replication layer (`../R/run_all.R`).

**Authors:** Francesco Nicolai and Simona Risteska

---

## 1. Data Availability Statement

The replication package uses three external data providers:

1. **Wharton Research Data Services (WRDS)** (proprietary, subscription required). All raw tables are pulled via `download/` using PostgreSQL (`wrds-pgdata.wharton.upenn.edu:9737`):
   - **LSEG / Thomson-Reuters Mutual Fund Holdings (s12):** `tr_mutualfunds.s12type1`, `tr_mutualfunds.s12names` (1980--2025 filings; `rdate` sample ends 2024Q4).
   - **CRSP US Stock Database:** `crsp_a_stock.msf`, `crsp_a_stock.stocknames`, `crsp_a_stock.msedelist`, `crsp_a_stock.msi`, and daily returns (`crsp_a_stock.dsf`) for announcement windows and month-dated entries.
   - **CRSP Survivor-Bias-Free US Mutual Fund Database:** `crsp_q_mutualfunds.fund_hdr`, `fund_style`, `fund_fees`, `monthly_tna_ret_nav`, `fund_summary`, `portnomap`, `crsp_portno_map`, and `holdings` (2009--2024 for month-dated entries).
   - **MFLINKS:** `mfl.mflink1` (`crsp_fundno` to `wficn`), `mfl.mflink2` (`wficn` to s12 `fundno`).
   - **Fama-French & Liquidity Factors:** `ff.factors_monthly`, `ff.fivefactors_monthly`, `ff.liq_ps`.
   - **IBES:** `ibes.statsumu_epsus`, `ibes.actu_epsus`, `ibes.ptgsumu`, `ibes.recdsum`, `ibes.det_epsus`, `ibes.ptgdet`, and `wrdsapps_link_crsp_ibes.ibcrsphist`.
   - **Compustat & CCM:** `comp.funda`, `comp.company`, `comp.sec_shortint` (from 2006), `crsp_a_ccm.ccmxpf_lnkhist`.
2. **Morningstar Direct** (proprietary, subscription required). A survivorship-bias-free export of the US open-end mutual fund universe saved as `<MF_DATA_ROOT>/morningstar/morningstar_funds.parquet` containing `SecId`, `FundId`, `Name`, `CUSIP`, `Ticker`, `US Category Group`, `Active/Passive Strategy Type`, and `Manager History` (dated tenure spells `"[YYYY-MM-DD -- YYYY-MM-DD] Name; ..."`). Fund-level analyses do not require Morningstar; manager-level analyses (`Sections 4--6`, `tab:carried`, `tab:disagorigin`, `tab:mgrtypes`, `tab:entry_disag`) require it.
3. **Cookson and Niessner (2020) Social-Media Disagreement** (public academic replication dataset). Used only for the Internet Appendix StockTwits comparison (`tab:socialmedia`), stored at `<MF_DATA_ROOT>/external/cookson/stocktwits_quarterly.parquet`.

Exact file counts, row counts, quarter spans, entity counts, and variable summary statistics for every raw store and built panel are recorded in [DATA_MANIFEST.md](DATA_MANIFEST.md).

---

## 2. Configuration and Environment Variables

Set these environment variables before running (no personal paths or WRDS usernames are hardcoded; scripts stop with an explicit message if a required variable is unset):

- `MF_DATA_ROOT` *(required)*: Root directory holding raw WRDS/Morningstar folders and receiving `build/`, `manager/`, and `derived/` outputs. Read by `build_io.py`, `download/config.py`, `download/07c_ibes_detail.py`, `v5_iab_benchmark_alpha.py`, `v5_iab_risk_variants.py`, and `../R/00_setup.R`.
- `WRDS_USER` *(required for WRDS pulls only)*: Your WRDS account username (password via `~/.pgpass` or `%APPDATA%\postgresql\pgpass.conf`). Read by `download/config.py`, `download/07c_ibes_detail.py`, and `x_crspmf_monthdated_pull_2015_2024.py`.
- `WRDS_STORE` *(required only for `x_crspmf_monthdated.py`)*: Local WRDS parquet archive containing CRSP mutual fund holdings (2009--2014), CRSP daily returns (2009--2024), and S&P 500 membership.
- `CRSPMF_AGG_DIR` *(optional)*: Output directory for `x_crspmf_monthdated_pull_2015_2024.py` (defaults to `$WRDS_STORE/Fund_Holdings/CRSP_MutualFunds/agg`).

Python requirements (Python >= 3.11): `pandas`, `numpy`, `pyarrow`, `sqlalchemy`, `psycopg2` (see `../requirements.txt`).

---

## 3. Stored Alpha Units and Reporting Calibration

The build layer stores monthly unit-risk-aversion (`gamma = 1`) inversion indexes in alpha columns (`alpha`, `alpha_fac`, `alpha_idio`, and `gp_alpha_panel.alpha`). Standardized regressions are invariant to a common positive scale. Published raw-unit tables apply the shared illustrative calibration `ALPHA_GAMMA` once and the separate annualization factor `ALPHA_ANN = 12` in `../R/00_alpha_calibration.R`. Do not multiply stored parquet columns by either constant. See [../calibration/README.md](../calibration/README.md) for derivation and provenance.

---

## 4. Execution Order

### Step 1: WRDS Downloads (`download/`, manual)

Because WRDS requires interactive Duo two-factor authentication, downloads are not triggered automatically by `run_build.py`. Run the pull scripts individually (or via `download/pull.py`):

| Script | Pulls |
|---|---|
| `download/02_mflinks.py` | MFLINKS (`mflink1`, `mflink2`) |
| `download/03_crsp_mf.py` | CRSP mutual-fund headers, TNA, returns, and maps |
| `download/04_crsp_stock.py` | CRSP monthly stock file (`msf`), `stocknames`, `msedelist`, `msi` |
| `download/05_compustat.py` | Compustat annual fundamentals (`funda`, `company`) |
| `download/06_ccm_ff.py` | CRSP-Compustat link (`ccmxpf_lnkhist`) and Fama-French factors |
| `download/07_ibes.py` | IBES summary files (`statsumu_epsus`, `ptgsumu`, `recdsum`, `ibcrsphist`) |
| `download/07b_ibes_actuals.py` | IBES reported EPS actuals (`actu_epsus`) |
| `download/07c_short_interest.py` | Compustat short interest (`sec_shortint`, from 2006) |
| `download/07c_ibes_detail.py` | IBES analyst-level detail files (for `tab:analyst_level`, `tab:analyst_origin`) |
| `download/08_tr_s12.py` | Thomson-Reuters / LSEG s12 mutual-fund holdings |
| `download/99_verify.py` | Row-count and integrity checks on downloaded files |
| `x_crspmf_monthdated_pull_2015_2024.py` | Server-aggregated CRSP MF holdings report months and entries (2015--2024) |
| `p03_daily_announcement_windows.py` | Daily CRSP turnover windows (`[-45, +60]` calendar days around IBES announcements) -> `build/daily_ann_windows_long.parquet` |

### Step 2: Panel Construction (`run_build.py`)

Run the master build driver from `replication/build/`:

```bash
python run_build.py --dry-run      # inspect stages without running
python run_build.py                # build all 20 offline core panels (skips existing)
python run_build.py --all          # include month-dated and robustness variant panels
python run_build.py --force        # rebuild from scratch
```

| Stage | Script | Output(s) | Description |
|---|---|---|---|
| Core 1 | `b01_crosswalk.py` | `build/xwalk_ncusip.parquet`, `build/xwalk_cusip.parquet` | Quarterly CUSIP-to-PERMNO crosswalk (`ncusip` primary, header `cusip` backup) |
| Core 2 | `b02_s12_weights.py` | `build/holdings_weights.parquet` | Sammon-Shim `rdate` cleaning, 3-month filing-lag cap, 80% match-share screen, CRSP-priced weights |
| Core 3 | `b03_spells.py` | `build/holdings_panel.parquet`, `build/stock_qret.parquet` | Report-time spells with one-report gap bridging; delisting-adjusted quarterly returns and market weights |
| Core 4 | `b04_active_weight.py` | `build/active_panel.parquet` | Buy-and-hold weights (`w_passive`) and active weights (`active_w = w - w_passive`) |
| Core 5 | `f01_factor_betas.py` | `build/factor_betas.parquet`, `build/factor_cov.parquet` | Rolling 60-month (min 24) Fama-French-Carhart betas, idiosyncratic variance, and factor covariance |
| Core 6 | `f02_invert_alpha.py` | `build/alpha_panel.parquet` | Best-Ideas inversion (`alpha`, `alpha_fac`, `alpha_idio`) for positive holdings (HELD) |
| Core 7 | `f03_expand_universe.py` | `build/alpha_panel_A.parquet`, `build/alpha_panel_B.parquet`, `build/fund_sfa.parquet` | Koijen-Yogo investment universes: Option A (past 11 quarters, baseline) and Option B (`[t-11, t+11]`) |
| Core 8 | `g01_gp_lambda.py` | `build/gp_lambda.npy` | Garleanu-Pedersen trading speed `lambda` |
| Core 9 | `g02_gp_alpha.py` | `build/gp_alpha_panel.parquet` | Inertia-free perceived alpha on the GP aim portfolio |
| Core 10 | `h01_ibes_signals.py` | `build/ibes_signals.parquet` | `PTIR`, `REC`, `FEPS`, `EPS_REV` (same-`fpedats`, split-adjusted), and `DISP` |
| Core 11 | `h02_earnings_surprise.py` | `build/earnings_surprise.parquet` | Quarterly `abs_sue` (`fpi=6` pre-announcement consensus, pre-announcement month-end price, `[0,1]` clip) |
| Core 12 | `m01_xwalk_morningstar.py` | `manager/xwalk_ms_crsp.parquet` | Morningstar share-class to CRSP (`cusip8` primary, `ticker` backup) and MFLINKS `wficn` |
| Core 13 | `m02_manager_careers.py` | `manager/manager_spells.parquet`, `manager/manager_careers.parquet` | Parsed dated manager tenure spells and career summaries |
| Core 14 | `m03_manager_fund_quarter.py` | `manager/manager_fund_quarter.parquet` | Named manager-fund-quarter panel (team labels dropped; `mflink2` `fdate` padded +/- 4 quarters) |
| Core 15 | `p01_stock_turnover.py` | `build/stock_turnover.parquet` | Quarterly share turnover (with Gao-Ritter NASDAQ deflator) and dollar volume |
| Core 16 | `p02_stock_rvol.py` | `build/stock_rvol.parquet` | Trailing and forward 12-month realized volatility (min 8 monthly returns) |
| Core 17 | `xb_compustat_panel.py` | `build/comp_chars.parquet` | Book equity and book debt (CCM link, 6-month reporting lag) |
| Core 18 | `xb_ibes_coverage.py` | `build/ibes_coverage.parquet` | Number of analysts covering each stock-quarter |
| Core 19 | `xb_short_interest.py` | `build/short_interest.parquet` | Short-interest ratio (`sec_shortint` scaled by CRSP `shrout`, from 2006) |
| Core 20 | `xb_liquidity.py` | `build/liquidity.parquet` | Quarterly Amihud illiquidity (`illiq`), log dollar volume, return dispersion, and turnover from CRSP `msf` |
| Month-dated | `x_crspmf_monthdated.py` | `build/crspmf_report_months.parquet`, `crspmf_pair_entries.parquet`, `crsp_monthly_logret.parquet`, `sp500_list.parquet` | Month-dated fund entries (2009--2024), monthly CRSP log returns, and S&P 500 list |
| Variants | `rb_belief_variants.py`, `v5_iab_benchmark_alpha.py`, `v5_iab_risk_variants.py` | `derived/v5_iab/*` | Alternative factor models (CAPM to 6-factor), own-history risk, and prospectus/category benchmarks (`tab:rb_belief`, `tab:rb_universe`) |

### Step 3: Verify Built Panels (`verify_build.py`)

```bash
python verify_build.py
```

Compares every raw store and built panel in `MF_DATA_ROOT` against the benchmark counts, quarter spans, and summary statistics documented in [DATA_MANIFEST.md](DATA_MANIFEST.md).
