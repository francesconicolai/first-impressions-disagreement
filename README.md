# First Impressions and the Origins of Disagreement: Evidence from the Mutual Fund Industry

Replication package for the empirical results (main text and Internet Appendix).

**Authors:** Francesco Nicolai & Simona Risteska

---

## Quick Start for Replicators

Every script reads its data paths and WRDS account from environment variables (no personal paths or credentials are hardcoded):

```bash
# macOS / Linux (bash/zsh)
export MF_DATA_ROOT="/path/to/your/MF_Learning_data"   # required for build/ and R/
export WRDS_USER="your_wrds_username"                  # required only for WRDS downloads
export WRDS_STORE="/path/to/your/WRDS_archive"         # optional: only for x_crspmf_monthdated.py
```

```powershell
# Windows (PowerShell)
$env:MF_DATA_ROOT = "D:\Data\MF_Learning"
$env:WRDS_USER    = "your_wrds_username"
$env:WRDS_STORE   = "D:\WRDS"
```

1. **Pull raw data** (requires WRDS subscription + `~/.pgpass` and a Morningstar Direct export; see [build/README.md](build/README.md)): run the scripts in `build/download/`.
2. **Build analysis panels** (Python):
   ```bash
   python build/run_build.py          # builds all 21 core panels (skips existing)
   python build/verify_build.py       # verifies counts and summary stats against build/DATA_MANIFEST.md
   ```
3. **Run all exhibits** (R + C++):
   ```bash
   Rscript R/run_all.R                # produces every LaTeX table and PDF/PNG figure
   python check_paper_sync.py         # verifies 0 drift against the manuscript
   ```

---

## 1. Overview

The package recovers mutual-fund managers' *perceived* expected returns by inverting
their equity holdings, and uses them to establish three things:

1. **Beliefs anchor to first impressions.** A manager's perceived alpha for a stock
   anchors to the return experienced at the *first purchase* of it (primacy); the
   recent return is the common reaction (recency). The first impression is a property
   of the **manager** -- it travels with them across funds.
2. **First impressions are the origin of disagreement.** Heterogeneity in *when* each
   manager first bought a stock generates cross-manager dispersion in beliefs, a source
   distinct from and larger than analyst-forecast dispersion.
3. **That disagreement has consequences.** It is non-fundamental -- it forecasts
   future realized volatility but not earnings surprises, while analyst dispersion does
   the reverse. It drives trading volume, as managers who bought a stock at different
   times trade against one another. Both the volume and the volatility results are
   unchanged when the dispersion is computed only over anchor windows complete before
   the measurement date, so they are fully predetermined. On prices the same
   predetermination is a diagnostic: a sort on the *contemporaneous* dispersion within
   short-sale-constrained stocks (falling ownership breadth) produces a large
   Miller-style four-factor alpha that vanishes on the predetermined measure,
   identifying that alpha as an artifact of measurement timing, not overpricing of
   disagreement.

The workflow has **two layers**:

- **`build/`** (Python) constructs the analysis panels from WRDS, Morningstar Direct,
  and the Cookson-Niessner StockTwits panel via `build/run_build.py`. Requires a
  WRDS account and a Morningstar Direct export. Run once and verify against
  `build/DATA_MANIFEST.md` using `python build/verify_build.py`.
- **`R/`** (R + C++) reads those panels and produces every table (LaTeX) and figure
  (PDF/PNG) via `R/run_all.R`. This is the layer a reader runs to reproduce the
  exhibits; it needs only the built panels, not WRDS.

Table 1 also reports descriptive statistics for the exact matched disagreement
sample, including dispersion in first-purchase dates and elapsed time since
history completion. Run `R/run_matched_summary.R` to reproduce these additions
for A, HELD, and B and refresh the table fragments. The sample, timing definitions,
weighting, and verification checks are documented in
[`output/matched_summary/README.md`](output/matched_summary/README.md).

Anyone with the data listed in section 4 can reproduce the exhibits exactly.

---

## 2. Requirements

- **R >= 4.5** with: `data.table`, `arrow`, `fixest`, `ggplot2`, `patchwork`,
  `scales`, `dplyr`, `Rcpp`, `Matrix` (plus a C++ compiler such as Rtools on
  Windows or `g++` on Linux/macOS to compile the five `.cpp` simulation kernels
  in `R/`). (Figures use `cairo_pdf`.)
- **Python >= 3.11** (build layer only) with: `pandas`, `numpy`, `pyarrow`,
  `sqlalchemy`, `psycopg2`.
- **WRDS account** with access to CRSP, Compustat, IBES, Thomson-Reuters mutual funds,
  MFLINKS, and the Fama-French library.
- **Morningstar Direct** (or an equivalent export) for the manager-career data; see
  section 4.2. The manager-level results (Exhibit 3, parts of 5-6, appendix A5-A8)
  require it; the fund-level results (Exhibits 1, 2, 4, 7 and appendix A1-A4, A7) do
  not.

---

## 3. Directory layout

```
replication/
  README.md
  build/                         Python: WRDS + Morningstar -> analysis panels
    README.md                    AER-style Data Availability Statement and build runbook
    DATA_MANIFEST.md             exact row counts, spans, and summary stats for all inputs/panels
    run_build.py                 master build driver (--dry-run, --force, --all)
    verify_build.py              verifies local build against DATA_MANIFEST.md
    download/                    WRDS pulls (config.py, wrds_io.py, 02..08,
                                 07b actuals, 07c short interest & IBES detail, 99_verify)
    build_io.py
    b01_crosswalk.py .. b04_active_weight.py      base holdings/return panels
    f01_factor_betas.py, f02_invert_alpha.py      Best-Ideas inversion -> alpha_panel (held positions)
    f03_expand_universe.py                        zero-weight universe rows -> alpha_panel_A (baseline), alpha_panel_B
    g01_gp_lambda.py, g02_gp_alpha.py             Garleanu-Pedersen inertia-free belief
    h01_ibes_signals.py, h02_earnings_surprise.py IBES analyst signals, earnings surprise
    m01_xwalk_morningstar.py .. m03_manager_fund_quarter.py   manager-career panel
    p01_stock_turnover.py, p02_stock_rvol.py      CRSP turnover and realized volatility
    p03_daily_announcement_windows.py             CRSP daily windows around earnings announcements
    xb_compustat_panel.py, xb_ibes_coverage.py, xb_short_interest.py, xb_liquidity.py
                                                  stock-characteristic panels (summary, robustness)
    x_crspmf_monthdated*.py                       month-dated CRSP MF entries (2009-2024)
    rb_belief_variants.py, v5_iab_*.py            alternative factor/risk/benchmark belief variants
  R/
    00_setup.R                   config, helpers, theme, LaTeX table builder
    00_alpha_calibration.R       shared raw-alpha reporting conversions
    regenerate_alpha_calibration.R   affected exhibits, sequential A/HELD/B
    bR1_manager_belief_panel.R   derived: solo manager x stock x quarter belief frame
    bR2_disagreement_panel.R     derived: stock-quarter disagreement aggregates
    data_construction_stats.R, summary_stats.R      sample counts; summary statistics
    01_beliefs_validated.R .. 11_conditional_miller.R   MAIN exhibits
    a1_raw_weights.R .. a43_month_profile.R   APPENDIX exhibits (older layout for several)
    v5_main_*.R, v5_iab_* .. v5_iae_*.R      V_Revision_5 generators (main, IA B-E)
    run_all.R
  check_paper_sync.py            fragment-vs-manuscript comparison (section 6)
  calibration/                   reproducible common gamma, provenance, and TeX macros
  output/
    tables/   (.tex)             LaTeX-ready booktabs tables
    figures/  (.pdf, .png)       publication figures
    tables_not_in_paper/         fragments older scripts write that the paper does not use
```

---

## 4. Data you need (read this carefully)

Set the **single data root** via the `MF_DATA_ROOT` environment variable (or edit
the fallback defaults in `build/build_io.py`, `build/download/config.py`, and
`R/00_setup.R`); set `WRDS_USER` for WRDS downloads. `PKG_ROOT` resolves to this
package automatically and can be overridden with `MF_PKG_ROOT`. Everything is read
from and written under `MF_DATA_ROOT`. See `build/README.md` for the full Data
Availability Statement and `build/DATA_MANIFEST.md` for exact row counts and summary
statistics of every raw store and built panel.

### 4.1 From WRDS (pulled by `build/download/`)

| Source | WRDS tables | Used for |
|---|---|---|
| **MFLINKS** | `mfl` (mflink1: crsp_fundno->wficn; mflink2: wficn->Thomson fundno) | fund-identifier crosswalk |
| **CRSP Mutual Funds** | `crsp_q_mutualfunds.fund_hdr`, `fund_style`, `fund_fees`, `monthly_tna_ret_nav`, `fund_summary`, `portnomap`, `crsp_portno_map` | fund headers (CUSIP/ticker/manager), TNA/returns |
| **CRSP Stock** | `crsp_a_stock.msf` (monthly stock file: ret, prc, vol, shrout), `stocknames`, `msedelist`, `msi` | stock returns, market cap, **volume**, delisting |
| **Compustat** | `comp.funda`, `comp.company`, `comp.sec_shortint` | fundamentals (book equity and debt, for market leverage and book-to-market; short interest from 2006) |
| **CRSP-Compustat link** | `crsp_a_ccm.ccmxpf_lnkhist` | permno-gvkey link |
| **Fama-French** | `ff.factors_monthly` (+ `fivefactors_monthly`, `liq_ps`) | factor model, four-factor alphas |
| **IBES** | `ibes.statsumu_epsus` (FY1 + quarterly EPS consensus), `ibes.actu_epsus` (reported EPS actuals), `ibes.ptgsumu` (price targets), `ibes.recdsum` (recommendations), `wrdsapps_link_crsp_ibes.ibcrsphist` (IBES-CRSP link) | analyst signals, analyst-forecast dispersion, and the realized earnings surprise (fundamental news) |
| **Thomson-Reuters s12** | `tr_mutualfunds.s12names`, `s12type1` | mutual-fund equity **holdings** |

The connection (host `wrds-pgdata.wharton.upenn.edu:9737`) and column sets are in
`build/download/config.py` and `wrds_io.py`; edit the username there. Date window:
1980 through 2025 (`config.YEAR_END`). The CRSP `msf` file (with `vol` and `shrout`)
is required for the turnover and volatility panels (`p01`, `p02`).

### 4.2 From Morningstar Direct (manual export)

The manager-career data come from a **survivorship-free Morningstar Direct export** of
the US open-end universe, saved as a single parquet at
**`<DATA_ROOT>/morningstar/morningstar_funds.parquet`** with at least these columns:

| Column | Contents |
|---|---|
| `SecId`, `FundId` | Morningstar share-class and fund identifiers |
| `Name` | fund name |
| `CUSIP`, `Ticker` | share-class identifiers (the link to CRSP) |
| `US Category Group`, `Active/Passive Strategy Type` | universe screen |
| `Manager History` | **dated tenure spells**, format `"[YYYY-MM-DD -- YYYY-MM-DD] Name; ..."` (open end = still active) -- the source of manager-fund-time |

Export the **whole** universe including **obsolete/dead** funds (do not restrict to
the surviving snapshot), so that careers are survivorship-free. Manager History is
populated on ~96% of dead funds in our pull. The crosswalk in `m01` maps Morningstar
CUSIP[:8] -> CRSP -> Thomson s12, so the careers attach to the holdings panel.

*Coverage caveat (matters for exact numbers):* the MFLINKS link resolves a named
manager for about 47% of the diversified belief fund-quarters (see the sample-
construction table from `data_construction_stats.R`), higher among larger,
longer-lived domestic funds and lower in the early years and among small funds. The
manager-level samples are therefore a coverage subset; the printed counts and
t-statistics are conditional on this link rate.

### 4.3 Fama-French-Carhart factors

`build/download/06_ccm_ff.py` pulls `ff.factors_monthly`; the R layer expects them at
`<DATA_ROOT>/ff/factors_monthly.parquet` with columns `date, mktrf, smb, hml, umd`.

### 4.3 Public social-media disagreement data (download)

The external-benchmark table (`a23`) uses the daily firm-level StockTwits disagreement
data posted publicly by Cookson and Niessner (2020 JF; 2023 WP) at
https://marinaniessner.com/data.html. Download the RData file and place it at
`<DATA_ROOT>/external/cookson/CooksonNiessner_Disagreement.RData`. Cite both papers when
using these data. The file is permno-day; the script builds quarterly aggregates over
days with at least two stamped messages.

---

## 5. How to run

**Step 1 -- WRDS pulls** (in `build/download/`): set `WRDS_USER` in `config.py` (the
password comes from a standard pgpass file via `PGPASSFILE`), then
run `02_mflinks.py` ... `08_tr_s12.py` (and `99_verify.py` to QC). This includes
`07_ibes.py` (consensus, price targets, recommendations), `07b_ibes_actuals.py`
(reported EPS actuals, for the earnings surprise), and `07c_short_interest.py`
(`comp.sec_shortint`, short interest from 2006). Place the Morningstar export at
`<DATA_ROOT>/morningstar/morningstar_funds.parquet`.

**Step 2 -- base panels** (in `build/`): run in order
`b01 -> b02 -> b03 -> b04`, then `f01 -> f02 -> f03`, then `h01 -> h02`, then `g01 -> g02`.
Produces `alpha_panel` (held positions), `alpha_panel_A` and `alpha_panel_B` (the
investment-universe panels with zero-weight rows, section 5.1), `active_panel`,
`gp_alpha_panel`, `stock_qret`, `factor_betas`, `ibes_signals`, `earnings_surprise`.

### 5.1 The investment universe: baseline and robustness (2026-09-15)

The Best-Ideas inversion recovers a belief only for stocks a fund holds. Conditioning on
holding drops the extensive margin: a fund that sold a stock reveals a belief about it
too (a zero weight). Following Koijen and Yogo (2019), `f03_expand_universe.py` adds,
for every fund-quarter, the stocks in the fund's investment universe that it does not
hold, with `w = 0`, inverted with the same formula as `f02` (the fund's active factor
exposure is unchanged by zero-weight names, so nothing is re-estimated; the script
validates its recomputed factor component against the stored one). Three variants:

| `MF_UNIVERSE` | Panel | Universe | Role |
|---|---|---|---|
| `A` (default) | `alpha_panel_A` | stocks held in the past 11 quarters | **baseline: every exhibit** |
| `B` | `alpha_panel_B` | stocks held within 11 quarters before or after (look-ahead) | robustness |
| `HELD` | `alpha_panel` | positive weights only | robustness (the earlier draft's panels) |

`R/00_setup.R` reads the variable, redirects `read_panel("alpha_panel")` to the
variant, and attaches a logical `held` column in every case. Derived panels are built
per universe (`derived/manager_belief_panel_A.parquet`, `disagreement_panel_A.parquet`,
`_B`, and the unsuffixed files for `HELD`), and the outputs go to `output/tables` and
`output/figures` for the baseline and to `output/tables_b`, `output/tables_held` (and
the matching figure folders) for the robustness universes:

```
cd R
Rscript run_all.R                      # baseline, universe A
MF_UNIVERSE=B    Rscript run_all.R     # robustness: look-ahead universe
MF_UNIVERSE=HELD Rscript run_all.R     # robustness: held positions only
```

Conventions that make the three runs comparable:

- **Belief scale.** Perceived alpha is winsorized at the 0.5 and 99.5 percentiles of the
  *held* distribution and standardized by the held mean and standard deviation in every
  universe (`std_alpha()` in `00_setup.R`), so a loading is always "standard deviations
  of held beliefs per standard deviation of the regressor". Under `HELD` this is the
  global standardization of the earlier draft.
- **First purchase.** `first_ever` is the fund's first *held* quarter of the stock; a
  zero-weight row inherits the date of the position it follows (or, under `B`,
  precedes). `add_first_impression()` applies this rule whenever the `held` flag exists.
- **Held-only by construction.** Anything that needs a position keeps `held == TRUE`
  in every universe and says so in its notes: portfolio weights and drift (`01`,
  `a1`, `a9`), holding spells and the serial-position curve (`07`, `12`, `a7`, `a14`,
  `a28`, `a30`, `a13`), active trades (`04`, `09`, `a21`, `a23`, `a11`), the inertia-free
  GP belief (the GP column of `02`, `a2`, `a3`, `a2b`), belief revisions (`a12`, `a22`),
  position age (`a25`), ownership breadth (`11`, `a26`, `summary_stats`), and the
  manager-carried tests that use the position-entry return (`03`, `a5`, `a6b-d`), which
  is missing on zero rows. Manager-level panels and the disagreement panel include the
  zero-weight rows: a stock-quarter's managers are those with the stock in their
  universe, and `n_mgr_held` counts the current holders.

**Step 3 -- manager panel and prep** (in `build/`): run `m01 -> m02 -> m03`
(manager x fund x quarter), and `p01`, `p02` (turnover, realized volatility).

**Step 3b -- stock-characteristic panels** (in `build/`): run `xb_compustat_panel.py`
(`comp_chars`: market leverage and book-to-market via the CRSP-Compustat link, with a
six-month reporting lag), `xb_ibes_coverage.py` (`ibes_coverage`: the number of
analysts), and `xb_short_interest.py` (`short_interest`: the short-interest ratio).
These feed the main-text summary table (`summary_stats.R`) and the consequence-
robustness exhibit (`a11_consequences_robust.R`); the headline results do not depend
on them.

**Step 4 -- everything in R** (in `R/`):
```
cd R
Rscript run_all.R
```
`run_all.R` sets the paths, builds the two derived panels (`bR1`, `bR2`), runs
the main and appendix scripts (Step 2), then the V_Revision_5 exhibit generators
(`v5_*.R`, Step 3, each block in the investment universe it names), and finally
sets aside fragments the manuscript does not use (Step 4). Outputs land in
`output/tables/*.tex` and `output/figures/*.{pdf,png}`. Each script is also
runnable on its own (set `MF_UNIVERSE` for the HELD scripts).

The permutation placebo for the origin of disagreement (Internet Appendix
`tab:placebo`) is now produced by `v5_iad_placebo.R` (1,000 within-quarter,
within-manager-count shuffles computed from sufficient statistics in C++, seed 1)
and runs in the default pipeline. The older `a10_placebo.R` (about 17 hours)
and its `FULL_PLACEBO` switch are no longer called by `run_all.R`
(2026-09-25). All simulations and permutations in the paper use at least 1,000
draws with fixed seeds.

Set the data path once, in `R/00_setup.R` (`DATA_ROOT`). The R layer needs only the
built panels -- no WRDS, no Python.

**Step 5 -- belief-measure robustness** (optional, appendix Table IA.3; heavy). This
sub-pipeline re-inverts the belief under alternative factor models and inertia
parameters. The re-inversion is slow, so `run_all` does not build it. Run
`python build/rb_belief_variants.py` (re-inverts under CAPM/FF3/FF4/FF5/FF6 and a
`lambda` sweep, writing `build/robust/*.parquet`). Once those variant beliefs
exist, `run_all.R` picks them up automatically -- it runs `rb_robustness.R`
(re-estimates the primacy and disagreement loadings for each variant, plus the
differential-risk-aversion treatments) and `rb_table.R` (writes
`output/tables/ta_belief_robustness.tex`) at the end of the run, and skips them
with a pointer if the variant beliefs are absent. To (re)build just the table,
run `Rscript R/rb_robustness.R` then `Rscript R/rb_table.R`.

---

## 6. Results map

*Synchronized with `Paper/Current/First_Impressions.tex` (formerly `V_Revision_5`) on 2026-12-10.
Refer to exhibits by their LaTeX `Label` column (exhibit numbers in the compiled PDF
shifted by one after `tab:entry_disag` was added on 2026-11-04). Shipped tables are caption-free fragments: each
`output/tables/*.tex` starts with a `% label: tab:...` comment and contains the
tabular block alone; the paper carries the float, caption and label. The
"Script" column is the last script in `run_all.R` that writes the file (several
older scripts earlier in the run still write the same file name in an older
layout and are overwritten by the `v5_*` generators in Step 3). Step 4 of
`run_all.R` moves any fragment whose label is not in the manuscript to
`output/tables_not_in_paper/`. Run `python check_paper_sync.py` after any
regeneration: it compares every number and row in both directions and should
report "0 exhibit(s) drifted, 0 unused/ungenerated". Pass a label
(`python check_paper_sync.py tab:primacy`) to check one exhibit.*

| Exhibit | Label | Output file | Script | Title |
|---|---|---|---|---|
| Table IA.1 | `tab:gp_lambda` | `ta30_gp_lambda.tex` | `a30_gp_lambda.R` | Estimating the trading speed |
| Table IA.2 | `tab:construction` | `t0_construction.tex` | `data_construction_stats.R` | Sample construction and coverage |
| Table IA.3 | `tab:rb_belief` | `ta_belief_robustness.tex` | `v5_iab_rb_belief.R` | Robustness of the belief measure |
| Table 1 | `tab:validation` | `t01_validation.tex` | `v5_main_validation.R` | Portfolio weights and recovered beliefs |
| Table IA.4 | `tab:rb_universe` | `ta_rb_universe.tex` | `v5_iab_rb_universe.R` | Fund-specific benchmarks, eligible zeros, and the risk model |
| Table 2 | `tab:summary` | `t0_summary.tex` | `v5_main_summary.R` | Summary statistics |
| Table IA.5 | `tab:magnitudes` | `t_magnitudes.tex` | `v5_iab_magnitudes.R` | Economic magnitudes of the main first-impression estimates |
| Table IA.6 | `tab:recency` | `t02_recency.tex` | `v5_iab_recency.R` | Perceived alpha and the recent return |
| Table 3 | `tab:primacy` | `t02_primacy.tex` | `v5_main_primacy.R` | Perceived alpha and the first-impression return |
| Figure IA.1 | `fig:learncurve` | `f_learning_buckets.pdf` | `12_learning_curve_buckets.R` | Serial-position curve in perceived alpha |
| Table IA.7 | `tab:learncurve` | `t_learning_buckets.tex` | `12_learning_curve_buckets.R` | Belief loadings across the holding spell |
| Table 4 | `tab:timing` | `t14_timing.tex` | `14_selection_timing.R` | The anchor is set at entry dates the manager did not choose |
| Figure IA.2 | `fig:kbuckets` | `fa_learning_kbuckets.pdf` | `a14_learning_curve_kbuckets.R` | Serial-position curve with finer segmentation |
| Table IA.8 | `tab:weightfit` | `ta28_weighting_fit.tex` | `a28_weighting_fit.R` | First impressions under monotone experience weighting |
| Table IA.9 | `tab:levelslope` | `t04_level_slope.tex` | `04_level_slope.R` | Trading response to news by fund anchoring |
| Figure IA.3 | `fig:levelslope` | `f04_level_slope.pdf` | `04_level_slope.R` | Trading response to news by anchoring quintile |
| Table IA.10 | `tab:overreact` | `ta12_overreaction.tex` | `v5_iab_updating.R` | Belief revisions and subsequent forecast errors |
| Table 5 | `tab:carried` | `t03_manager_carried.tex` | `v5_main_carried.R` | Manager-carried first impression |
| Table IA.11 | `tab:confirmatory` | `ta22_confirmatory.tex` | `v5_iab_updating.R` | Belief responses to contradictory news |
| Figure IA.4 | `fig:learning` | `f07_learning_curve.pdf` | `a13_mechanism_sim.R` | Portfolio weight and updating gain by holding age |
| Table 6 | `tab:twobook` | `t_twobook.tex` | `v5_main_twobook.R` | Two books run by the same manager |
| Figure IA.5 | `fig:sim` | `fa13_mechanism_sim.pdf` | `a13_mechanism_sim.R` | Simulated updating gains under mechanical and learning benchmarks |
| Table 7 | `tab:mgrtypes` | `t_mgrtypes.tex` | `v5_main_mgrtypes.R` | Managers differ in how they anchor |
| Table IA.12 | `tab:cost` | `ta9_cost.tex` | `v5_iab_cost.R` | Returns to anchor-implied portfolio tilts |
| Table IA.13 | `tab:cost_domain` | `ta9_cost_domain.tex` | `v5_iab_cost.R` | Returns to the first-impression tilt by analyst coverage and size |
| Table IA.14 | `tab:a2_robustness` | `ta2_robustness.tex` | `a2_robustness.R` | Robustness of the first-impression loading |
| Figure 1 | `fig:disagorigin` | `f05_disagreement_origin.pdf` | `v5_main_disagorigin.R` | Belief dispersion and first-impression dispersion |
| Table 8 | `tab:disagorigin` | `t05_disagreement_origin.tex` | `v5_main_disagorigin.R` | Belief dispersion and first-impression dispersion |
| Table IA.15 | `tab:a2c_holdings` | `ta2c_holdings_screen.tex` | `a2_robustness.R` | First-impression loading across holdings screens |
| Figure IA.6 | `fig:speccurve` | `fa2b_primacy_speccurve.pdf` | `a2b_primacy_speccurve.R` | Specification curve for the first-impression loading |
| Table IA.16 | `tab:post2008` | `ta3_post2008.tex` | `a3_post2008.R` | First-impression loading before and after 2008 |
| Table IA.17 | `tab:init_signals` | `ta_init_signals.tex` | `v5_iac_init_signals.R` | First-impression loading and analyst signals at the fund's first purchase |
| Table IA.18 | `tab:external` | `ta4_external.tex` | `a4_external.R` | First-impression loading and contemporaneous analyst signals |
| Table IA.19 | `tab:external_init` | `ta4b_external_initiation.tex` | `a4b_external_initiation.R` | First-impression loading and analyst signals at initiation |
| Figure 2 | `fig:offsetting` | `f09_offsetting.pdf` | `v5_main_offsetting.R` | Offsetting churn and first-impression dispersion |
| Table IA.20 | `tab:raw_weights` | `ta1_raw_weights.tex` | `a1_raw_weights.R` | Experienced returns, portfolio weights, and perceived alpha |
| Figure 3 | `fig:consequences` | `f06_consequences.pdf` | `v5_main_consequences_fig.R` | Volatility and turnover across disagreement deciles |
| Table 9 | `tab:offsetting` | `t09_offsetting.tex` | `v5_main_offsetting.R` | First-impression dispersion and trading volume |
| Table IA.21 | `tab:constraints` | `ta_constraints.tex` | `v5_iac_constraints.R` | Position limits and constraints |
| Table IA.22 | `tab:riskperception` | `ta_riskperception.tex` | `v5_iac_riskperception.R` | Signed and absolute experienced returns, and the scale-free belief |
| Table 10 | `tab:announcements` | `t10_announcements.tex` | `v5_main_announcements.R` | Disagreement and turnover around earnings announcements |
| Table IA.23 | `tab:factordecomp` | `ta34_factordecomp.tex` | `a34_factor_decomposition.R` | Components of the first-impression return |
| Table IA.24 | `tab:belief_components` | `ta_belief_components.tex` | `v5_iac_belief_components.R` | Components of perceived alpha |
| Table 11 | `tab:noninfo` | `t08_noninformational.tex` | `v5_main_noninfo.R` | Disagreement, future volatility, and earnings news |
| Table IA.25 | `tab:primexp` | `ta8_primacy_experienced.tex` | `a15_primacy_experienced.R` | First-impression loading: experienced returns and placebo purchase dates |
| Table IA.26 | `tab:two_anchors` | `ta7_two_anchors.tex` | `a7_two_anchors.R` | Two primacy anchors within a fund |
| Figure IA.7 | `fig:persistence` | `fa_primacy_persistence.pdf` | `a15_primacy_experienced.R` | Persistence of the first-impression loading |
| Figure IA.8 | `fig:months` | `fa_month_profile.pdf` | `a43_month_profile.R` | Loadings of perceived alpha on the months around the entry month |
| Table IA.27 | `tab:months` | `ta43_months.tex` | `a43_month_profile.R` | The months of the first year |
| Figure IA.9 | `fig:deciles` | `fa_decile_profile.pdf` | `v5_iac_decile_profile.R` | Perceived alpha across deciles of the first-impression return |
| Table IA.28 | `tab:carried_inference` | `ta6b_carried_inference.tex` | `v5_iad_carried.R` | Manager-carried first impression: inference and sample robustness |
| Table IA.29 | `tab:carried_timing` | `ta6d_carried_timing.tex` | `v5_iad_carried.R` | Timing and composition of the manager-carried first impression |
| Table IA.30 | `tab:arrival_domain` | `ta_arrival_domain.tex` | `v5_iad_arrival.R` | Inherited positions dated by the manager's arrival: domain and prior ownership |
| Table IA.31 | `tab:where_terciles` | `t16_where.tex` | `v5_iad_where.R` | First-impression loading by coverage, size, and liquidity at entry |
| Table IA.32 | `tab:carried_leftcensor` | `ta6c_carried_leftcensor.tex` | `v5_iad_carried.R` | Left-censoring of manager and stock histories |
| Table IA.33 | `tab:mgrchar` | `ta8_characteristics.tex` | `a8_mgr_characteristics.R` | First-impression loading by manager experience |
| Table IA.34 | `tab:mgrearnprim` | `ta5_earnings_primacy.tex` | `v5_iad_carried.R` | Manager-carried first impressions in earnings expectations |
| Table IA.35 | `tab:originvar` | `ta_origin_variance.tex` | `v5_iad_origin.R` | Sources of explained variation in belief dispersion |
| Table IA.36 | `tab:origin_robust` | `ta_origin_robust.tex` | `v5_iad_origin.R` | Robustness of the origin-of-disagreement relation |
| Table IA.37 | `tab:placebo` | `ta10_placebo.tex` | `v5_iad_placebo.R` | Permutation placebo for the origin of disagreement |
| Table IA.38 | `tab:placebo_entry` | `t05b_placebo.tex` | `v5_iad_placebo_entry.R` | Random entry dates on the same stock |
| Table IA.39 | `tab:entry_disag` | `ta_entry_disag.tex` | `v5_iad_entry_disag.R` | Disagreement among managers who did not choose their entry dates |
| Table IA.40 | `tab:splitholder` | `ta24_splitholder.tex` | `v5_iad_splitholder.R` | Split-holder tests of the origin-of-disagreement relation |
| Table IA.40 | `tab:weights_vs_beliefs` | `ta_weights_vs_beliefs.tex` | `v5_iad_weights.R` | Dispersion in portfolio weights and in recovered beliefs |
| Table IA.41 | `tab:jiangsun` | `ta_jiangsun.tex` | `v5_iad_weights.R` | Active-weight dispersion across all funds: returns and market outcomes |
| Table IA.42 | `tab:disag_broad` | `ta26_disag_broad.tex` | `v5_iad_disag_broad.R` | First-impression dispersion among eligible and all experienced managers |
| Table IA.43 | `tab:disag_altmeasures` | `ta27_disag_altmeasures.tex` | `v5_iad_disag_broad.R` | Alternative measures of first-impression dispersion |
| Table IA.44 | `tab:socialmedia` | `ta23_external.tex` | `v5_iad_socialmedia.R` | First-impression dispersion and social-media disagreement |
| Table IA.45 | `tab:analyst_level` | `ta_analyst_level.tex` | `v5_iad_analyst.R` | Analysts' stated beliefs and the return after coverage initiation |
| Table IA.46 | `tab:analyst_origin` | `ta_analyst_origin.tex` | `v5_iad_analyst.R` | Dispersion of analysts' stated beliefs and of their first impressions |
| Table IA.47 | `tab:horizon` | `ta25_horizon.tex` | `v5_iad_horizon.R` | Investment horizons and disagreement |
| Table IA.48 | `tab:share_offset` | `ta21_share_based_trade.tex` | `v5_iae_share_offset.R` | Share-based measures of offsetting trade |
| Table IA.49 | `tab:cons_robust` | `ta11_consequences_robust.tex` | `v5_iae_cons_robust.R` | Robustness of disagreement and its market consequences |
| Table IA.50 | `tab:gains_risk` | `ta_gains_risk.tex` | `v5_iae_gains_risk.R` | Purchase-price gains, volatility controls, and within-stock comparisons |
| Table IA.51 | `tab:miller` | `t11_miller.tex` | `v5_iae_miller.R` | Disagreement, short-sale constraints, and subsequent returns |
| Table IA.52 | `tab:miller_reg` | `t11_miller_reg.tex` | `v5_iae_miller.R` | Subsequent returns on first-impression dispersion and declining breadth |
| Table IA.53 | `tab:main_universe_comparison` | `ta_main_universe_comparison.tex` | `v5_iae_universe_comparison.R` | Main results with and without zero positions |
| Table IA.54 | `tab:twobook_held` | `ta_twobook_held.tex` | `v5_iae_held_books.R` | Two books run by the same manager: positive positions |
| Table IA.55 | `tab:carried_held` | `ta_carried_held.tex` | `v5_iae_held_books.R` | Manager-carried first impression: positive positions |
| Table IA.56 | `tab:validation_held` | `ta_validation_held.tex` | `v5_iae_held_validation.R` | Portfolio weights and recovered beliefs: positive positions |
| Table IA.57 | `tab:summary_held` | `ta_summary_held.tex` | `v5_iae_held_summary.R` | Summary statistics: positive positions |
| Table IA.58 | `tab:primacy_held` | `ta_primacy_held.tex` | `v5_iae_held_primacy.R` | Perceived alpha and the first-impression return: positive positions |
| Table IA.59 | `tab:recency_held` | `ta_recency_held.tex` | `v5_iae_held_primacy.R` | Perceived alpha and the recent return: positive positions |
| Table IA.60 | `tab:disagorigin_held` | `ta_disagorigin_held.tex` | `v5_iae_held_origin.R` | Belief dispersion and first-impression dispersion: positive positions |
| Table IA.61 | `tab:originvar_held` | `ta_originvar_held.tex` | `v5_iae_held_origin.R` | Sources of explained variation in belief dispersion: positive positions |
| Figure IA.10 | `fig:disagorigin_held` | `held_f05_disagreement_origin.pdf` | `v5_iae_held_origin.R` | Belief dispersion and first-impression dispersion: positive positions |
| Table IA.62 | `tab:offsetting_held` | `ta_offsetting_held.tex` | `v5_iae_held_consequences.R` | First-impression dispersion and trading volume: positive positions |
| Table IA.63 | `tab:announcements_held` | `ta_announcements_held.tex` | `v5_iae_held_consequences.R` | Disagreement and turnover around earnings announcements: positive positions |
| Figure IA.11 | `fig:offsetting_held` | `held_f09_offsetting.pdf` | `v5_iae_held_consequences.R` | Offsetting churn and first-impression dispersion: positive positions |
| Figure IA.12 | `fig:consequences_held` | `held_f06_consequences.pdf` | `v5_iae_held_consequences.R` | Volatility and turnover across disagreement deciles: positive positions |
| Table IA.64 | `tab:noninfo_held` | `ta_noninfo_held.tex` | `v5_iae_held_consequences.R` | Disagreement, future volatility, and earnings news: positive positions |
| Table IA.65 | `tab:cons_robust_held` | `ta11_consequences_robust_held.tex` | `v5_iae_cons_robust.R` | Robustness of disagreement and its market consequences: positive positions |
| Table IA.66 | `tab:miller_held` | `t11_miller_held.tex` | `v5_iae_miller.R` | Disagreement, short-sale constraints, and subsequent returns: positive positions |
| Table IA.67 | `tab:miller_reg_held` | `t11_miller_reg_held.tex` | `v5_iae_miller.R` | Subsequent returns on first-impression dispersion and declining breadth: positiv |

Inputs built outside R: `build/x_crspmf_monthdated.py` (month-dated entries,
2009-2024; the 2015-2024 years come from the server-side aggregates written by
`build/x_crspmf_monthdated_pull_2015_2024.py`), `build/v5_iab_benchmark_alpha.py`
and `build/v5_iab_risk_variants.py` (belief-robustness inputs). Numbers cited
only in the text: `reliability.R` (split-window reliability) and
`v5_iab_confirm_perm.R` (the 1,000-draw within-cell permutation p-value for
Table IA.11, written to `output/v5_iab/confirm_permutation.csv`).

## 7. Notes on exact reproduction

- **Sample screens** (set in `R/00_setup.R`): diversified equity funds with 10-499
  holdings (`MIN_HOLD`, `MAX_HOLD`); disagreement measured on stock-quarters held by
  at least `MIN_MGR = 3` managers; the 2008 split at `POST`.
- **Inference**: two-way clustering throughout (stock and quarter, or stock and
  manager for the carried tests). Perceived alpha is standardized globally (so eras
  are comparable) except where a script states within-fund-quarter standardization.
- **Identification**: the first-impression effect is identified off
  first-encounter-date heterogeneity under stock-by-quarter fixed effects; the
  recency effect is recovered by replacing that fixed effect with stock-time controls.
- **Pricing (honest null).** The apparent Miller overpricing is a measurement
  artifact, not a priced effect. Sorting short-sale-constrained stocks (falling
  ownership breadth, the Chen-Hong-Stein proxy) on the *contemporaneous*
  first-impression dispersion produces a large four-factor alpha, but every
  *predetermined* version of the dispersion -- computed only over anchor windows
  complete at the sort date (seasoned), or the full dispersion lagged four quarters --
  gives no alpha, and the effect localizes in the recent-entrant-heavy stocks whose
  anchor windows overlap the returns being sorted. `11_conditional_miller.R` (historical; the current exhibits are Internet Appendix `tab:miller` and `tab:miller_reg` from `v5_iae_miller.R`)
  reports all four panels: the contemporaneous sort, the predetermined sorts, the
  entrant-share split, and the panel regressions, so the artifact is visible in the
  exhibit itself. The trade and volatility results, by contrast, are unchanged on the
  predetermined measure (the seasoned rows of `09_offsetting_trades.R` and
  `a11_consequences_robust.R`). The volume scope is reported as the controlled per-SD
  effect and the within-size decile gap, not as a variance-share or counterfactual
  headline.
- **Environment**: built and verified on R 4.5.3 (the `arrow`/`fixest`/`ggplot2`
  stack). The `etable` helper is avoided for the huge stock-by-quarter fixed effects;
  `00_setup.R` writes booktabs tables directly.

## 8. Units and illustrative calibration

The stored perceived-alpha columns are monthly unit-risk-aversion inversion
indexes. Reported raw perceived alphas use one common illustrative parameter,
`ALPHA_GAMMA = 3.555275393779939`, separately from `ALPHA_ANN = 12`.
The parameter is the mean monthly Fama-French market excess return divided by its
sample variance over January 1980-December 2024 (540 months, variance denominator
539, decimal returns). `R/00_alpha_calibration.R` loads the generated artifact and
checks it against the configured factor data. See [calibration/README.md](calibration/README.md)
for the formula, source hashes, unit rules, and exact regeneration instructions.

`cal_alpha(x)` converts the stored monthly index to calibrated monthly alpha;
`ann_alpha(x)` additionally multiplies by twelve; `alpha_bp(x)` additionally
multiplies by 10,000. Apply each helper once to a stored index. Components, raw
alpha SDs, raw-outcome coefficients, SEs, and confidence intervals receive the
same multiplier. Standardized estimates and dispersion of quarter-standardized
alpha are unchanged. Actual return alphas, portfolio weights, trades, and
realized portfolio costs retain their original units.

From `R/`, run `Rscript regenerate_alpha_calibration.R` to regenerate the affected
summary, magnitude, and timing exhibits sequentially for A, HELD, and B from the
existing panels and saved timing estimates. The timing figure is in standardized
units and remains unchanged. Full-precision CSV companions record the conversions.
The development package has separate output paths and uses the same calibration
on its legacy held-only sample.

Four-quarter window returns (`first4`, `rec4`, `r4f`, `r4b`, `er_init4`, `er_rec4`)
are annual-horizon log returns; `r8f` and `er_init8` are per-year rates (the
cumulative divided by two) and `er_init2` is a per-year rate (multiplied by two)
as of 2026-07-23. Parquet frames built before that date store the unscaled windows.

`R/magnitudes.R` (superseded in the paper by `v5_iab_magnitudes.R`, Internet Appendix `tab:magnitudes`) restates first-impression and carried-manager estimates in annual
perceived-alpha units. Its origin rows now use exactly the current matched
comparison's manager sets, completed history windows, stock-quarter sample,
stock and quarter fixed effects, and clustering. This repairs a previous
sample/specification mismatch separately from the scale conversion. Within-quarter
standardization changes relative quarterly scales, so standardized and raw
dispersion regressions need not have identical t statistics. Common gamma scaling
alone preserves t statistics. The code verifies the conversion by direct refits.

Observation counts include cells the fixed effects fit exactly
(`fixef.rm = "none"` in `00_setup.R`). Historical drafts and dated backups retain
their historical units; active outputs and the current manuscript use the
calibration documented above.

`R/reliability.R` computes the split-window reliability cited in the belief-robustness
appendix: half-window alphas correlate at 0.65 (median over twenty evenly spaced quarters,
range 0.48 to 0.76), Spearman-Brown reliability 0.79, understatement factor at least 1.12
with respect to risk-model estimation noise.

The matched disagreement checks added on September 18, 2026 are reproduced by
`R/run_disagreement_validation.R`, run from `R/`. It processes A, HELD, and B
sequentially. `run_all.R` also includes the checks for the selected universe.
See [the disagreement-validation documentation](output/disagreement_validation/README.md)
for exact samples, control specifications, units, explanatory-power denominators,
fund partitions, and verification outputs. The checks cover cross-fund replication
of differences across managers, conditional StockTwits validation, cumulative risk
controls and variance normalization, additive variance decomposition including
covariance, and within-stock-quarter relative views. Existing analyst-price-target
validation remains part of the main validation pipeline.

Publication update (September 18, 2026): cumulative dispersion risk regressions
and variance-component regressions remain internal diagnostics. Their estimates
and code are preserved; the manuscript and publication results packet exclude
them. The variance accounting and other validation tests remain. The diagnostic
fit gain describes variation in dispersion across stock-quarters, not the share
of differences between managers explained by histories.

Direct manager-level economic importance is reproduced by
`Rscript run_history_importance.R` from `R/`, after the three-universe matched
validation inputs exist. It estimates belief P90-P10 gaps associated with
completed histories and the variance and standard-deviation changes after
subtracting their fitted component. The primary specification has stock-quarter
and manager effects with equal stock-quarter weights. Five-fold evaluation holds
out entire stocks. Separate fund measurements use identical managers and include
coefficient transfers between measurements. See
[the methods](output/history_importance/README.md) and
[the numerical inventory](output/history_importance/RESULTS.md). The selected-
universe `run_all.R` runs this module when all required matched inputs exist.
The standalone driver runs all three universes, independent verification, and
the results renderer. Compile `History_Importance_Results.tex` with pdflatex
from `output/history_importance/tables` for the eight-table results packet.
The new estimates are not automatically inserted into the manuscript.

Publication update (September 18, 2026): the manager-level history-gap and
separate-fund comparisons are included in the manuscript.
`Rscript a39_render_history_gaps.R` regenerates these three-universe tables
from existing full-precision estimates without re-estimating any regression.
The full renderer also calls this script. It writes to
`output/history_importance/paper_tables` and refreshes the generated table
fragments in `Paper/V_Revision_3` when that paper directory is present.
Both history definitions and both fund groups are retained. The complete
variance-removal and sensitivity results remain in the numerical inventory.

The manager-level own-history risk, broader portfolio-policy, omitted-confounding,
and conditional initial-view tests are reproduced by
`Rscript run_history_risk_information.R` from `R/`. The driver runs A (including
eligible zeros), HELD, and B, verifies the outputs, and writes a complete results
inventory. See [methods and input requirements](output/history_risk_information/README.md)
and [the results](output/history_risk_information/RESULTS.md). Within each cohort
and universe every compared specification uses identical observations. This
module uses the existing audited initial-purchase cohort from Revision 2 and does
not automatically insert its results into the manuscript.

Publication selection (September 18, 2026): the manuscript includes the
initial-view comparison and the own-window volatility check. Reproduce their
tables with `Rscript a40_render_paper_selection.R` from `R/`. The baseline
initial-view table appears in the main text; both alternative universes and the
volatility table appear in the appendix. All estimates and the complete analysis
inventory remain in `output/history_risk_information`.

Benchmark comparisons added on September 19, 2026 are reproduced by
`Rscript run_benchmark_disagreement.R` from `R/`. The driver estimates A with
eligible zeros, HELD and B, independently verifies the regressions and paired
coefficient differences, and refreshes the manuscript's generated tables.
The main comparison uses current completed histories, identical managers and
stock-quarters within each pair, common measurement scales, stock and quarter
effects, and controls for size, trailing volatility and analyst dispersion.
It compares pooled and within-reported-benchmark disagreement and separately
changes the inversion benchmark to a style-peer portfolio. See
[methods and output inventory](output/benchmark_disagreement/README.md).

The September 21 fund-first-holding timing sensitivity checks compare stock-quarter,
fund, fund-quarter and history-age fixed effects, then add monthly history-risk
controls and stock characteristics at first holding. All six specifications use
identical observations within each investment universe; the original full-sample
estimate is reproduced separately. See [specifications and reproduction](TIMING_SENSITIVITY.md).
These checks generate comparison figures and preserve all specifications without
automatically changing the manuscript.

The companion [mechanical-appreciation designs](MECHANICAL_GAP.md) compare old-fund
experience with new-fund beliefs and manager arrival in continuously held stocks.
They verify observed tenure transitions and completed return windows, retain
eligible zero outcomes, and report identifying support alongside all estimates.
Run `run_mechanical_gap.ps1` to reproduce these separate analysis outputs.

The [finite pre/post specification grid](GAP_SPECIFICATION_GRID.md) extends these
comparisons to shorter return blocks, alternative outcome horizons, pooled
returns, and arrival-quarter exclusion. It retains all 288 planned contrasts
across the three investment universes and the baseline period checks, with
sample, covariance, identifying-support, and multiple-testing audits. The
review report is generated by `report_gap_specification_grid.py`.

The [full-sample passive-portfolio timing checks](PASSIVE_TIMING.md) decompose
actual alpha into the alpha implied by a passive entry portfolio and the
departure from that portfolio. They use complete uncapped CRSP growth paths,
retain eligible zero outcomes, and report matched-sample current-risk,
predetermined-risk, and one-report comparisons in all three universes.
They preserve the manuscript and retain the complete results inventory.

The [September 21 passive audit](PASSIVE_RECHECK.md) independently verifies the
arithmetic and corrects the interpretation of full passive subtraction. It
separates entry policy from subsequent passive change, compares fixed subtraction
with estimated control loadings, and retains all specifications across universes.
It also records the inherited S12 split-date issue and a clean-date sensitivity.
