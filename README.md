# First Impressions and the Origins of Disagreement: Evidence from the Mutual Fund Industry

Replication package for the main text and Internet Appendix.

**Authors:** Francesco Nicolai and Simona Risteska

---

## 1. Quick Start

All scripts read paths and credentials from environment variables (no local paths or usernames are hardcoded):

```bash
# macOS / Linux (bash/zsh)
export MF_DATA_ROOT="/path/to/MF_Learning_data"   # required for build/ and R/
export WRDS_USER="your_wrds_username"             # required only for WRDS downloads
export WRDS_STORE="/path/to/WRDS_archive"         # required only for x_crspmf_monthdated.py
```

```powershell
# Windows (PowerShell)
$env:MF_DATA_ROOT = "D:\Data\MF_Learning"
$env:WRDS_USER    = "your_wrds_username"
$env:WRDS_STORE   = "D:\WRDS"
```

1. **Download raw WRDS tables** (requires WRDS subscription and `~/.pgpass`; see [build/README.md](build/README.md)): run the scripts in `build/download/` and place the Morningstar Direct export at `$MF_DATA_ROOT/morningstar/morningstar_funds.parquet`.
2. **Build analysis panels (Python):**
   ```bash
   python build/run_build.py          # builds all 20 offline core panels (skips existing)
   python build/verify_build.py       # checks row counts and summary stats against build/DATA_MANIFEST.md
   ```
3. **Generate all tables and figures (R + C++):**
   ```bash
   Rscript R/run_all.R                # writes output/tables/*.tex and output/figures/*.{pdf,png}
   python check_paper_sync.py         # checks generated fragments against the manuscript
   ```

---

## 2. Pipeline Architecture

The package is organized into two layers:

- **`build/` (Python):** pulls raw tables from WRDS (`build/download/`), merges CRSP, Compustat, IBES, MFLINKS, LSEG s12 holdings, Morningstar Direct manager histories, and Cookson-Niessner StockTwits data, computes portfolio weights, active trades, factor betas, Best-Ideas and Garleanu-Pedersen portfolio inversions, and writes analysis panels under `$MF_DATA_ROOT/build/` and `$MF_DATA_ROOT/manager/`.
- **`R/` (R + C++):** reads the built panels, constructs derived manager-belief and disagreement panels (`bR1`, `bR2`, `bR3`), runs all empirical specifications and 10,000-draw C++ permutation/simulation kernels (`Rcpp`), and writes caption-free LaTeX tabular fragments (`output/tables/*.tex`) and publication figures (`output/figures/*.{pdf,png}`).

```text
replication/
  README.md                        this file
  requirements.txt                 Python dependencies
  check_paper_sync.py              verifies output fragments against the manuscript
  build/
    README.md                      Data Availability Statement and stage-by-stage build guide
    DATA_MANIFEST.md               row counts, date spans, and summary stats for all inputs/panels
    run_build.py                   master build driver (--dry-run, --force, --all, --stage)
    verify_build.py                verifies local build against DATA_MANIFEST.md
    download/                      WRDS PostgreSQL pull scripts (02..08, 07b, 07c, 99_verify)
    b01..b04, f01..f03, g01..g02,  core panel builders
    h01..h02, m01..m03, p01..p03,
    xb_*, x_crspmf_monthdated*,
    rb_belief_variants.py, v5_iab_*
  R/
    00_setup.R                     paths, universe switch, helpers, LaTeX table writer
    00_alpha_calibration.R         shared raw-alpha calibration (ALPHA_GAMMA) and annualization
    bR1..bR3_*.R                   derived manager-belief, disagreement, and fund-flow panels
    run_all.R                      master R driver (reproduces all tables and figures)
    *.R, *.cpp                     exhibit scripts and five Rcpp simulation kernels
  calibration/                     calibration derivation and provenance (see calibration/README.md)
  output/
    tables/                        generated LaTeX tabular fragments (% label: tab:...)
    figures/                       generated PDF/PNG figures
```

---

## 3. Software and Data Requirements

- **Python >= 3.11:** `pandas`, `numpy`, `pyarrow`, `sqlalchemy`, `psycopg2` (`pip install -r requirements.txt`).
- **R >= 4.5:** `data.table`, `arrow`, `fixest`, `ggplot2`, `patchwork`, `scales`, `dplyr`, `Rcpp`, `Matrix`, plus a C++ compiler (Rtools on Windows or `g++` on Linux/macOS) for the five `.cpp` simulation kernels in `R/`. Figures require `cairo_pdf`.
- **Data inputs:** WRDS subscription (CRSP Stock, CRSP Mutual Funds, MFLINKS, LSEG/Thomson-Reuters s12, Compustat, CCM, IBES, Fama-French), a survivorship-bias-free Morningstar Direct export of US open-end funds, and the public Cookson and Niessner (2020) StockTwits dataset. See [build/README.md](build/README.md) for the full Data Availability Statement and exact table/column lists, and [build/DATA_MANIFEST.md](build/DATA_MANIFEST.md) for benchmark row counts and summary statistics.

---

## 4. Configuration and Key Conventions

- **Investment universe (`MF_UNIVERSE`):** `R/00_setup.R` supports three universes controlled by `MF_UNIVERSE`:
  - `A` *(default)*: positive holdings plus eligible zero positions held during the preceding 11 quarters (`alpha_panel_A.parquet`).
  - `HELD`: positive holdings only (`alpha_panel.parquet`).
  - `B`: symmetric 11-quarter window `[t-11, t+11]` (`alpha_panel_B.parquet`).
  `R/run_all.R` runs the baseline exhibits in `A` and the positive-position appendix twins in `HELD` automatically.
- **Stored alpha units vs reporting calibration:** `build/` stores monthly unit-risk-aversion (`gamma = 1`) inversion indexes. Standardized regressions are scale-invariant. Tables reporting raw-unit alphas apply `ALPHA_GAMMA = 3.555275393779939` and `ALPHA_ANN = 12` once via `R/00_alpha_calibration.R` (see [calibration/README.md](calibration/README.md)).
- **Sample screens and inference (`R/00_setup.R`):** diversified equity funds with `10--499` matched holdings (`MIN_HOLD`, `MAX_HOLD`); disagreement stock-quarters require at least `MIN_MGR = 3` solo managers; regressions keep singleton-fitted cells (`fixef.rm = "none"`) and use two-way clustering (stock and quarter, or stock and manager where noted).
- **Optional heavy variant builders:** `build/rb_belief_variants.py`, `build/v5_iab_benchmark_alpha.py`, and `build/v5_iab_risk_variants.py` build alternative factor-model, own-history risk, and fund-benchmark panels (`python build/run_build.py --all`). `build/x_crspmf_monthdated.py` builds the 2009--2024 month-dated CRSP mutual fund entry inputs (requires `WRDS_STORE` and `x_crspmf_monthdated_pull_2015_2024.py`).

---

## 5. Exhibit-to-Script Map

Each table in `output/tables/*.tex` is a caption-free tabular fragment headed by `% label: tab:...`. The `Script` column lists the final generator in `R/run_all.R` that produces each exhibit. Run `python check_paper_sync.py` (or `python check_paper_sync.py tab:primacy` for one exhibit) to verify exact agreement with the manuscript.

| Exhibit | Label | Output file | Script |
|---|---|---|---|
| Table 1 | `tab:validation` | `t01_validation.tex` | `v5_main_validation.R` |
| Table 2 | `tab:summary` | `t0_summary.tex` | `v5_main_summary.R` |
| Table 3 | `tab:primacy` | `t02_primacy.tex` | `v5_main_primacy.R` |
| Table 4 | `tab:timing` | `t14_timing.tex` | `14_selection_timing.R` |
| Table 5 | `tab:carried` | `t03_manager_carried.tex` | `v5_main_carried.R` |
| Table 6 | `tab:twobook` | `t_twobook.tex` | `v5_main_twobook.R` |
| Table 7 | `tab:mgrtypes` | `t_mgrtypes.tex` | `v5_main_mgrtypes.R` |
| Table 8 | `tab:disagorigin` | `t05_disagreement_origin.tex` | `v5_main_disagorigin.R` |
| Table 9 | `tab:offsetting` | `t09_offsetting.tex` | `v5_main_offsetting.R` |
| Table 10 | `tab:announcements` | `t10_announcements.tex` | `v5_main_announcements.R` |
| Table 11 | `tab:noninfo` | `t08_noninformational.tex` | `v5_main_noninfo.R` |
| Figure 1 | `fig:disagorigin` | `f05_disagreement_origin.pdf` | `v5_main_disagorigin.R` |
| Figure 2 | `fig:offsetting` | `f09_offsetting.pdf` | `v5_main_offsetting.R` |
| Figure 3 | `fig:consequences` | `f06_consequences.pdf` | `v5_main_consequences_fig.R` |
| Table IA | `tab:gp_lambda` | `ta30_gp_lambda.tex` | `a30_gp_lambda.R` |
| Table IA | `tab:construction` | `t0_construction.tex` | `data_construction_stats.R` |
| Table IA | `tab:rb_belief` | `ta_belief_robustness.tex` | `v5_iab_rb_belief.R` |
| Table IA | `tab:rb_universe` | `ta_rb_universe.tex` | `v5_iab_rb_universe.R` |
| Table IA | `tab:magnitudes` | `t_magnitudes.tex` | `v5_iab_magnitudes.R` |
| Table IA | `tab:recency` | `t02_recency.tex` | `v5_iab_recency.R` |
| Table IA | `tab:learncurve` | `t_learning_buckets.tex` | `12_learning_curve_buckets.R` |
| Table IA | `tab:weightfit` | `ta28_weighting_fit.tex` | `a28_weighting_fit.R` |
| Table IA | `tab:levelslope` | `t04_level_slope.tex` | `04_level_slope.R` |
| Table IA | `tab:overreact` | `ta12_overreaction.tex` | `v5_iab_updating.R` |
| Table IA | `tab:confirmatory` | `ta22_confirmatory.tex` | `v5_iab_updating.R` |
| Table IA | `tab:cost` | `ta9_cost.tex` | `v5_iab_cost.R` |
| Table IA | `tab:cost_domain` | `ta9_cost_domain.tex` | `v5_iab_cost.R` |
| Table IA | `tab:a2_robustness` | `ta2_robustness.tex` | `a2_robustness.R` |
| Table IA | `tab:a2c_holdings` | `ta2c_holdings_screen.tex` | `a2_robustness.R` |
| Table IA | `tab:post2008` | `ta3_post2008.tex` | `a3_post2008.R` |
| Table IA | `tab:init_signals` | `ta_init_signals.tex` | `v5_iac_init_signals.R` |
| Table IA | `tab:external` | `ta4_external.tex` | `a4_external.R` |
| Table IA | `tab:external_init` | `ta4b_external_initiation.tex` | `a4b_external_initiation.R` |
| Table IA | `tab:raw_weights` | `ta1_raw_weights.tex` | `a1_raw_weights.R` |
| Table IA | `tab:constraints` | `ta_constraints.tex` | `v5_iac_constraints.R` |
| Table IA | `tab:riskperception` | `ta_riskperception.tex` | `v5_iac_riskperception.R` |
| Table IA | `tab:factordecomp` | `ta34_factordecomp.tex` | `a34_factor_decomposition.R` |
| Table IA | `tab:belief_components` | `ta_belief_components.tex` | `v5_iac_belief_components.R` |
| Table IA | `tab:primexp` | `ta8_primacy_experienced.tex` | `a15_primacy_experienced.R` |
| Table IA | `tab:two_anchors` | `ta7_two_anchors.tex` | `a7_two_anchors.R` |
| Table IA | `tab:months` | `ta43_months.tex` | `a43_month_profile.R` |
| Table IA | `tab:carried_inference` | `ta6b_carried_inference.tex` | `v5_iad_carried.R` |
| Table IA | `tab:carried_timing` | `ta6d_carried_timing.tex` | `v5_iad_carried.R` |
| Table IA | `tab:arrival_domain` | `ta_arrival_domain.tex` | `v5_iad_arrival.R` |
| Table IA | `tab:where_terciles` | `t16_where.tex` | `v5_iad_where.R` |
| Table IA | `tab:carried_leftcensor` | `ta6c_carried_leftcensor.tex` | `v5_iad_carried.R` |
| Table IA | `tab:mgrchar` | `ta8_characteristics.tex` | `a8_mgr_characteristics.R` |
| Table IA | `tab:mgrearnprim` | `ta5_earnings_primacy.tex` | `v5_iad_carried.R` |
| Table IA | `tab:originvar` | `ta_origin_variance.tex` | `v5_iad_origin.R` |
| Table IA | `tab:origin_robust` | `ta_origin_robust.tex` | `v5_iad_origin.R` |
| Table IA | `tab:placebo` | `ta10_placebo.tex` | `v5_iad_placebo.R` |
| Table IA | `tab:placebo_entry` | `t05b_placebo.tex` | `v5_iad_placebo_entry.R` |
| Table IA | `tab:entry_disag` | `ta_entry_disag.tex` | `v5_iad_entry_disag.R` |
| Table IA | `tab:splitholder` | `ta24_splitholder.tex` | `v5_iad_splitholder.R` |
| Table IA | `tab:weights_vs_beliefs` | `ta_weights_vs_beliefs.tex` | `v5_iad_weights.R` |
| Table IA | `tab:jiangsun` | `ta_jiangsun.tex` | `v5_iad_weights.R` |
| Table IA | `tab:disag_broad` | `ta26_disag_broad.tex` | `v5_iad_disag_broad.R` |
| Table IA | `tab:disag_altmeasures` | `ta27_disag_altmeasures.tex` | `v5_iad_disag_broad.R` |
| Table IA | `tab:socialmedia` | `ta23_external.tex` | `v5_iad_socialmedia.R` |
| Table IA | `tab:analyst_level` | `ta_analyst_level.tex` | `v5_iad_analyst.R` |
| Table IA | `tab:analyst_origin` | `ta_analyst_origin.tex` | `v5_iad_analyst.R` |
| Table IA | `tab:horizon` | `ta25_horizon.tex` | `v5_iad_horizon.R` |
| Table IA | `tab:share_offset` | `ta21_share_based_trade.tex` | `v5_iae_share_offset.R` |
| Table IA | `tab:cons_robust` | `ta11_consequences_robust.tex` | `v5_iae_cons_robust.R` |
| Table IA | `tab:gains_risk` | `ta_gains_risk.tex` | `v5_iae_gains_risk.R` |
| Table IA | `tab:miller` | `t11_miller.tex` | `v5_iae_miller.R` |
| Table IA | `tab:miller_reg` | `t11_miller_reg.tex` | `v5_iae_miller.R` |
| Table IA | `tab:main_universe_comparison` | `ta_main_universe_comparison.tex` | `v5_iae_universe_comparison.R` |
| Table IA | `tab:twobook_held` | `ta_twobook_held.tex` | `v5_iae_held_books.R` |
| Table IA | `tab:carried_held` | `ta_carried_held.tex` | `v5_iae_held_books.R` |
| Table IA | `tab:validation_held` | `ta_validation_held.tex` | `v5_iae_held_validation.R` |
| Table IA | `tab:summary_held` | `ta_summary_held.tex` | `v5_iae_held_summary.R` |
| Table IA | `tab:primacy_held` | `ta_primacy_held.tex` | `v5_iae_held_primacy.R` |
| Table IA | `tab:recency_held` | `ta_recency_held.tex` | `v5_iae_held_primacy.R` |
| Table IA | `tab:disagorigin_held` | `ta_disagorigin_held.tex` | `v5_iae_held_origin.R` |
| Table IA | `tab:originvar_held` | `ta_originvar_held.tex` | `v5_iae_held_origin.R` |
| Table IA | `tab:offsetting_held` | `ta_offsetting_held.tex` | `v5_iae_held_consequences.R` |
| Table IA | `tab:announcements_held` | `ta_announcements_held.tex` | `v5_iae_held_consequences.R` |
| Table IA | `tab:noninfo_held` | `ta_noninfo_held.tex` | `v5_iae_held_consequences.R` |
| Table IA | `tab:cons_robust_held` | `ta11_consequences_robust_held.tex` | `v5_iae_cons_robust.R` |
| Table IA | `tab:miller_held` | `t11_miller_held.tex` | `v5_iae_miller.R` |
| Table IA | `tab:miller_reg_held` | `t11_miller_reg_held.tex` | `v5_iae_miller.R` |
| Figure IA | `fig:learncurve` | `f_learning_buckets.pdf` | `12_learning_curve_buckets.R` |
| Figure IA | `fig:kbuckets` | `fa_learning_kbuckets.pdf` | `a14_learning_curve_kbuckets.R` |
| Figure IA | `fig:levelslope` | `f04_level_slope.pdf` | `04_level_slope.R` |
| Figure IA | `fig:learning` | `f07_learning_curve.pdf` | `a13_mechanism_sim.R` |
| Figure IA | `fig:sim` | `fa13_mechanism_sim.pdf` | `a13_mechanism_sim.R` |
| Figure IA | `fig:speccurve` | `fa2b_primacy_speccurve.pdf` | `a2b_primacy_speccurve.R` |
| Figure IA | `fig:persistence` | `fa_primacy_persistence.pdf` | `a15_primacy_experienced.R` |
| Figure IA | `fig:months` | `fa_month_profile.pdf` | `a43_month_profile.R` |
| Figure IA | `fig:deciles` | `fa_decile_profile.pdf` | `v5_iac_decile_profile.R` |
| Figure IA | `fig:disagorigin_held` | `held_f05_disagreement_origin.pdf` | `v5_iae_held_origin.R` |
| Figure IA | `fig:offsetting_held` | `held_f09_offsetting.pdf` | `v5_iae_held_consequences.R` |
| Figure IA | `fig:consequences_held` | `held_f06_consequences.pdf` | `v5_iae_held_consequences.R` |

In-text-only diagnostics: `R/reliability.R` (split-window risk-model reliability) and `R/v5_iab_confirm_perm.R` (permutation p-value for `tab:confirmatory`, written to `output/v5_iab/confirm_permutation.csv`).
