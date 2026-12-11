# =============================================================================
#  run_all.R -- reproduce every table and figure in the manuscript in one pass.
#
#  Usage:  Rscript run_all.R          (from R/, with MF_DATA_ROOT set)
#  Output: output/tables/*.tex  and  output/figures/*.{pdf,png}
#
#  Each exhibit script runs in a fresh R process (system2) so memory allocations
#  and failures stay isolated. Set FORCE_BUILD=1 to rebuild derived panels even
#  if they already exist.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
this_dir <- tryCatch(
  dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))),
  error = function(e) getwd())
if (length(this_dir)) setwd(this_dir)

source("00_setup.R")
cat(sprintf("\n*** run_all: universe %s -- %s; tables -> %s ***\n", UNIVERSE, UNIV_LABEL, TAB_DIR))

RS <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
run_one <- function(s, universe = NULL) {
  if (!is.null(universe)) {
    old_u <- Sys.getenv("MF_UNIVERSE"); Sys.setenv(MF_UNIVERSE = universe)
    on.exit(Sys.setenv(MF_UNIVERSE = old_u), add = TRUE)
  }
  cat("\n==================  ", s, if (!is.null(universe)) paste0(" [", universe, "]"), "  ==================\n")
  flush(stdout())
  ts   <- Sys.time()
  code <- tryCatch(system2(RS, shQuote(s), stdout = "", stderr = ""), error = function(e) 1L)
  sprintf("%s  %-32s (%.1f min)", ifelse(identical(as.integer(code), 0L), "OK  ", "FAIL"), s,
          as.numeric(difftime(Sys.time(), ts, units = "mins")))
}

status <- character()
t0 <- Sys.time()

# ---- Step 1: derived panels (built once, in their own processes) ------------
DERIVED <- c("01_build_manager_panel.R", "02_build_disagreement_panel.R")
force <- nzchar(Sys.getenv("FORCE_BUILD"))
have  <- all(file.exists(file.path(DERIV_DIR, paste0(deriv_name(c("manager_belief_panel", "disagreement_panel")), ".parquet"))))
if (force || !have) {
  for (s in DERIVED) status <- c(status, run_one(s))
} else {
  cat("\n(derived panels present; set FORCE_BUILD=1 to rebuild)\n")
}
if (force || !file.exists(file.path(DERIV_DIR, "fund_flows.parquet"))) {
  status <- c(status, run_one("03_build_fund_flows.R"))
}

# ---- Step 2: standalone main and appendix exhibits --------------------------
# main_04_timing.R writes the month-dated sample used by ia_B_month_profile.R.
# 07_build_gp_speed_panels.R builds inertia-free panels with zeros before a2/a2b/a3.
CORE <- c(
  "ia_A_data_construction.R",
  "ia_B_level_slope.R",
  "ia_B_learning_curve.R",
  "ia_B_learning_buckets.R",
  "main_04_timing.R",
  "07_build_gp_speed_panels.R",
  "ia_B_raw_weights.R", "ia_B_robustness.R", "ia_B_speccurve.R",
  "ia_B_post2008.R", "ia_B_external.R", "ia_B_external_initiation.R",
  "ia_B_init_signals.R", "ia_B_constraints.R", "ia_B_riskperception.R",
  "ia_B_belief_components.R", "ia_B_decile_profile.R",
  "ia_B_two_anchors.R", "ia_C_mgr_characteristics.R",
  "ia_B_mechanism_sim.R", "ia_B_learning_kbuckets.R",
  "ia_B_primacy_experienced.R", "ia_B_weighting_fit.R", "ia_A_gp_lambda.R",
  "ia_B_factor_decomposition.R", "ia_B_month_profile.R",
  "ia_A_reliability.R"
)
for (s in CORE) status <- c(status, run_one(s))

# ---- Step 3: main-text and Internet Appendix generators (A and HELD) --------
# Order inside each block matters: shared builders first; disagorigin before
# mgrtypes and validation; validation before summary; universe comparison last.
BLOCKS <- list(
  # Main text (Option A)
  list("A", c("04_build_completed_panel.R", "05_build_exits_churn.R", "06_build_gp_zeros.R",
              "main_08_disagorigin.R", "main_11_noninfo.R", "main_09_offsetting.R",
              "main_12_consequences_fig.R", "main_10_announcements.R", "main_07_mgrtypes.R",
              "main_03_primacy.R", "main_05_carried.R", "main_06_twobook.R",
              "main_01_validation.R", "main_02_summary.R")),
  # Internet Appendix A/B: belief measure and early primacy (Option A)
  list("A", c("ia_B_recency.R", "ia_B_gp_extension.R", "ia_B_updating.R",
              "ia_B_confirm_perm.R", "ia_B_cost.R", "ia_B_magnitudes.R",
              "ia_A_belief_robust_inputs.R", "ia_A_belief_robust.R", "ia_A_universe_robust.R")),
  # Internet Appendix C/D: manager-carried and disagreement (Option A)
  list("A", c("08_build_disag_extensions.R", "ia_D_placebo.R", "ia_D_splitholder.R",
              "ia_D_disag_broad.R", "ia_D_horizon.R", "ia_D_origin.R",
              "ia_D_placebo_entry.R", "ia_D_entry_disag.R", "ia_D_weights.R",
              "ia_D_socialmedia.R", "ia_C_carried.R", "ia_B_arrival.R",
              "ia_B_where.R", "ia_D_analyst.R")),
  # Internet Appendix E/F: consequences (Option A) and positive-position twins (HELD)
  list("HELD", c("04_build_completed_panel.R")),
  list("A",    c("ia_E_share_offset.R", "ia_E_cons_robust.R",
                 "ia_E_gains_risk.R", "ia_E_miller.R")),
  list("HELD", c("ia_E_cons_robust.R", "ia_E_miller.R", "ia_F_held_origin.R",
                 "ia_F_held_consequences.R", "ia_F_held_books.R",
                 "ia_F_held_validation.R", "ia_F_held_primacy.R",
                 "ia_F_held_summary.R")),
  # Universe comparison table reads the fragments above: run last
  list("A",    c("ia_F_universe_comparison.R"))
)
for (blk in BLOCKS) {
  for (s in blk[[2]]) status <- c(status, run_one(s, universe = blk[[1]]))
}

cat("\n================  SUMMARY  ================\n")
cat(paste(status, collapse = "\n"), "\n")
cat(sprintf("Total %.1f min. Tables -> output/tables, figures -> output/figures.\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
if (any(startsWith(status, "FAIL"))) quit(save = "no", status = 1L)
