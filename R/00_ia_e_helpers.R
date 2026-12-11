# =============================================================================
#  00_ia_e_helpers.R -- shared helpers for the Internet Appendix E scripts (Internet
#  Appendix: consequences robustness and positive-position (HELD) twins).
#  Sourced after 00_setup.R. Mirrors the row helpers of 00_main_helpers.R so
#  the iae scripts do not depend on another group's helper file, and adds a
#  fragment writer that always targets output/tables (the directory read by
#  check_paper_sync.py), whatever universe the script runs under.
# =============================================================================
star_p <- function(p) ifelse(p < .01, "$^{***}$", ifelse(p < .05, "$^{**}$", ifelse(p < .1, "$^{*}$", "")))
EOL <- " \\\\"
trow <- function(label, cells) paste0(paste(c(label, cells), collapse = " & "), EOL)
cf_cells <- function(ms, v, d = 3, stars = c("p", "t")) {
  stars <- match.arg(stars)
  vapply(ms, function(m) {
    if (is.null(m)) return("")
    ct <- coeftable(m); if (!v %in% rownames(ct)) return("")
    s <- if (stars == "p") star_p(ct[v, 4]) else stars(ct[v, 3])
    paste0(fmt_num(ct[v, 1], d), s)
  }, "")
}
t_cells <- function(ms, v, dt = 2) vapply(ms, function(m) {
  if (is.null(m)) return("")
  ct <- coeftable(m); if (!v %in% rownames(ct)) return("")
  t_cell(ct[v, 3], dt)
}, "")
coef_rows <- function(label, ms, v, d = 3, dt = 2, stars = "p")
  c(trow(label, cf_cells(ms, v, d, stars)), trow("", t_cells(ms, v, dt)))
nobs_row <- function(ms, label = "Observations") trow(label, vapply(ms, function(m) big(nobs(m)), ""))
wr2_row  <- function(ms, label = "Within $R^2$") trow(label, vapply(ms, function(m) sprintf("%.3f", fitstat(m, "wr2")$wr2), ""))
num_head <- function(k) trow("", sprintf("(%d)", seq_len(k)))

# fragments of this group always go to the baseline output/tables directory
IAE_TAB_DIR <- file.path(PKG_ROOT, "output", "tables")
IAE_FIG_DIR <- file.path(PKG_ROOT, "output", "figures")
IAE_OUT     <- file.path(PKG_ROOT, "output", "v5_iae"); dir.create(IAE_OUT, showWarnings = FALSE, recursive = TRUE)
write_iae <- function(label, lines, file) {
  writeLines(c(paste0("% label: ", label), lines), file.path(IAE_TAB_DIR, file))
  cat(sprintf("-> %s (%s)\n", file, label)) }
# completed-history consequence panel of the current universe (04_build_completed_panel.R)
read_completed <- function(cols = NULL) {
  f <- file.path(DERIV_DIR, paste0("disagreement_completed", UNIV_SUFFIX, ".parquet"))
  if (!file.exists(f)) stop("run 04_build_completed_panel.R under this universe first: ", f)
  dt <- if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = dplyr::all_of(cols))
  setDT(dt); dt[]
}
read_csq <- function() {
  f <- file.path(DERIV_DIR, paste0("completed_stock_quarters", UNIV_SUFFIX, ".parquet"))
  if (!file.exists(f)) stop("run 04_build_completed_panel.R under this universe first: ", f)
  setDT(arrow::read_parquet(f))[]
}
