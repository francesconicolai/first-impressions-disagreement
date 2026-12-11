# =============================================================================
#  00_main_helpers.R -- small table-row helpers shared by the main-text exhibit scripts.
#  Sourced after 00_setup.R. The main tables print a coefficient
#  with stars on one row and its clustered t-statistic in parentheses beneath.
#  Most source scripts set stars from the fixest p-value (t distribution with
#  the clustered degrees of freedom); star_p() reproduces that convention.
# =============================================================================
star_p <- function(p) ifelse(p < .01, "$^{***}$", ifelse(p < .05, "$^{**}$", ifelse(p < .1, "$^{*}$", "")))
EOL <- " \\\\"
# one table row from a label and a vector of cells
trow <- function(label, cells) paste0(paste(c(label, cells), collapse = " & "), EOL)
# coefficient / t cells for term `v` of each model in `ms` ("" where absent)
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
# the two rows (coefficient, t) of a regressor
coef_rows <- function(label, ms, v, d = 3, dt = 2, stars = "p")
  c(trow(label, cf_cells(ms, v, d, stars)), trow("", t_cells(ms, v, dt)))
nobs_row <- function(ms, label = "Observations") trow(label, vapply(ms, function(m) big(nobs(m)), ""))
wr2_row  <- function(ms, label = "Within $R^2$") trow(label, vapply(ms, function(m) sprintf("%.3f", fitstat(m, "wr2")$wr2), ""))
num_head <- function(k) trow("", sprintf("(%d)", seq_len(k)))
# read the completed-history consequence panel built by 04_build_completed_panel.R
read_completed <- function(cols = NULL) {
  f <- file.path(DERIV_DIR, paste0("disagreement_completed", UNIV_SUFFIX, ".parquet"))
  if (!file.exists(f)) stop("run 04_build_completed_panel.R first: ", f)
  dt <- if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = dplyr::all_of(cols))
  setDT(dt); dt[]
}
