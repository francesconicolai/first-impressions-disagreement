# =============================================================================
#  main_11_noninfo.R -- Table tab:noninfo: disagreement, future volatility, and
#  earnings news.
#
#  Stock-quarter regressions of future (next-12-month) realized volatility and of
#  the realized absolute earnings surprise averaged over the next four calendar
#  quarters (each standardized within quarter) on belief or first-impression
#  dispersion, analyst-forecast dispersion, log current volatility (capped to
#  [0.02, 3]) and log size. Panel A: quarter fixed effects; Panel B: stock and
#  quarter fixed effects on the same observations. Completed-history population
#  (04_build_completed_panel.R); columns 1-2 and 3-4 use identical observations.
#  Two-way (stock, quarter) clustering.
#
#  Output: output/tables/t08_noninformational.tex
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)

d <- read_completed(c("permno","yq","belief_disp","first_ret_disp","analyst_disp",
                      "n_mgr","logme","rvol_fwd","rvol_trail"))
es <- read_panel("earnings_surprise", c("permno","yq","abs_sue"))
rng  <- es[, .(lo = min(yq), hi = max(yq)), by = permno]
grid <- rng[, .(yq = seq(lo, hi)), by = permno]
es <- merge(grid, es, by = c("permno","yq"), all.x = TRUE)
setorder(es, permno, yq)
es[, fwd_sue := (shift(abs_sue,1L,type="lead")+shift(abs_sue,2L,type="lead")+
                 shift(abs_sue,3L,type="lead")+shift(abs_sue,4L,type="lead"))/4, by = permno]
d <- merge(d, es[, .(permno, yq, fwd_sue)], by = c("permno","yq"), all.x = TRUE)
for (v in c("belief_disp","first_ret_disp","analyst_disp"))
  d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
d[, y_vol  := zscore(rvol_fwd), by = yq]
d[, y_news := zscore(fwd_sue),  by = yq]
d <- d[is.finite(z_belief_disp) & is.finite(z_first_ret_disp) & is.finite(z_analyst_disp) &
       is.finite(lrvol_trail) & is.finite(logme)]
cat(sprintf("stock-quarters: %s\n", big(nrow(d))))

CT <- ~ permno + yq
est <- function(fe) {
  f <- function(dv, x) feols(as.formula(sprintf("%s ~ %s + z_analyst_disp + lrvol_trail + logme | %s", dv, x, fe)), d, cluster = CT)
  list(f("y_vol", "z_belief_disp"), f("y_vol", "z_first_ret_disp"), f("y_news", "z_belief_disp"), f("y_news", "z_first_ret_disp"))
}
panel <- function(ms, title, fe_lab) c(
  sprintf("\\multicolumn{5}{l}{\\textbf{%s}}\\\\", title),
  coef_rows("First-impression dispersion", ms, "z_first_ret_disp"),
  coef_rows("Analyst-forecast dispersion", ms, "z_analyst_disp"),
  coef_rows("Belief dispersion", ms, "z_belief_disp"),
  coef_rows("Current volatility", ms, "lrvol_trail"),
  coef_rows("Log size", ms, "logme"),
  "\\midrule", trow("Fixed effects", rep(fe_lab, 4)), nobs_row(ms))
mA <- est("yq"); mB <- est("permno + yq")
lines <- c("\\begin{tabular}{lcccc}", "\\toprule",
  trow("Dependent variable", c("\\multicolumn{2}{c}{Future volatility}", "\\multicolumn{2}{c}{Future earnings surprise}")),
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}", num_head(4), "\\midrule",
  panel(mA, "Panel A: Quarter fixed effects", "Quarter"),
  "\\midrule[\\heavyrulewidth]",
  panel(mB, "Panel B: Stock and quarter fixed effects", "Stock, quarter"),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:noninfo", lines, "t08_noninformational.tex")
