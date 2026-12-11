# =============================================================================
#  ia_B_external.R -- Appendix (tab:external): the first-impression loading and
#  contemporaneous analyst signals.
#
#  Perceived alpha, standardized within fund-quarter, on the first-impression and
#  trailing returns, without and with the IBES price-target-implied return,
#  recommendation, forward earnings yield, and EPS revision of the belief quarter;
#  fund x quarter fixed effects. Baseline universe (held positions plus eligible
#  zeros). The fund's first purchase is dated on the screened holdings history
#  BEFORE the IBES coverage requirement is imposed; the sample requires the belief
#  date to be at least eight quarters after the first purchase (the first-impression
#  window is complete; sales and repurchases do not reset its date). Both columns
#  use identical observations.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
source("00_ia_b_primacy_helpers.R")

ap <- read_panel("alpha_panel",  c("fundno","yq","permno","alpha","n_holdings","held"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
ib <- read_panel("ibes_signals", c("permno","yq","PTIR","REC","FEPS","EPS_REV"))
d <- merge(ap, sq, by = c("permno","yq")); rm(ap); gc()
d <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(qret) & !is.na(logme) & !is.na(alpha)]
r4 <- build_r4f()
d <- add_first_impression(d, r4)                              # first purchase dated before IBES coverage
d <- d[yq >= first_ever + 8L & !is.na(first4) & !is.na(rec4)]
d <- merge(d, ib, by = c("permno","yq"))
qs <- quantile(d$alpha, c(.005, .995), na.rm = TRUE); d[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
d[, z_alpha := zscore(alpha), by = .(fundno, yq)]             # within fund-quarter
d[, z_first4 := zscore(first4), by = yq]; d[, z_rec := zscore(rec4), by = yq]
for (v in c("PTIR","REC","FEPS","EPS_REV")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d <- d[complete.cases(d[, .(z_alpha, z_first4, z_rec, z_PTIR, z_REC, z_FEPS, z_EPS_REV)])]
cat(sprintf("IBES-era sample N = %s (%d..%d), %s zero rows\n", big(nrow(d)), d[, min(yq)] %/% 4, d[, max(yq)] %/% 4, big(sum(!d$held))))

m <- list(feols(z_alpha ~ z_first4 + z_rec | fundno^yq, d, cluster = ~ permno + yq),
          feols(z_alpha ~ z_first4 + z_rec + z_PTIR + z_REC + z_FEPS + z_EPS_REV | fundno^yq, d, cluster = ~ permno + yq))
write_fragment("tab:external", c(
  "\\begin{tabular}{lcc}", "\\toprule", " & (1) & (2) \\\\", "\\midrule",
  reg_rows(m, c("z_first4","z_rec","z_PTIR","z_REC","z_FEPS","z_EPS_REV"),
           c("First-impression return","Trailing return","Price-target-implied return","Recommendation","Forward E/P","EPS revision")),
  "\\midrule",
  tex_row("Fixed effects", rep("Fund $\\times$ quarter", 2)),
  tex_row("Observations", nobs_cells(m)),
  "\\bottomrule", "\\end{tabular}"), "ta4_external.tex")
