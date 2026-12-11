# =============================================================================
#  ia_F_held_validation.R -- INTERNET APPENDIX, positive positions (HELD):
#  tab:validation_held (Panels A and B of tab:validation on positive positions).
#
#  Panel A: standardized portfolio weight and standardized perceived alpha
#  (winsorized at 0.5/99.5 percent, standardized over the sample) on the
#  standardized buy-and-hold weight, no fixed effects; positive positions of the
#  screened panel (10-499 holdings) with a valid prior report (active panel
#  has_passive) and a CRSP stock-quarter record.
#  Panel B: each measure on the standardized IBES price-target-implied return
#  with log size and quarter FE on the Panel A rows with a price target (both
#  measures re-standardized on that sample); the active weight's loading, quoted
#  in the note, is printed. Two-way (stock, quarter) clustering; stars from the
#  clustered p-value.
#
#  Output: output/tables/ta_validation_held.tex
# =============================================================================
if (!exists("BUILD_DIR")) { Sys.setenv(MF_UNIVERSE = "HELD"); source("00_setup.R") }
if (UNIVERSE != "HELD") stop("ia_F_held_validation.R runs under MF_UNIVERSE=HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
CL <- ~ permno + yq

ap <- read_panel("alpha_panel", c("fundno","permno","yq","w","alpha","n_holdings"))[
        n_holdings >= MIN_HOLD & n_holdings <= MAX_HOLD & is.finite(w) & is.finite(alpha)]
ap[, n_holdings := NULL]; ap[, fundno := as.integer(fundno)]
av <- read_panel("active_panel", c("fundno","permno","yq","w_passive","active_w","has_passive")); av[, fundno := as.integer(fundno)]
d <- merge(ap, av, by = c("fundno","permno","yq")); rm(ap, av); gc()
d <- d[has_passive & is.finite(active_w) & is.finite(w_passive)]; d[, has_passive := NULL]
d <- merge(d, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
d <- merge(d, read_panel("ibes_signals", c("permno","yq","PTIR")), by = c("permno","yq"), all.x = TRUE)
std_alpha(d)
d[, `:=`(z_w = zscore(w), z_bh = zscore(w_passive))]
cat(sprintf("Panel A rows %s (%d-%d)\n", big(nrow(d)), min(d$yq) %/% 4, max(d$yq) %/% 4))
a1 <- feols(z_w ~ z_bh, d, cluster = CL); a2 <- feols(z_alpha ~ z_bh, d, cluster = CL)
db <- d[is.finite(PTIR) & is.finite(logme)]; rm(d); gc()
std_alpha(db)
db[, `:=`(z_w = zscore(w), z_aw = zscore(active_w), z_pt = zscore(PTIR))]
cat(sprintf("Panel B rows %s (%d-%d)\n", big(nrow(db)), min(db$yq) %/% 4, max(db$yq) %/% 4))
b1 <- feols(z_w ~ z_pt + logme | yq, db, cluster = CL)
b2 <- feols(z_alpha ~ z_pt + logme | yq, db, cluster = CL)
b3 <- feols(z_aw ~ z_pt + logme | yq, db, cluster = CL)
cat(sprintf("note: active weight on the price-target return %.3f (t %.2f)\n", coef(b3)["z_pt"], tval(b3, "z_pt")))
rm(db); gc()
ms <- list(a1, a2, b1, b2, b3)
fwrite(rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(model = c("A1","A2","B1","B2","B_active")[k], term = rownames(ct), b = ct[, 1], t = ct[, 3], p = ct[, 4],
             N = nobs(ms[[k]]), r2 = r2(ms[[k]], "r2")) })), file.path(IAE_OUT, "validation_held_coefficients.csv"))
lines <- c("\\begin{tabular}{lcc}", "\\toprule", num_head(2),
  trow("Dependent variable", c("Portfolio weight", "Perceived alpha")), "\\midrule",
  "\\multicolumn{3}{l}{\\textbf{Panel A: Mechanical component}} \\\\",
  coef_rows("Buy-and-hold weight", list(a1, a2), "z_bh"),
  "\\midrule", trow("Fixed effects", c("None", "None")),
  trow("$R^2$", sprintf("%.3f", c(r2(a1, "r2"), r2(a2, "r2")))), nobs_row(list(a1, a2)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel B: Alignment with analyst expectations}} \\\\",
  coef_rows("Price-target-implied return", list(b1, b2), "z_pt"),
  "\\midrule", trow("Fixed effects", c("Quarter", "Quarter")), nobs_row(list(b1, b2)),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:validation_held", lines, "ta_validation_held.tex")
