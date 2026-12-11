# =============================================================================
#  main_01_validation.R -- Table tab:validation: portfolio weights and recovered
#  beliefs (Option A universe).
#
#  Panel A (mechanical component): the standardized portfolio weight and the
#  standardized perceived alpha (held scale, std_alpha) on the standardized
#  buy-and-hold weight, no fixed effects. Sample: positive positions of the
#  screened alpha panel with a valid buy-and-hold weight from the active panel
#  (the first re
#  quarters with a prior report, whose buy-and-hold weight is the prior position
#  carried forward with realized returns (zero if not held) and whose active
#  weight is its negative; a CRSP stock-quarter record (log size) is required.
#  Panel B: each measure on the standardized IBES price-target-implied return,
#  with log size and quarter fixed effects, on the rows of Panel A with a price
#  target (perceived alpha and weights re-standardized on that sample).
#  Panel C: the cross-manager SD of the portfolio weight and belief dispersion,
#  each standardized within quarter, on first-impression dispersion with quarter
#  fixed effects, on the tab:disagorigin common sample (main_08_disagorigin.R);
#  weight dispersion uses the same managers (concurrent funds averaged).
#  Two-way (stock, quarter) clustering.
#  (section 4, origin rows).
#
#  Output: output/tables/t01_validation.tex, output/v5_main/validation_coefficients.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
if (UNIVERSE != "A") stop("tab:validation is the Option A table; see IA tab:validation_held")
cs <- file.path(DERIV_DIR, paste0("disagorigin_common_sample", UNIV_SUFFIX, ".parquet"))
if (!file.exists(cs)) stop("run main_08_disagorigin.R first")
CL <- ~ permno + yq

## ---- buy-and-hold weights of zero positions (same construction and files as
##      analyst_validation_sample.R; built here only if absent) ------------------
shared <- file.path(PKG_ROOT, "output", "revision_checks", "shared")
dir.create(shared, recursive = TRUE, showWarnings = FALSE)
pf <- file.path(shared, "passive_at_next_report.parquet"); cf <- file.path(shared, "prior_report_calendar.parquet")
if (!file.exists(pf) || !file.exists(cf)) {
  h <- read_panel("holdings_panel", c("fundno","permno","yq","w"))
  h <- h[yq <= 2024L*4L+3L]; h[, fundno := as.integer(fundno)]
  cal <- unique(h[, .(fundno, yq)]); setorder(cal, fundno, yq); cal[, next_q := shift(yq, type = "lead"), by = fundno]
  sq <- read_panel("stock_qret", c("permno","yq","qret")); setorder(sq, permno, yq)
  sq[, gross := 1 + pmin(pmax(fifelse(is.na(qret), 0, qret), -.8), 3)]
  sq[, cgr := cumprod(gross), by = permno]
  h <- merge(h, cal, by = c("fundno","yq"))
  h <- merge(h, sq[, .(permno, yq, cgr0 = cgr)], by = c("permno","yq"), all.x = TRUE)
  h <- merge(h, sq[, .(permno, next_q = yq, cgr1 = cgr)], by = c("permno","next_q"), all.x = TRUE)
  h[, wf := w * cgr1 / cgr0]; h[, den := sum(wf, na.rm = TRUE), by = .(fundno, yq)]
  p <- h[!is.na(next_q), .(fundno, permno, yq = next_q, passive = wf / den)]
  stopifnot(!anyDuplicated(p, by = c("fundno","permno","yq")))
  arrow::write_parquet(p, pf)
  arrow::write_parquet(cal[!is.na(next_q), .(fundno, yq = next_q)], cf)
  rm(h, p, sq, cal); gc()
}

## ---- Panels A and B ------------------------------------------------------------
ap <- read_panel("alpha_panel", c("fundno","permno","yq","w","alpha","n_holdings","held"))[
        n_holdings >= 10 & n_holdings <= 499 & is.finite(w) & is.finite(alpha)]
ap[, n_holdings := NULL]; ap[, fundno := as.integer(fundno)]
av <- read_panel("active_panel", c("fundno","permno","yq","w_passive","active_w","has_passive")); av[, fundno := as.integer(fundno)]
d <- merge(ap[held == TRUE], av, by = c("fundno","permno","yq")); rm(av); gc()
setnames(d, "w_passive", "passive")
z <- ap[held == FALSE]; rm(ap); gc()
z <- merge(z, as.data.table(arrow::read_parquet(cf)), by = c("fundno","yq"))
z <- merge(z, as.data.table(arrow::read_parquet(pf)), by = c("fundno","permno","yq"), all.x = TRUE)
z[is.na(passive), passive := 0]; z[, `:=`(active_w = -passive, has_passive = TRUE)]
stopifnot(all(z$w == 0), !anyDuplicated(z, by = c("fundno","permno","yq")))
d <- rbindlist(list(d, z), use.names = TRUE); rm(z); gc()
d <- d[has_passive & is.finite(active_w) & is.finite(passive)]; d[, has_passive := NULL]
d <- merge(d, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
d <- merge(d, read_panel("ibes_signals", c("permno","yq","PTIR")), by = c("permno","yq"), all.x = TRUE)
std_alpha(d)
d[, `:=`(z_w = zscore(w), z_bh = zscore(passive))]
cat(sprintf("Panel A rows %s (%d-%d)\n", big(nrow(d)), min(d$yq) %/% 4, max(d$yq) %/% 4))
a1 <- feols(z_w ~ z_bh, d, cluster = CL); a2 <- feols(z_alpha ~ z_bh, d, cluster = CL)
db <- d[is.finite(PTIR) & is.finite(logme)]; rm(d); gc()
std_alpha(db)
db[, `:=`(z_w = zscore(w), z_aw = zscore(active_w), z_pt = zscore(PTIR))]
b1 <- feols(z_w ~ z_pt + logme | yq, db, cluster = CL)
b2 <- feols(z_alpha ~ z_pt + logme | yq, db, cluster = CL)
b3 <- feols(z_aw ~ z_pt + logme | yq, db, cluster = CL)     # active weight: quoted in the note
cat(sprintf("Panel B rows %s | active weight on the price-target return %.3f (t %.2f)\n", big(nrow(db)), coef(b3)["z_pt"], tval(b3, "z_pt")))
rm(db); gc()

## ---- Panel C -------------------------------------------------------------------
D4 <- as.data.table(arrow::read_parquet(cs)); setorder(D4, permno, yq); D4[, gid := .I]
m <- read_deriv("manager_belief_panel", c("manager","fundno","permno","yq","alpha_static","alpha_idio","alpha_fac","ret_mgr","ret_mgr1","mgr_first_ever"))
m <- m[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) & is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
m[, fundno := as.integer(fundno)]
apw <- read_panel("alpha_panel", c("fundno","yq","permno","w")); apw[, fundno := as.integer(fundno)]
m <- merge(m, apw, by = c("fundno","yq","permno"), all.x = TRUE); rm(apw); gc()
M <- m[, .(a = mean(alpha_static), w = mean(w)), by = .(manager, permno, yq)]; rm(m); gc()
M <- merge(M, D4[, .(permno, yq, gid, n_mgr)], by = c("permno","yq"))
chk <- M[, .N, by = .(gid, n_mgr)]
cat(sprintf("Panel C: %s of %s stock-quarters carry exactly the tab:disagorigin manager count\n", big(sum(chk$N == chk$n_mgr)), big(nrow(D4))))
S <- M[, .(bd = sd(a), wd = sd(w, na.rm = TRUE)), by = gid]; rm(M); gc()
S <- merge(D4, S, by = "gid")
fb <- read_panel("factor_betas", c("permno","yq","ivar")); S <- merge(S, fb, by = c("permno","yq"), all.x = TRUE)
S[, `:=`(z_wd = zscore(wd), z_sf = zscore(bd / ivar)), by = yq]
S <- S[is.finite(z_wd) & is.finite(z_sf)]
c1 <- feols(z_wd ~ z_first_ret_disp | yq, S, cluster = CL)
c2 <- feols(z_belief_disp ~ z_first_ret_disp | yq, S, cluster = CL)
cat(sprintf("Panel C: corr(weight dispersion, belief dispersion) %.3f\n", S[, cor(z_wd, z_belief_disp)]))

ms <- list(a1, a2, b1, b2, b3, c1, c2)
fwrite(rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(model = c("A1","A2","B1","B2","B_active","C1","C2")[k], term = rownames(ct), b = ct[, 1], t = ct[, 3], p = ct[, 4],
             N = nobs(ms[[k]]), r2 = r2(ms[[k]], "r2")) })), file.path(OUTD, "validation_coefficients.csv"))
lines <- c("\\begin{tabular}{lcc}", "\\toprule", num_head(2),
  trow("Dependent variable", c("Portfolio weight", "Perceived alpha")), "\\midrule",
  "\\multicolumn{3}{l}{\\textbf{Panel A: Mechanical component}} \\\\",
  coef_rows("\\quad Buy-and-hold weight", list(a1, a2), "z_bh"),
  "\\midrule", trow("Fixed effects", c("None", "None")),
  trow("$R^2$", sprintf("%.3f", c(r2(a1, "r2"), r2(a2, "r2")))), nobs_row(list(a1, a2)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel B: Alignment with analyst expectations}} \\\\",
  coef_rows("\\quad Price-target-implied return", list(b1, b2), "z_pt"),
  "\\midrule", trow("Controls", c("Log size", "Log size")),
  trow("Fixed effects", c("Quarter", "Quarter")), nobs_row(list(b1, b2)),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel C: Cross-manager dispersion of each measure}} \\\\",
  coef_rows("\\quad First-impression dispersion", list(c1, c2), "z_first_ret_disp"),
  "\\midrule", trow("Fixed effects", c("Quarter", "Quarter")), nobs_row(list(c1, c2)),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:validation", lines, "t01_validation.tex")
