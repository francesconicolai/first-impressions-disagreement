# =============================================================================
#  main_02_summary.R -- Table tab:summary: summary statistics (Option A universe).
#
#  Panel A (fund-stock-quarter): the screened Option A panel (10-499 holdings),
#  positive and eligible zero positions; perceived alpha and its components are
#  monthly gamma = 1 indices times twelve; the active weight is w - w_bh with the
#  buy-and-hold weight of zero positions carried forward from the prior report
#  (the tab:validation construction, before the valid-prior-weight screen);
#  holding age on positive positions; first-impression and trailing four-quarter
#  returns from add_first_impression().
#  Panels B-C (stock-quarter): the stock-quarters of the Panel A universe matched
#  to the CRSP stock-quarter panel; ownership breadth from positive positions.
#  Panel D: the completed-history stock-quarters (04_build_completed_panel.R) and
#  offsetting churn of solo managers of screened funds with full sales
#  (05_build_exits_churn.R), >= 3 managers.  Panel E: manager careers.
#  and summary_stats.R (Panel E).
#
#  Output: output/tables/t0_summary.tex, output/v5_main/summary_values.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
if (UNIVERSE != "A") stop("tab:summary is the Option A table; see IA tab:summary_held")
VALS <- list()
srow <- function(label, x, dg) {
  x <- x[is.finite(x)]; q <- quantile(x, c(.25, .5, .75))
  VALS[[length(VALS) + 1L]] <<- data.table(variable = label, N = length(x), mean = mean(x), sd = sd(x), p25 = q[1], median = q[2], p75 = q[3])
  trow(paste0("\\quad ", label), c(big(length(x)), fmt_num(c(mean(x), sd(x), q), dg)))
}
panel <- function(title) sprintf("\\multicolumn{7}{l}{\\textbf{%s}}\\\\", title)

## ---- Panel A ---------------------------------------------------------------------
ap <- read_panel("alpha_panel", c("fundno","permno","yq","w","alpha","alpha_fac","alpha_idio","n_holdings","holding_age","held"))[
        n_holdings >= MIN_HOLD & n_holdings <= MAX_HOLD]
cat(sprintf("universe: %s rows (%s positive), %s funds, %s stocks\n", big(nrow(ap)), big(sum(ap$held)), big(uniqueN(ap$fundno)), big(uniqueN(ap$permno))))
rA <- c(srow("Number of holdings", ap$n_holdings, 0), srow("Portfolio weight", ap$w, 4))
# active weight (tab:validation construction; shared files from main_01_validation.R / analyst_validation_sample.R)
shared <- file.path(PKG_ROOT, "output", "revision_checks", "shared")
pf <- file.path(shared, "passive_at_next_report.parquet"); cf <- file.path(shared, "prior_report_calendar.parquet")
if (!file.exists(pf) || !file.exists(cf)) stop("run main_01_validation.R first (builds the prior-report files)")
v <- ap[is.finite(w) & is.finite(alpha), .(fundno = as.integer(fundno), permno, yq, w, held)]
av <- read_panel("active_panel", c("fundno","permno","yq","active_w")); av[, fundno := as.integer(fundno)]
dh <- merge(v[held == TRUE], av, by = c("fundno","permno","yq")); rm(av); gc()
z <- merge(v[held == FALSE], as.data.table(arrow::read_parquet(cf)), by = c("fundno","yq"))
z <- merge(z, as.data.table(arrow::read_parquet(pf)), by = c("fundno","permno","yq"), all.x = TRUE)
z[is.na(passive), passive := 0]; z[, active_w := -passive]
aw <- c(dh$active_w, z$active_w); rm(v, dh, z); gc()
rA <- c(rA, srow("Active weight ($w-w^{bh}$)", aw, 4)); rm(aw)
rA <- c(rA, srow("Perceived alpha (annualised)", ALPHA_ANN * ap$alpha, 4),
        srow("\\quad factor component (annualised)", ALPHA_ANN * ap$alpha_fac, 4),
        srow("\\quad idiosyncratic component (annualised)", ALPHA_ANN * ap$alpha_idio, 4),
        srow("Holding age (fund reports; positive positions)", ap[held == TRUE, holding_age], 1))
keys <- unique(ap[, .(permno, yq)])
ap[, c("alpha","alpha_fac","alpha_idio","w","n_holdings","holding_age") := NULL]
ap <- add_first_impression(ap, build_r4f())
rA <- c(rA, srow("First-impression return (4 quarters)", ap$first4, 3),
        srow("Recent (trailing) return (4 quarters)", ap$rec4, 3))
rm(ap); gc()

## ---- Panels B and C --------------------------------------------------------------
sq <- read_panel("stock_qret", c("permno","yq","qret","logme"))
specs <- list(stock_rvol = "rvol_trail", stock_turnover = c("turnover","qdvol"), ibes_signals = "DISP", comp_chars = c("debt","be"),
              factor_betas = c("b_mktrf","ivar"), ibes_coverage = "numest", short_interest = "sir", earnings_surprise = "abs_sue")
for (n in names(specs)) sq <- merge(sq, read_panel(n, c("permno","yq", specs[[n]])), by = c("permno","yq"), all.x = TRUE)
hp <- .read(BUILD_DIR, "alpha_panel", c("fundno","permno","yq","n_holdings"))[n_holdings >= MIN_HOLD & n_holdings <= MAX_HOLD]
brd <- merge(hp[, .(nh = uniqueN(fundno)), by = .(permno, yq)], hp[, .(ntot = uniqueN(fundno)), by = yq], by = "yq"); brd[, breadth := nh / ntot]
sq <- merge(sq, brd[, .(permno, yq, breadth)], by = c("permno","yq"), all.x = TRUE); sq[is.na(breadth), breadth := 0]
rm(hp, brd); gc()
sq[, me := exp(logme)]; sq[, mlev := pmin(pmax((debt * 1e3) / (debt * 1e3 + me), 0), 1)]; sq[, bm := (be * 1e3) / me]; sq[be <= 0, bm := NA_real_]
sq[, ivol := sqrt(pmin(pmax(ivar, 1e-4), .25) * 12)]; sq[, ldvol := log1p(qdvol)]; sq[, qret_ann := qret * 4]
s <- merge(sq, keys, by = c("permno","yq")); rm(sq); gc()
rB <- c(srow("Quarterly return (annualised)", s$qret_ann, 3), srow("Log market cap", s$logme, 2), srow("Book-to-market", s$bm, 2),
        srow("Market leverage", s$mlev, 2), srow("Market beta", s$b_mktrf, 2), srow("Idiosyncratic volatility (annualised)", s$ivol, 3),
        srow("Realised volatility (annualised)", s$rvol_trail, 3))
rC <- c(srow("Turnover", s$turnover, 2), srow("Log dollar volume", s$ldvol, 2), srow("Ownership breadth", s$breadth, 3),
        srow("Number of analysts", s$numest, 1), srow("Analyst-forecast dispersion", s$DISP, 3), srow("Short-interest ratio", s$sir, 4),
        srow("Earnings surprise ($|$SUE$|$)", s$abs_sue, 4))
rm(s); gc()

## ---- Panel D ---------------------------------------------------------------------
dp <- as.data.table(arrow::read_parquet(file.path(DERIV_DIR, paste0("completed_stock_quarters", UNIV_SUFFIX, ".parquet"))))
ac <- read_panel("active_panel", c("fundno","yq","permno","active_w","n_holdings"))[n_holdings >= MIN_HOLD & n_holdings <= MAX_HOLD]
ac[, fundno := as.integer(fundno)]
ex <- as.data.table(arrow::read_parquet(file.path(DERIV_DIR, "exits_trades.parquet"), col_select = c("fundno","yq","permno","active_w","n_holdings")))
ac <- rbind(ac, ex[, fundno := as.integer(fundno)]); rm(ex)
mf <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mf[, fundno := as.integer(fundno)]
nf <- mf[, .(nmgrf = uniqueN(manager)), by = .(fundno, yq)][nmgrf == 1L]
solo <- merge(mf, nf[, .(fundno, yq)], by = c("fundno","yq")); rm(nf)
am <- merge(ac, solo, by = c("fundno","yq")); rm(ac, solo); gc()
g <- am[, .(net = sum(active_w), gross = sum(abs(active_w)), nmgr = uniqueN(manager)), by = .(permno, yq)][nmgr >= 3]
g[, offset := gross - abs(net)]; rm(am); gc()
dp <- merge(dp, g[, .(permno, yq, offset, gross)], by = c("permno","yq"), all.x = TRUE)
cat(sprintf("offsetting share of gross trade: mean %.3f, median %.3f\n", dp[gross > 0, mean(offset / gross)], dp[gross > 0, median(offset / gross)]))
rD <- c(srow("Managers per stock-quarter", dp$n_mgr, 1), srow("Belief dispersion", dp$belief_disp, 3),
        srow("First-impression dispersion", dp$first_ret_disp, 3), srow("First-purchase earnings-yield dispersion", dp$first_eps_disp, 3),
        srow("Analyst-forecast dispersion", dp$analyst_disp, 3), srow("Offsetting churn", dp$offset, 4))
# Disagreement-sample stock medians quoted in Section 2.2
dm <- merge(dp[, .(permno, yq)], read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"), all.x = TRUE)
dm <- merge(dm, read_panel("stock_turnover", c("permno","yq","turnover")), by = c("permno","yq"), all.x = TRUE)
dm <- merge(dm, read_panel("ibes_coverage", c("permno","yq","numest")), by = c("permno","yq"), all.x = TRUE)
cat(sprintf("disagreement sample medians: mcap $%.2fB, turnover %.1f%%, analysts %.1f\n",
            exp(median(dm$logme, na.rm = TRUE)) / 1e6, 100 * median(dm$turnover, na.rm = TRUE), median(dm$numest, na.rm = TRUE)))
rm(dm)

## ---- Panel E ---------------------------------------------------------------------
car <- read_mgr("manager_careers", c("manager","n_funds","career_span_yrs","total_tenure_yrs"))
car <- car[manager %in% unique(mf$manager)]
car[, avg_tenure_yrs := total_tenure_yrs / n_funds]
solo_share <- mf[, .(nm = uniqueN(manager)), by = .(fundno, yq)][, mean(nm == 1L)]
rE <- c(srow("Funds run per manager", car$n_funds, 1), srow("Career span (years)", car$career_span_yrs, 1),
        srow("Tenure per fund (years)", car$avg_tenure_yrs, 1),
        trow("\\quad Solo-managed share of manager-matched fund-quarters", c("", sprintf("%.2f", solo_share), "", "", "", "")))
cat(sprintf("managers: %s\n", big(uniqueN(mf$manager))))

fwrite(rbindlist(VALS), file.path(OUTD, "summary_values.csv"))
lines <- c("\\begin{tabular}{lrrrrrr}", "\\toprule", trow("Variable", c("N","Mean","SD","P25","Median","P75")), "\\midrule",
  panel("Panel A: Holdings and beliefs (fund-stock-quarter)"), rA, "\\midrule[\\heavyrulewidth]",
  panel("Panel B: Stock characteristics and risk (stock-quarter)"), rB, "\\midrule[\\heavyrulewidth]",
  panel("Panel C: Trading and information (stock-quarter)"), rC, "\\midrule[\\heavyrulewidth]",
  panel("Panel D: Disagreement (stock-quarter, $\\geq 3$ managers)"), rD, "\\midrule[\\heavyrulewidth]",
  panel("Panel E: Managers and careers"), rE, "\\bottomrule", "\\end{tabular}")
write_fragment("tab:summary", lines, "t0_summary.tex")
