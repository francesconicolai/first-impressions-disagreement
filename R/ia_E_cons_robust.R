# =============================================================================
#  ia_E_cons_robust.R -- INTERNET APPENDIX tab:cons_robust (MF_UNIVERSE=A) and
#  tab:cons_robust_held (MF_UNIVERSE=HELD): robustness of disagreement and its
#  market consequences.
#
#  Completed-history population of the universe (04_build_completed_panel.R).
#  One complete-case stock-quarter sample: finite belief, entry-year and
#  first-full-year dispersion, size, market leverage, analyst coverage, analyst
#  dispersion, |EPS revision|, idiosyncratic variance, market beta, current
#  volatility, future volatility and turnover. Each cell is the dispersion
#  loading of y ~ z(disp) + controls + log current volatility + z(log size) with
#  quarter fixed effects. Columns: (1) future volatility on belief dispersion;
#  (2) future volatility on first-impression dispersion; (3) log turnover;
#  (4) belief dispersion on first-impression dispersion; (5) log offsetting churn
#  (full sales included, solo managers, controls of tab:offsetting col. 1: log
#  |net trade|, number of managers, raw log size) on the stock-quarters of the
#  complete-case sample. Panel B: first-full-year dispersion replaces the
#  entry-year dispersion. Panel C: belief dispersion x leverage and x beta in the
#  future-volatility regression. Two-way (stock, quarter) clustering; stars from
#  the normal cutoffs on the clustered t-statistic, as in the source.
#
#  Needs: 04_build_completed_panel.R (same universe), 05_build_exits_churn.R.
#  Output: output/tables/ta11_consequences_robust.tex (A),
#          output/tables/ta11_consequences_robust_held.tex (HELD)
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
if (!UNIVERSE %in% c("A", "HELD")) stop("tab:cons_robust is built for A or HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
CT <- ~ permno + yq

d  <- read_completed(c("permno","yq","belief_disp","first_ret_disp","first_ret_disp_y1","analyst_disp",
                       "rvol_fwd","rvol_trail","turnover","logme"))
d  <- merge(d, read_panel("comp_chars",   c("permno","yq","debt")),         by = c("permno","yq"), all.x = TRUE)
d  <- merge(d, read_panel("ibes_coverage", c("permno","yq","numest")),      by = c("permno","yq"), all.x = TRUE)
d  <- merge(d, read_panel("factor_betas",  c("permno","yq","b_mktrf","ivar")), by = c("permno","yq"), all.x = TRUE)
d  <- merge(d, read_panel("ibes_signals",  c("permno","yq","EPS_REV")),     by = c("permno","yq"), all.x = TRUE)
d[, me := exp(logme)]; d[, mlev := pmin(pmax((debt * 1e3) / (debt * 1e3 + me), 0), 1)]
d[, zbd := zscore(belief_disp), by = yq]; d[, zfr := zscore(first_ret_disp), by = yq]; d[, zsz := zscore(logme), by = yq]
d[, zssn := zscore(first_ret_disp_y1), by = yq]
d[, zlev := zscore(mlev), by = yq]; d[, zcov := zscore(log1p(numest)), by = yq]
d[, zad := zscore(analyst_disp), by = yq]; d[, zrev := zscore(abs(EPS_REV)), by = yq]
d[, zivol := zscore(log(pmin(pmax(ivar, 1e-4), 0.25))), by = yq]; d[, zbeta := zscore(b_mktrf), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3))]
d[, y_vol := zscore(rvol_fwd), by = yq]; d[, lturn := log(pmin(pmax(turnover, 1e-4), 200))]
d <- d[is.finite(zbd) & is.finite(zfr) & is.finite(zssn) & is.finite(zsz) & is.finite(zlev) & is.finite(zcov) &
       is.finite(zad) & is.finite(zrev) & is.finite(zivol) & is.finite(zbeta) & is.finite(lrvol_trail) &
       is.finite(y_vol) & is.finite(lturn)]
cat(sprintf("%s complete-case sample: %s stock-quarters\n", UNIVERSE, big(nrow(d))))

## ---- offsetting churn (weight-based active trade, full sales included) ------------
exf <- file.path(DERIV_DIR, "exits_trades.parquet")
if (!file.exists(exf)) stop("run 05_build_exits_churn.R first")
av  <- read_panel("active_panel", c("fundno","yq","permno","active_w","n_holdings")); av[, fundno := as.integer(fundno)]
ex  <- as.data.table(arrow::read_parquet(exf, col_select = c("fundno","yq","permno","active_w","n_holdings")))
ex[, fundno := as.integer(fundno)]
av  <- rbind(av, ex)[n_holdings %between% c(MIN_HOLD, MAX_HOLD)]; rm(ex)
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
solo <- merge(mfq, mfq[, .(nf = uniqueN(manager)), by = .(fundno, yq)], by = c("fundno","yq"))[nf == 1L, .(fundno, yq, manager)]
gch <- merge(av, solo, by = c("fundno","yq"))[, .(net = sum(active_w), gross = sum(abs(active_w)), nmgr = uniqueN(manager)),
                                              by = .(permno, yq)][nmgr >= MIN_MGR]
rm(av, mfq, solo); gc()
gch[, offset := gross - abs(net)]
gch <- merge(gch, d[, .(permno, yq, first_ret_disp, first_ret_disp_y1)], by = c("permno","yq"))
gch <- merge(gch, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"), all.x = TRUE)
gch <- gch[offset > 0]
gch[, y_off := zscore(log(offset)),              by = yq]
gch[, zfrc  := zscore(first_ret_disp),           by = yq]
gch[, zssnc := zscore(first_ret_disp_y1),        by = yq]
gch[, znet  := zscore(log(pmax(abs(net), 1e-8))), by = yq]
gch[, znm   := zscore(nmgr),                     by = yq]
gch <- gch[is.finite(y_off) & is.finite(logme)]
cbase <- feols(y_off ~ zfrc  + znet + znm + logme | yq, gch, cluster = CT)
cssn  <- feols(y_off ~ zssnc + znet + znm + logme | yq, gch, cluster = CT)

## ---- Panel A / B / C ------------------------------------------------------------
fit1 <- function(lhs, x, rhs) feols(as.formula(sprintf("%s ~ %s + %s | yq", lhs, x, rhs)), d, cluster = CT)
specs <- list(c("Baseline (size, current volatility)", "lrvol_trail + zsz"),
              c("$+$ Leverage",                        "zlev + lrvol_trail + zsz"),
              c("$+$ Analyst-information controls",    "zcov + zad + zrev + lrvol_trail + zsz"),
              c("$+$ Idiosyncratic volatility",        "zivol + lrvol_trail + zsz"),
              c("$+$ Market beta",                     "zbeta + lrvol_trail + zsz"))
rec <- list()
cell2 <- function(m, v) { if (is.null(m)) return(c("", "")); ct <- coeftable(m)
  rec[[length(rec) + 1L]] <<- data.table(term = v, b = ct[v, 1], se = ct[v, 2], t = ct[v, 3], N = nobs(m))
  c(coef_cell(ct[v, 1], ct[v, 3]), t_cell(ct[v, 3])) }
block <- function(label, cells) c(trow(label, vapply(cells, `[`, "", 1)), trow("", vapply(cells, `[`, "", 2)))
rowsA <- unlist(lapply(seq_along(specs), function(i) { s <- specs[[i]]
  block(paste0("\\quad ", s[1]), list(cell2(fit1("y_vol", "zbd", s[2]), "zbd"), cell2(fit1("y_vol", "zfr", s[2]), "zfr"),
                                      cell2(fit1("lturn", "zfr", s[2]), "zfr"), cell2(fit1("zbd", "zfr", s[2]), "zfr"),
                                      if (i == 1L) cell2(cbase, "zfrc") else c("", ""))) }))
rowB <- block("\\quad First-full-year dispersion",
  list(c("", ""), cell2(fit1("y_vol", "zssn", "lrvol_trail + zsz"), "zssn"), cell2(fit1("lturn", "zssn", "lrvol_trail + zsz"), "zssn"),
       cell2(fit1("zbd", "zssn", "lrvol_trail + zsz"), "zssn"), cell2(cssn, "zssnc")))
vlev <- feols(y_vol ~ zbd * zlev  + lrvol_trail + zsz | yq, d, cluster = CT)
vbet <- feols(y_vol ~ zbd * zbeta + lrvol_trail + zsz | yq, d, cluster = CT)
irow <- function(label, m, v) { cc <- cell2(m, v)
  c(paste0(label, " & ", cc[1], " & & & &", EOL), paste0(" & ", cc[2], " & & & &", EOL)) }
fwrite(rbindlist(rec), file.path(IAE_OUT, sprintf("cons_robust_%s.csv", UNIVERSE)))
lines <- c("\\begin{tabular}{lccccc}", "\\toprule", num_head(5),
  trow("Outcome", c("\\shortstack{Future\\\\volatility}", "\\shortstack{Future\\\\volatility}", "Turnover",
                    "\\shortstack{Belief\\\\dispersion}", "\\shortstack{Offsetting\\\\churn}")),
  trow("Dispersion measure", c("\\shortstack{Belief\\\\dispersion}", "\\multicolumn{4}{c}{First-impression dispersion}")),
  "\\cmidrule(lr){3-6}", "\\midrule",
  "\\multicolumn{6}{l}{\\textbf{Panel A: Alternative controls, added separately}}\\\\", rowsA,
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{6}{l}{\\textbf{Panel B: First-full-year experience, same managers}}\\\\", rowB,
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{6}{l}{\\textbf{Panel C: Belief-dispersion interactions}}\\\\",
  irow("\\quad Belief dispersion $\\times$ leverage", vlev, "zbd:zlev"),
  irow("\\quad Belief dispersion $\\times$ market beta", vbet, "zbd:zbeta"),
  "\\midrule", trow("Fixed effects", rep("Quarter", 5)),
  trow("Observations", c(rep(big(nrow(d)), 4), big(nobs(cbase)))),
  "\\bottomrule", "\\end{tabular}")
if (UNIVERSE == "A") write_iae("tab:cons_robust", lines, "ta11_consequences_robust.tex") else
  write_iae("tab:cons_robust_held", lines, "ta11_consequences_robust_held.tex")
