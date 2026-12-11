# =============================================================================
#  main_09_offsetting.R -- Table tab:offsetting and Figure f09_offsetting.
#
#  Offsetting churn across a stock's solo managers, Offset = sum_m |a_m| -
#  |sum_m a_m| with a_m the manager's weight-based active trade (w - w_bh), where
#  full sales to zero enter as a trade of -w_bh (05_build_exits_churn.R) and purchases
#  from zero as +w. Columns 1-3: log offsetting churn (standardized within
#  quarter; zero-churn stock-quarters excluded) on first-impression dispersion,
#  first-impression and analyst dispersion, or belief dispersion, controlling for
#  log |net trade| and the number of distinct managers (both standardized within
#  quarter) and log size; common sample. Columns 4-5: log turnover on
#  first-impression dispersion, raw and with log size, the number of managers
#  and log current volatility; common sample of stock-quarters with >= 3
#  managers. Dispersions from the completed-history population
#  (04_build_completed_panel.R). Quarter fixed effects; two-way (stock, quarter)
#  clustering.
#
#  Output: output/tables/t09_offsetting.tex, output/figures/f09_offsetting.{pdf,png},
#          output/v5_main/offsetting_facts.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)

exf <- file.path(DERIV_DIR, "exits_trades.parquet")
if (!file.exists(exf)) stop("run 05_build_exits_churn.R first")
av  <- read_panel("active_panel", c("fundno","yq","permno","active_w","n_holdings"))
av[, fundno := as.integer(fundno)]
ex  <- as.data.table(arrow::read_parquet(exf, col_select = c("fundno","yq","permno","active_w","n_holdings")))
ex[, fundno := as.integer(fundno)]
av  <- rbind(av, ex); rm(ex)
av  <- av[n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
nm  <- mfq[, .(nf = uniqueN(manager)), by = .(fundno, yq)]
solo <- merge(mfq, nm, by = c("fundno","yq"))[nf == 1L, .(fundno, yq, manager)]
am  <- merge(av, solo, by = c("fundno","yq")); rm(av); gc()

g <- am[, .(net = sum(active_w), gross = sum(abs(active_w)), nmgr = uniqueN(manager)),
        by = .(permno, yq)][nmgr >= MIN_MGR]
g[, offset := gross - abs(net)]
rm(am); gc()
d <- read_completed(c("permno","yq","first_ret_disp","first_ret_disp_ssn","belief_disp","analyst_disp"))
g <- merge(g, d, by = c("permno","yq"))
g <- merge(g, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"), all.x = TRUE)
g[, cancel := offset / gross]
share0      <- g[, mean(offset <= 0, na.rm = TRUE)]
cancel_mean <- g[, mean(cancel, na.rm = TRUE)]
cancel_med  <- g[, median(cancel, na.rm = TRUE)]
g <- g[offset > 0]
g[, y_off := zscore(log(offset)), by = yq]
for (v in c("first_ret_disp","belief_disp","analyst_disp"))
  g[, (paste0("z_", v)) := zscore(get(v)), by = yq]
g[, z_net_trade := zscore(log(pmax(abs(net), 1e-8))), by = yq]
g[, z_n_mgr     := zscore(nmgr), by = yq]
g <- g[is.finite(y_off) & is.finite(logme)]
g <- g[is.finite(z_first_ret_disp) & is.finite(z_belief_disp) & is.finite(z_analyst_disp) &
       is.finite(z_net_trade) & is.finite(z_n_mgr)]
cat(sprintf("offsetting sample: %s stock-quarters\n", big(nrow(g))))

CT <- ~ permno + yq
m1 <- feols(y_off ~ z_first_ret_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
m2 <- feols(y_off ~ z_first_ret_disp + z_analyst_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
m3 <- feols(y_off ~ z_belief_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
mo <- feols(log(offset) ~ z_first_ret_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
pctSD <- 100 * (exp(coef(mo)["z_first_ret_disp"]) - 1)

dv <- read_completed(c("permno","yq","first_ret_disp","n_mgr","logme","rvol_trail","turnover"))
dv[, z_first_ret_disp := zscore(first_ret_disp), by = yq]
dv[, z_n_mgr          := zscore(n_mgr),          by = yq]
dv[, lrvol_trail      := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
dv[, ltn              := log(pmin(pmax(turnover, 1e-4), 200))]
tv <- dv[is.finite(turnover) & turnover > 0 & is.finite(logme) & is.finite(lrvol_trail) &
         is.finite(z_n_mgr) & is.finite(z_first_ret_disp)]
t_raw  <- feols(ltn ~ z_first_ret_disp | yq, tv, cluster = CT)
t_ctrl <- feols(ltn ~ z_first_ret_disp + logme + z_n_mgr + lrvol_trail | yq, tv, cluster = CT)
fwrite(data.table(cancel_mean = cancel_mean, cancel_med = cancel_med, share0 = share0, pctSD = pctSD,
                  turnover_pct_per_sd = 100 * (exp(coef(t_ctrl)["z_first_ret_disp"]) - 1)),
       file.path(OUTD, "offsetting_facts.csv"))
cat(sprintf("cancel share mean %.3f median %.3f | zero-offset share %.4f | +1 SD => %+.1f%% churn\n",
            cancel_mean, cancel_med, share0, pctSD))

ms <- list(m1, m2, m3, t_raw, t_ctrl)
lines <- c("\\begin{tabular}{lccccc}", "\\toprule",
  trow("Dependent variable", c("\\multicolumn{3}{c}{Log offsetting churn}", "\\multicolumn{2}{c}{Log turnover}")),
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}", num_head(5), "\\midrule",
  coef_rows("First-impression dispersion", ms, "z_first_ret_disp"),
  coef_rows("Analyst-forecast dispersion", ms, "z_analyst_disp"),
  coef_rows("Belief dispersion", ms, "z_belief_disp"),
  coef_rows("Current volatility", ms, "lrvol_trail"),
  coef_rows("Log size", ms, "logme"),
  coef_rows("Number of managers", ms, "z_n_mgr"),
  coef_rows("$|$Net trade$|$", ms, "z_net_trade"),
  "\\midrule", trow("Fixed effects", rep("Quarter", 5)), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:offsetting", lines, "t09_offsetting.tex")

## ----- FIGURE: added-variable plot (controls partialled out of both sides) -----
gg <- g[is.finite(y_off) & is.finite(z_first_ret_disp) & is.finite(z_net_trade) &
        is.finite(z_n_mgr) & is.finite(logme) & first_ret_disp > 0]
gg[, ry := resid(feols(y_off            ~ z_net_trade + z_n_mgr + logme | yq, gg))]
gg[, rx := resid(feols(z_first_ret_disp ~ z_net_trade + z_n_mgr + logme | yq, gg))]
gg[, xb := pmin(pmax(ceiling(frank(rx, ties.method="first")/.N*10),1L),10L)]
fd <- gg[, { m <- mean(ry); s <- sd(ry)/sqrt(.N); .(b = m, lo = m-1.96*s, hi = m+1.96*s) },
         by = xb][order(xb)]
fwrite(fd, file.path(OUTD, "offsetting_figure_bins.csv"))
p <- ggplot(fd, aes(xb, b)) +
  ref_line(0) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "First-impression-dispersion decile (residual, net of controls)",
       y = "Offsetting churn (residual)")
save_fig(p, "f09_offsetting", w = 8.4, h = 4.4)
cat("-> f09_offsetting.{pdf,png}\n")
