# =============================================================================
#  ia_E_share_offset.R -- INTERNET APPENDIX tab:share_offset: offsetting trade
#  measured in shares rather than portfolio weights (baseline universe A).
#
#  fund f in stock i at report t, as a fraction of shares outstanding:
#     dS = (adjsh_t - adjsh_{t-1}) / adjsh_t * sh_t / SO_t
#  (spell start = full buy); full sales to zero enter as minus the prior report's
#  ownership fraction (derived/exits_trades.parquet, 05_build_exits_churn.R). Across a
#  stock's solo-managed diversified funds (>= 3 managers): Gross = sum |dS|,
#  Net = |sum dS|, Offset = Gross - Net. Dispersions from the completed-history
#  population (04_build_completed_panel.R); common sample with finite first-
#  impression, belief and analyst dispersion, log |net trade| and manager count;
#  zero-churn stock-quarters excluded. Outcomes and dispersions standardized
#  within quarter; log size raw; quarter fixed effects; two-way (stock, quarter)
#  clustering; stars from the clustered p-value.
#
#  Needs: 04_build_completed_panel.R (A), 05_build_exits_churn.R.
#  Output: output/tables/ta21_share_based_trade.tex
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
if (UNIVERSE != "A") stop("tab:share_offset is the baseline (A) exhibit")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)

mfq  <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
nm   <- mfq[, .(nf = uniqueN(manager)), by = .(fundno, yq)]
solo <- merge(mfq, nm, by = c("fundno","yq"))[nf == 1L, .(fundno, yq, manager)]; rm(mfq, nm)

h <- read_panel("holdings_panel", c("fundno","yq","permno","shares","adjshares","shrout","n_holdings","spell_id","holding_age"))
h[, fundno := as.integer(fundno)]
setorder(h, spell_id, yq)
h[, adjs_prev := shift(adjshares, 1L), by = spell_id]
h[holding_age == 1L | is.na(adjs_prev), adjs_prev := 0]
h[, so := shrout * 1000]
h[, dS := fifelse(adjshares > 0 & so > 0, (adjshares - adjs_prev) / adjshares * shares / so, NA_real_)]
h <- h[is.finite(dS) & n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
ex <- as.data.table(arrow::read_parquet(file.path(DERIV_DIR, "exits_trades.parquet"), col_select = c("fundno","yq","permno","dS")))
h <- rbind(h[, .(fundno, yq, permno, dS)], ex[is.finite(dS), .(fundno = as.integer(fundno), yq, permno, dS)]); rm(ex); gc()

hm <- merge(h, solo, by = c("fundno","yq")); rm(h); gc()
g  <- hm[, .(net = sum(dS), gross = sum(abs(dS)), nmgr = uniqueN(manager)), by = .(permno, yq)][nmgr >= MIN_MGR]
rm(hm); gc()
g[, offset := gross - abs(net)]
g <- merge(g, read_completed(c("permno","yq","first_ret_disp","belief_disp","analyst_disp")), by = c("permno","yq"))
g <- merge(g, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"), all.x = TRUE)
cancel_mean <- g[gross > 0, mean(offset / gross, na.rm = TRUE)]
share0      <- g[, mean(offset <= 0, na.rm = TRUE)]
g <- g[offset > 0 & is.finite(logme)]
for (v in c("first_ret_disp","belief_disp","analyst_disp")) g[, (paste0("z_", v)) := zscore(get(v)), by = yq]
g[, z_net_trade := zscore(log(pmax(abs(net), 1e-12))), by = yq]
g[, z_n_mgr := zscore(nmgr),        by = yq]
g[, y_off   := zscore(log(offset)), by = yq]
g[, y_gross := zscore(log(gross)),  by = yq]
g[, y_net   := zscore(log(pmax(abs(net), 1e-12))), by = yq]
g <- g[is.finite(z_first_ret_disp) & is.finite(z_belief_disp) & is.finite(z_analyst_disp) & is.finite(z_net_trade) & is.finite(z_n_mgr)]
cat(sprintf("share-based churn: %s stock-quarters | offset/gross mean %.3f | zero-offset share %.4f\n", big(nrow(g)), cancel_mean, share0))

CT <- ~ permno + yq
o1  <- feols(y_off   ~ z_first_ret_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
o2  <- feols(y_off   ~ z_first_ret_disp + z_analyst_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
o3  <- feols(y_off   ~ z_belief_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
gr1 <- feols(y_gross ~ z_first_ret_disp + z_n_mgr + logme | yq, g, cluster = CT)
nt1 <- feols(y_net   ~ z_first_ret_disp + z_n_mgr + logme | yq, g, cluster = CT)
ms <- list(o1, o2, o3, gr1, nt1)
fwrite(rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(ms[[k]])) })),
  file.path(IAE_OUT, "share_offset_coefficients.csv"))
lines <- c("\\begin{tabular}{lccccc}", "\\toprule",
  "\\multicolumn{6}{l}{\\textbf{Panel A: Stock-quarter regressions}}\\\\",
  trow("", c("\\multicolumn{3}{c}{Log offsetting churn}", "\\multicolumn{1}{c}{Log gross trade}", "\\multicolumn{1}{c}{Log net trade}")),
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-5}\\cmidrule(lr){6-6}", num_head(5), "\\midrule",
  coef_rows("First-impression dispersion", ms, "z_first_ret_disp"),
  coef_rows("Analyst-forecast dispersion", ms, "z_analyst_disp"),
  coef_rows("Belief dispersion", ms, "z_belief_disp"),
  coef_rows("Log size", ms, "logme"),
  coef_rows("Number of managers", ms, "z_n_mgr"),
  coef_rows("$|$Net trade$|$", ms, "z_net_trade"),
  "\\midrule", trow("Fixed effects", rep("Quarter", 5)), nobs_row(ms),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{6}{l}{\\textbf{Panel B: Summary measures}}\\\\",
  sprintf("Offsetting share of gross trade (offset/gross) & \\multicolumn{5}{c}{mean %.2f} \\\\", cancel_mean),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:share_offset", lines, "ta21_share_based_trade.tex")
