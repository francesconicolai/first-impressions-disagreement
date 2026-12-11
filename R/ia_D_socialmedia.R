# =============================================================================
#  ia_D_socialmedia.R -- INTERNET APPENDIX tab:socialmedia: first-impression
#  dispersion and the StockTwits disagreement measure of Cookson and Niessner.
#
#  belief, first-impression, and first-purchase earnings-yield dispersion use the
#  completed-history managers (the same managers within each stock-quarter;
#  08_build_disag_extensions.R), columns 1-3 use identical observations, and the
#  offsetting-churn column counts full sales to zero as active trades. Quarterly
#  social-media disagreement averages days with at least two messages; at least
#  five such days. Quarter FE; stock-and-quarter clustering; stars from the
#  clustered p-value. Output: output/tables/ta23_external.tex.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")
MIN_MSG <- 2L; MIN_DAYS <- 5L
EXT <- file.path(DATA_ROOT, "external", "cookson")
e1 <- new.env(); load(file.path(EXT, "CooksonNiessner_Disagreement.RData"), envir = e1)
st <- get(ls(e1)[1], envir = e1); setDT(st); rm(e1)
st[, yq := year(date) * 4L + (month(date) - 1L) %/% 3L]
stq <- st[num_messages_all >= MIN_MSG, .(st_dis = mean(dis_all), st_days = .N), by = .(permno, yq)]
msgs <- st[, .(st_msgs = sum(num_messages_all)), by = .(permno, yq)]
stq <- merge(stq, msgs, by = c("permno","yq"))[st_days >= MIN_DAYS]; rm(st); gc()

d <- iad_read("completed_stock_quarters_A", c("permno","yq","belief_disp","first_ret_disp","first_eps_disp","analyst_disp","n_mgr","logme","rvol_trail"))
d <- merge(d, stq, by = c("permno","yq"))
for (v in c("belief_disp","first_ret_disp","first_eps_disp","analyst_disp","st_dis")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d[, z_st_msgs := zscore(log1p(st_msgs)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
d <- d[is.finite(z_belief_disp) & is.finite(z_first_ret_disp) & is.finite(z_analyst_disp) & is.finite(z_st_dis) & is.finite(z_st_msgs) & is.finite(logme) & is.finite(lrvol_trail)]
CT <- ~ permno + yq
M <- list()
M[[1]] <- feols(z_st_dis ~ z_belief_disp + logme + lrvol_trail + z_st_msgs | yq, d, cluster = CT)
M[[2]] <- feols(z_st_dis ~ z_first_ret_disp + logme + lrvol_trail + z_st_msgs | yq, d, cluster = CT)
M[[3]] <- feols(z_st_dis ~ z_belief_disp + z_first_ret_disp + z_analyst_disp + logme + lrvol_trail + z_st_msgs | yq, d, cluster = CT)
M[[4]] <- feols(z_belief_disp ~ z_first_ret_disp + z_first_eps_disp + z_analyst_disp + z_st_dis + z_st_msgs | yq,
                d[is.finite(first_eps_disp) & is.finite(analyst_disp)], cluster = CT)
## offsetting churn on the matched window, full exits included
g <- iad_read("offsetting_with_controls_exits")[offset > 0]
g <- merge(g, d[, .(permno, yq, z_first_ret_disp, z_st_dis, z_st_msgs, logme)], by = c("permno","yq"))
g[, y_off := zscore(log(offset)), by = yq]; g[, z_net_trade := zscore(log(pmax(abs(net), 1e-8))), by = yq]; g[, z_n_mgr := zscore(nmgr), by = yq]
g <- g[is.finite(y_off) & is.finite(logme)]
M[[5]] <- feols(y_off ~ z_first_ret_disp + z_st_dis + z_st_msgs + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
lab <- c(z_first_ret_disp = "First-impression dispersion", z_first_eps_disp = "First-purchase earnings-yield dispersion",
         z_st_dis = "Social-media disagreement", z_st_msgs = "Social-media attention (log messages)", z_analyst_disp = "Analyst-forecast dispersion",
         z_belief_disp = "Belief dispersion", lrvol_trail = "Current volatility", logme = "Log size", z_n_mgr = "Number of managers", z_net_trade = "$|$Net trade$|$")
rows <- unlist(lapply(names(lab), function(v) {
  b <- sapply(M, function(m) { ct <- coeftable(m); if (v %in% rownames(ct)) pcell(ct[v, 1], ct[v, 4]) else "" })
  t <- sapply(M, function(m) { ct <- coeftable(m); if (v %in% rownames(ct)) t_cell(ct[v, 3]) else "" })
  c(sprintf("%s & %s \\\\", lab[[v]], paste(b, collapse = " & ")), sprintf(" & %s \\\\", paste(t, collapse = " & "))) }))
write_fragment("tab:socialmedia", c("\\begin{tabular}{lccccc}", "\\toprule",
  " & \\multicolumn{3}{c}{Social-media disagreement} & \\multicolumn{1}{c}{Belief dispersion} & \\multicolumn{1}{c}{Offsetting churn} \\\\",
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-5}\\cmidrule(lr){6-6}", " & (1) & (2) & (3) & (4) & (5) \\\\", "\\midrule", rows, "\\midrule",
  "Fixed effects & Quarter & Quarter & Quarter & Quarter & Quarter \\\\",
  sprintf("Observations & %s \\\\", paste(sapply(M, function(m) big(m$nobs)), collapse = " & ")),
  "\\bottomrule", "\\end{tabular}"), "ta23_external.tex")
