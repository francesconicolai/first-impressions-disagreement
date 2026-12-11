# =============================================================================
#  ia_E_gains_risk.R -- INTERNET APPENDIX tab:gains_risk: purchase-price
#  gains, volatility controls, and within-stock comparisons (baseline universe A).
#
#  s2_trading.R (Panels B and C).
#  Panel A: on the stock-quarters of tab:disagorigin (completed-history common
#  sample, recomputed here from 04_build_completed_panel.R output), belief
#  dispersion on first-impression dispersion and the cross-manager dispersion of
#  purchase-price gains: the log return from the quarter of the manager's first
#  purchase through t (columns 1-2), or the gain on the current position of each
#  holder, on stock-quarters with >= 3 holders (columns 3-4). Concurrent funds
#  once per manager; dispersions standardized within quarter.
#  Panel B: tab:offsetting column 1 (log offsetting churn with full sales on
#  first-impression dispersion, log |net trade|, number of managers, log size)
#  with log trailing volatility and log idiosyncratic variance, stock fixed
#  effects, and gain dispersion; belief dispersion in separate regressions.
#  Panel C: tab:announcements column 1 with size, volatility and idiosyncratic-
#  variance interactions with both windows, stock-by-window fixed effects, and
#  gain dispersion with its window interactions.
#  Two-way clustering (stock, quarter; stock, announcement quarter in Panel C);
#  stars from the clustered p-value.
#
#  Needs: 04_build_completed_panel.R (A), 05_build_exits_churn.R.
#  Output: output/tables/ta_gains_risk.tex
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
if (UNIVERSE != "A") stop("tab:gains_risk is the baseline (A) exhibit")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
CL <- ~ permno + yq; keys <- c("permno","yq")
zs <- function(x) (x - mean(x)) / sd(x)
cf <- function(m, v) { ct <- coeftable(m); c(paste0(fmt_num(ct[v, 1], 3), star_p(ct[v, 4])), t_cell(ct[v, 3])) }

## ---- tab:disagorigin common sample (A) ------------------------------------------------
D <- read_csq()
needed <- c("belief_disp","disp_idio","disp_fac","first_ret_disp","first_ret_disp_y1","first_eps_disp","analyst_disp","recent_ret")
D <- D[Reduce(`&`, lapply(D[, ..needed], is.finite))]
for (v in setdiff(needed, "recent_ret")) D[, (paste0("z_", v)) := zs(get(v)), by = yq]
D[, labs_recent := zs(abs(recent_ret)), by = yq]
D <- D[Reduce(`&`, lapply(D[, c(paste0("z_", setdiff(needed, "recent_ret")), "labs_recent"), with = FALSE], is.finite))]
cat(sprintf("origin common sample: %s stock-quarters\n", big(nrow(D))))

## ---- Panel A: gain dispersion ----------------------------------------------------------
cm <- read_deriv("manager_belief_panel", c("manager","fundno","permno","yq","held","alpha_static","alpha_idio","alpha_fac",
                                           "ret_mgr","ret_mgr1","mgr_first_ever","spell_first_ever"))
cm <- cm[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) &
         is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
sq <- read_panel("stock_qret", c("permno","yq","qret"))[!is.na(qret)]; sq[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
rng <- sq[, .(lo = min(yq), hi = max(yq)), by = permno]; gr <- rng[, .(yq = seq(lo, hi)), by = permno]
gr <- merge(gr, sq[, .(permno, yq, lgr)], by = keys, all.x = TRUE); gr[is.na(lgr), lgr := 0]
setorder(gr, permno, yq); gr[, cum := cumsum(lgr), by = permno]; cumt <- gr[, .(permno, yq, cum)]; rm(sq, rng, gr)
cm <- merge(cm, cumt[, .(permno, yq, c_t = cum)], by = keys, all.x = TRUE)
cm <- merge(cm, cumt[, .(permno, mgr_first_ever = yq + 1L, c_m = cum)], by = c("permno","mgr_first_ever"), all.x = TRUE)
cm[is.na(c_m), c_m := 0]
cm[, gain_mgr := c_t - c_m]
cm <- merge(cm, cumt[, .(permno, spell_first_ever = yq + 1L, c_s = cum)], by = c("permno","spell_first_ever"), all.x = TRUE)
cm[held == TRUE & is.na(c_s) & is.finite(spell_first_ever), c_s := 0]
cm[, gain_pos := fifelse(held == TRUE, c_t - c_s, NA_real_)]
z <- cm[, .(a = mean(alpha_static), r0 = first(ret_mgr), gm = first(gain_mgr), gp = mean(gain_pos, na.rm = TRUE)), by = .(manager, permno, yq)]
rm(cm, cumt); gc()
q <- z[, .(bd = sd(a), fd = sd(r0), gd = sd(gm), nm = .N, gdp = if (sum(is.finite(gp)) >= 3) sd(gp, na.rm = TRUE) else NA_real_),
       by = .(permno, yq)][nm >= 3]; rm(z); gc()
q <- merge(q, D[, .(permno, yq)], by = keys)
for (v in c("bd","fd","gd","gdp")) q[, (paste0("z_", v)) := zscore(get(v)), by = yq]
cat(sprintf("Panel A: %s stock-quarters\n", big(nrow(q))))
qp <- q[is.finite(z_gdp)]
A <- list(feols(z_bd ~ z_fd + z_gd | yq, q, cluster = CL), feols(z_bd ~ z_fd + z_gd | permno + yq, q, cluster = CL),
          feols(z_bd ~ z_fd + z_gdp | yq, qp, cluster = CL), feols(z_bd ~ z_fd + z_gdp | permno + yq, qp, cluster = CL))
gdisp <- q[, .(permno, yq, z_gd)]; rm(q, qp); gc()

## ---- Panel B: offsetting churn -----------------------------------------------------------
dm <- read_completed(c("permno","yq","first_ret_disp","belief_disp","analyst_disp","logme","rvol_trail"))
fb <- read_panel("factor_betas", c("permno","yq","ivar"))
av <- read_panel("active_panel", c("fundno","yq","permno","active_w","n_holdings")); av[, fundno := as.integer(fundno)]
ex <- as.data.table(arrow::read_parquet(file.path(DERIV_DIR, "exits_trades.parquet"), col_select = c("fundno","yq","permno","active_w","n_holdings")))
ex[, fundno := as.integer(fundno)]
av <- rbind(av, ex)[n_holdings %between% c(MIN_HOLD, MAX_HOLD)]; rm(ex)
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mfq[, fundno := as.integer(fundno)]
solo <- merge(mfq, mfq[, .(nf = uniqueN(manager)), by = .(fundno, yq)], by = c("fundno","yq"))[nf == 1L, .(fundno, yq, manager)]
g <- merge(av, solo, by = c("fundno","yq"))[, .(net = sum(active_w), gross = sum(abs(active_w)), nmgr = uniqueN(manager)),
                                            by = .(permno, yq)][nmgr >= MIN_MGR]
rm(av, mfq, solo); gc()
g[, offset := gross - abs(net)]
g <- merge(g, dm[, .(permno, yq, first_ret_disp, belief_disp, analyst_disp, rvol_trail)], by = keys)
g <- merge(g, read_panel("stock_qret", c("permno","yq","logme")), by = keys, all.x = TRUE)
g <- g[offset > 0]; g[, y_off := zscore(log(offset)), by = yq]
for (v in c("first_ret_disp","belief_disp","analyst_disp")) g[, (paste0("z_", v)) := zscore(get(v)), by = yq]
g[, z_net_trade := zscore(log(pmax(abs(net), 1e-8))), by = yq]; g[, z_n_mgr := zscore(nmgr), by = yq]
g <- g[is.finite(y_off) & is.finite(logme) & is.finite(z_first_ret_disp) & is.finite(z_belief_disp) & is.finite(z_analyst_disp) &
       is.finite(z_net_trade) & is.finite(z_n_mgr)]
cat(sprintf("tab:offsetting column 1 sample: %s\n", big(nrow(g))))
g <- merge(g, fb, by = keys, all.x = TRUE); g <- merge(g, gdisp, by = keys, all.x = TRUE)
g[, `:=`(lrv = log(pmin(pmax(rvol_trail, 0.02), 3)), liv = log(pmin(pmax(ivar, 1e-4), 0.25)))]
gc2 <- g[is.finite(lrv) & is.finite(liv)]; gg <- gc2[is.finite(z_gd)]; rm(g); gc()
base <- "z_net_trade + z_n_mgr + logme"
bf <- function(x, rhs, fe, dat) feols(as.formula(sprintf("y_off ~ %s + %s | %s", x, rhs, fe)), dat, cluster = CL)
risk <- paste(base, "+ lrv + liv")
B_fi <- list(bf("z_first_ret_disp", risk, "yq", gc2), bf("z_first_ret_disp", base, "permno + yq", gc2), bf("z_first_ret_disp", risk, "permno + yq", gc2),
             bf("z_first_ret_disp + z_gd", risk, "yq", gg), bf("z_first_ret_disp + z_gd", risk, "permno + yq", gg))
B_be <- list(bf("z_belief_disp", risk, "yq", gc2), bf("z_belief_disp", base, "permno + yq", gc2), bf("z_belief_disp", risk, "permno + yq", gc2))
rm(gc2, gg); gc()

## ---- Panel C: turnover around announcements --------------------------------------------
dl <- read_panel("daily_ann_windows_long")
dl[, `:=`(date = as.Date(date), anndats = as.Date(anndats))]; setorder(dl, permno, anndats, date)
dl[, event := .GRP, by = .(permno, anndats)]; dl[, idx := seq_len(.N), by = event]
dl[, k0 := { w <- which(date >= anndats); if (length(w)) w[1L] else NA_integer_ }, by = event]
dl <- dl[!is.na(k0)]; dl[, k := idx - k0]; dl <- dl[k %between% c(-30L, 35L)]
dl[, turn := vol / (shrout * 1000)]; dl <- dl[is.finite(turn) & turn > 0]; dl[, lto := log(turn)]
dl[, `:=`(W_ann = as.integer(k %between% c(-1L, 1L)), W_post = as.integer(k %between% c(2L, 10L)))]
d <- copy(dm)
for (v in c("belief_disp","first_ret_disp","analyst_disp")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
d <- merge(d, fb, by = keys, all.x = TRUE); d[, liv := log(pmin(pmax(ivar, 1e-4), 0.25))]
d <- merge(d, gdisp, by = keys, all.x = TRUE); rm(dm, fb); gc()
dl[, yq_ann := year(anndats) * 4L + (month(anndats) - 1L) %/% 3L]
dl <- merge(dl, d[, .(permno, yq = yq + 1L, z_first_ret_disp, z_analyst_disp, z_belief_disp, logme, lrvol_trail, liv, z_gd)],
            by.x = c("permno","yq_ann"), by.y = c("permno","yq")); rm(d); gc()
dl <- dl[is.finite(z_first_ret_disp) & is.finite(z_analyst_disp) & is.finite(z_belief_disp) & is.finite(logme) & is.finite(lrvol_trail)]
cat(sprintf("tab:announcements sample: %s event-days\n", big(nrow(dl))))
for (zv in c("z_first_ret_disp","logme","lrvol_trail","liv","z_gd")) {
  dl[, (paste0(zv, "_ann")) := get(zv) * W_ann]; dl[, (paste0(zv, "_post")) := get(zv) * W_post] }
dl[, wcat := W_ann + 2L * W_post]
dlc <- dl[is.finite(liv)]; rm(dl); gc()
CTd <- ~ permno + yq_ann
cw <- "logme_ann + logme_post + lrvol_trail_ann + lrvol_trail_post + liv + liv_ann + liv_post"
C1 <- feols(as.formula(sprintf("lto ~ z_first_ret_disp + W_ann + W_post + z_first_ret_disp_ann + z_first_ret_disp_post + logme + lrvol_trail + %s | permno + date", cw)), dlc, cluster = CTd)
C2 <- feols(as.formula(sprintf("lto ~ z_first_ret_disp + z_first_ret_disp_ann + z_first_ret_disp_post + logme + lrvol_trail + %s | permno^wcat + date", cw)), dlc, cluster = CTd)
C3 <- feols(as.formula(sprintf("lto ~ z_first_ret_disp + z_gd + W_ann + W_post + z_first_ret_disp_ann + z_first_ret_disp_post + z_gd_ann + z_gd_post + logme + lrvol_trail + %s | permno^wcat + date", cw)),
            dlc[is.finite(z_gd)], cluster = CTd)
rm(dlc); gc()

## ---- table ----------------------------------------------------------------------------
REC <- rbindlist(lapply(list(A = A, B_fi = B_fi, B_be = B_be, C = list(C1, C2, C3)), function(L)
  rbindlist(lapply(seq_along(L), function(k) { ct <- coeftable(L[[k]])
    data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(L[[k]])) }))), idcol = "block")
fwrite(REC, file.path(IAE_OUT, "gains_risk_coefficients.csv"))
two <- function(label, cells, pad = 0) { e <- rep("", pad)
  c(trow(label, c(vapply(cells, `[`, "", 1), e)), trow("", c(vapply(cells, `[`, "", 2), e))) }
cA <- function(v) lapply(A, function(m) if (v %in% rownames(coeftable(m))) cf(m, v) else c("", ""))
gA <- lapply(seq_along(A), function(k) cf(A[[k]], if (k <= 2) "z_gd" else "z_gdp"))
cB <- function(L, v) lapply(L, function(m) if (v %in% rownames(coeftable(m))) cf(m, v) else c("", ""))
lines <- c("\\begin{tabular}{lccccc}", "\\toprule",
  "\\multicolumn{6}{l}{\\textbf{Panel A: Belief dispersion (design of Table~\\ref{tab:disagorigin})}} \\\\",
  trow("", c(sprintf("(%d)", 1:4), "")),
  trow("Gain measure", c("\\multicolumn{2}{c}{Since the manager's first purchase}", "\\multicolumn{2}{c}{On the current position}", "")),
  trow("Fixed effects", c("Quarter", "Stock, quarter", "Quarter", "Stock, quarter", "")), "\\midrule",
  two("First-impression dispersion", cA("z_fd"), 1),
  two("Gain dispersion", gA, 1),
  trow("Observations", c(vapply(A, function(m) big(nobs(m)), ""), "")),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{6}{l}{\\textbf{Panel B: Offsetting churn (design of Table~\\ref{tab:offsetting}, column~1)}} \\\\",
  num_head(5),
  trow("Volatility controls", c("Yes", "No", "Yes", "Yes", "Yes")),
  trow("Gain dispersion", c("No", "No", "No", "Yes", "Yes")),
  trow("Fixed effects", c("Quarter", "Stock, quarter", "Stock, quarter", "Quarter", "Stock, quarter")), "\\midrule",
  two("First-impression dispersion", cB(B_fi, "z_first_ret_disp")),
  two("Belief dispersion (separate regression)", c(cB(B_be, "z_belief_disp"), list(c("", ""), c("", "")))),
  two("Gain dispersion", cB(B_fi, "z_gd")),
  trow("Observations", vapply(B_fi, function(m) big(nobs(m)), "")),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{6}{l}{\\textbf{Panel C: Turnover around earnings announcements (design of Table~\\ref{tab:announcements}, column~1)}} \\\\",
  trow("", c("(1)", "(2)", "(3)", "", "")),
  trow("Controls $\\times$ window", c("Yes", "Yes", "Yes", "", "")),
  trow("Stock $\\times$ window fixed effects", c("No", "Yes", "Yes", "", "")), "\\midrule",
  two("First-impression dispersion $\\times$ announcement window", cB(list(C1, C2, C3), "z_first_ret_disp_ann"), 2),
  two("Gain dispersion $\\times$ announcement window", cB(list(C1, C2, C3), "z_gd_ann"), 2),
  trow("Observations", c(big(nobs(C1)), big(nobs(C2)), big(nobs(C3)), "", "")),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:gains_risk", lines, "ta_gains_risk.tex")
