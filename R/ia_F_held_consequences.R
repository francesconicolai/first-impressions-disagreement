# =============================================================================
#  ia_F_held_consequences.R -- INTERNET APPENDIX, positive positions (HELD):
#  tab:offsetting_held, tab:noninfo_held, tab:announcements_held and figures
#  held_f09_offsetting, held_f06_consequences.
#
#  Positive-position twins of tab:offsetting, tab:noninfo (Panel A) and
#  tab:announcements, and of figures f09/f06, estimated on the HELD
#  completed-history population (04_build_completed_panel.R under HELD: belief and
#  first-impression dispersion from the same positive-position solo managers
#  with completed entry-year and first-full-year windows, >= 3 per stock-quarter).
#  Specifications follow the baseline generators (main_09_offsetting.R,
#   * offsetting churn uses the weight-based active trade (w - w_bh) with full
#     sales to zero entered as -w_bh (derived/exits_trades.parquet, 05_build_exits_churn.R);
#     columns 1-3 share one sample, columns 4-5 share one sample;
#   * noninfo: future volatility and future |SUE| (standardized within quarter) on
#     belief or first-impression dispersion, analyst dispersion, log current
#     volatility and log size, quarter fixed effects;
#   * announcements: daily log turnover in [-30,+35] around IBES announcements;
#     dispersions from the quarter before the announcement; one event-day sample.
#  Two-way clustering (stock, quarter; stock, announcement quarter for the daily
#  panel); stars from the clustered p-value.
#
#  Run: Rscript -e 'Sys.setenv(MF_UNIVERSE="HELD"); source("00_setup.R"); source("ia_F_held_consequences.R")'
#  Needs: 04_build_completed_panel.R under HELD; 05_build_exits_churn.R.
#  Output: output/tables/ta_offsetting_held.tex, ta_noninfo_held.tex, ta_announcements_held.tex,
#          output/figures/held_f09_offsetting.{pdf,png}, held_f06_consequences.{pdf,png}
# =============================================================================
if (!exists("BUILD_DIR")) { Sys.setenv(MF_UNIVERSE = "HELD"); source("00_setup.R") }
if (UNIVERSE != "HELD") stop("ia_F_held_consequences.R runs under MF_UNIVERSE=HELD")
source("00_ia_e_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
CT <- ~ permno + yq
save_iae_fig <- function(p, name, w, h) {
  ggsave(file.path(IAE_FIG_DIR, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(IAE_FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 320, bg = "white")
  cat(sprintf("-> %s.{pdf,png}\n", name)) }

## ============================ tab:offsetting_held ============================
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
am  <- merge(av, solo, by = c("fundno","yq")); rm(av, mfq, nm, solo); gc()
g <- am[, .(net = sum(active_w), gross = sum(abs(active_w)), nmgr = uniqueN(manager)),
        by = .(permno, yq)][nmgr >= MIN_MGR]
g[, offset := gross - abs(net)]
rm(am); gc()
d <- read_completed(c("permno","yq","first_ret_disp","belief_disp","analyst_disp"))
g <- merge(g, d, by = c("permno","yq"))
g <- merge(g, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"), all.x = TRUE)
g[, cancel := offset / gross]
cat(sprintf("HELD offset/gross mean %.3f median %.3f | zero-offset share %.4f\n",
            g[, mean(cancel, na.rm = TRUE)], g[, median(cancel, na.rm = TRUE)], g[, mean(offset <= 0, na.rm = TRUE)]))
g <- g[offset > 0]
g[, y_off := zscore(log(offset)), by = yq]
for (v in c("first_ret_disp","belief_disp","analyst_disp"))
  g[, (paste0("z_", v)) := zscore(get(v)), by = yq]
g[, z_net_trade := zscore(log(pmax(abs(net), 1e-8))), by = yq]
g[, z_n_mgr     := zscore(nmgr), by = yq]
g <- g[is.finite(y_off) & is.finite(logme) & is.finite(z_first_ret_disp) & is.finite(z_belief_disp) &
       is.finite(z_analyst_disp) & is.finite(z_net_trade) & is.finite(z_n_mgr)]
cat(sprintf("HELD offsetting sample: %s stock-quarters\n", big(nrow(g))))
m1 <- feols(y_off ~ z_first_ret_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
m2 <- feols(y_off ~ z_first_ret_disp + z_analyst_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)
m3 <- feols(y_off ~ z_belief_disp + z_net_trade + z_n_mgr + logme | yq, g, cluster = CT)

dv <- read_completed(c("permno","yq","first_ret_disp","n_mgr","logme","rvol_trail","turnover"))
dv[, z_first_ret_disp := zscore(first_ret_disp), by = yq]
dv[, z_n_mgr          := zscore(n_mgr),          by = yq]
dv[, lrvol_trail      := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
dv[, ltn              := log(pmin(pmax(turnover, 1e-4), 200))]
tv <- dv[is.finite(turnover) & turnover > 0 & is.finite(logme) & is.finite(lrvol_trail) &
         is.finite(z_n_mgr) & is.finite(z_first_ret_disp)]
t_raw  <- feols(ltn ~ z_first_ret_disp | yq, tv, cluster = CT)
t_ctrl <- feols(ltn ~ z_first_ret_disp + logme + z_n_mgr + lrvol_trail | yq, tv, cluster = CT)
ms <- list(m1, m2, m3, t_raw, t_ctrl)
fwrite(rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(ms[[k]])) })),
  file.path(IAE_OUT, "offsetting_held_coefficients.csv"))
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
write_iae("tab:offsetting_held", lines, "ta_offsetting_held.tex")

# held_f09: added-variable plot (controls partialled out of both sides), residual deciles
gg <- g[first_ret_disp > 0]
gg[, ry := resid(feols(y_off            ~ z_net_trade + z_n_mgr + logme | yq, gg))]
gg[, rx := resid(feols(z_first_ret_disp ~ z_net_trade + z_n_mgr + logme | yq, gg))]
gg[, xb := pmin(pmax(ceiling(frank(rx, ties.method = "first") / .N * 10), 1L), 10L)]
fd <- gg[, { m <- mean(ry); s <- sd(ry) / sqrt(.N); .(b = m, lo = m - 1.96 * s, hi = m + 1.96 * s) }, by = xb][order(xb)]
fwrite(fd, file.path(IAE_OUT, "held_f09_bins.csv")); print(fd)
p9 <- ggplot(fd, aes(xb, b)) + ref_line(0) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "First-impression-dispersion decile (residual, net of controls)",
       y = "Offsetting churn (residual)")
save_iae_fig(p9, "held_f09_offsetting", w = 8.4, h = 4.4)
rm(g, gg, dv, tv, ms, m1, m2, m3, t_raw, t_ctrl); gc()

## ============================ tab:noninfo_held ===============================
d <- read_completed(c("permno","yq","belief_disp","first_ret_disp","analyst_disp","n_mgr","logme","rvol_fwd","rvol_trail"))
es <- read_panel("earnings_surprise", c("permno","yq","abs_sue"))
rng  <- es[, .(lo = min(yq), hi = max(yq)), by = permno]
grid <- rng[, .(yq = seq(lo, hi)), by = permno]
es <- merge(grid, es, by = c("permno","yq"), all.x = TRUE); setorder(es, permno, yq)
es[, fwd_sue := (shift(abs_sue, 1L, type = "lead") + shift(abs_sue, 2L, type = "lead") +
                 shift(abs_sue, 3L, type = "lead") + shift(abs_sue, 4L, type = "lead")) / 4, by = permno]
d <- merge(d, es[, .(permno, yq, fwd_sue)], by = c("permno","yq"), all.x = TRUE); rm(es, grid, rng)
for (v in c("belief_disp","first_ret_disp","analyst_disp")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
d[, y_vol  := zscore(rvol_fwd), by = yq]
d[, y_news := zscore(fwd_sue),  by = yq]
d <- d[is.finite(z_belief_disp) & is.finite(z_first_ret_disp) & is.finite(z_analyst_disp) &
       is.finite(lrvol_trail) & is.finite(logme)]
f <- function(dv, x) feols(as.formula(sprintf("%s ~ %s + z_analyst_disp + lrvol_trail + logme | yq", dv, x)), d, cluster = CT)
ms <- list(f("y_vol", "z_belief_disp"), f("y_vol", "z_first_ret_disp"), f("y_news", "z_belief_disp"), f("y_news", "z_first_ret_disp"))
fwrite(rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(ms[[k]])) })),
  file.path(IAE_OUT, "noninfo_held_coefficients.csv"))
lines <- c("\\begin{tabular}{lcccc}", "\\toprule",
  trow("", c("\\multicolumn{2}{c}{Future volatility}", "\\multicolumn{2}{c}{Future earnings surprise}")),
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}", num_head(4), "\\midrule",
  coef_rows("First-impression dispersion", ms, "z_first_ret_disp"),
  coef_rows("Analyst-forecast dispersion", ms, "z_analyst_disp"),
  coef_rows("Belief dispersion", ms, "z_belief_disp"),
  coef_rows("Current volatility", ms, "lrvol_trail"),
  coef_rows("Log size", ms, "logme"),
  "\\midrule", trow("Fixed effects", rep("Quarter", 4)), nobs_row(ms),
  "\\bottomrule", "\\end{tabular}")
write_iae("tab:noninfo_held", lines, "ta_noninfo_held.tex")
rm(d, ms); gc()

## ============================ held_f06_consequences ==========================
d <- read_completed(c("permno","yq","belief_disp","first_ret_disp","n_mgr","logme","rvol_fwd","rvol_trail","turnover"))
d[, z_first_ret_disp := zscore(first_ret_disp), by = yq]; d[, z_n_mgr := zscore(n_mgr), by = yq]
d[, lrvol_fwd := log(pmin(pmax(rvol_fwd, 0.02), 3.0))]; d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
da <- d[is.finite(lrvol_fwd) & is.finite(belief_disp)]
da[, ddec := pmin(pmax(ceiling(frank(belief_disp, ties.method = "first") / .N * 10), 1L), 10L), by = yq]
pa_dat <- da[, { m <- mean(rvol_fwd, na.rm = TRUE); s <- sd(rvol_fwd, na.rm = TRUE) / sqrt(.N)
  .(rv = m, lo = m - 1.96 * s, hi = m + 1.96 * s) }, by = ddec][order(ddec)]
tv <- d[is.finite(turnover) & turnover > 0 & is.finite(logme) & is.finite(lrvol_trail) & is.finite(z_n_mgr) &
        is.finite(z_first_ret_disp) & first_ret_disp > 0]
tv[, sz := cut(logme, quantile(logme, 0:3 / 3, na.rm = TRUE), labels = c("small","mid","large"), include.lowest = TRUE), by = yq]
tv[, dq := pmin(pmax(ceiling(frank(first_ret_disp, ties.method = "first") / .N * 10), 1L), 10L), by = .(yq, sz)]
pb_dat <- tv[!is.na(sz), { m <- mean(turnover, na.rm = TRUE); s <- sd(turnover, na.rm = TRUE) / sqrt(.N)
  .(turn = m, lo = m - 1.96 * s, hi = m + 1.96 * s) }, by = .(sz, dq)]
fwrite(pa_dat, file.path(IAE_OUT, "held_f06_a.csv")); fwrite(pb_dat, file.path(IAE_OUT, "held_f06_b.csv"))
pA <- ggplot(pa_dat, aes(ddec, rv)) + geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) + scale_x_continuous(breaks = 1:10) +
  labs(x = "Belief-dispersion decile (within quarter)", y = "Future realized volatility")
pb_dat[, sz := factor(sz, levels = c("small","mid","large"), labels = c("Small","Mid","Large"))]
sz_cols <- c(Small = unname(PAL["gold"]), Mid = unname(PAL["teal"]), Large = unname(PAL["navy"]))
pB <- ggplot(pb_dat, aes(dq, turn, colour = sz, group = sz)) + geom_line(linewidth = LW_SERIES) +
  geom_pointrange(aes(ymin = lo, ymax = hi), linewidth = LW_WHISK, size = PT_RANGE) +
  scale_x_continuous(breaks = 1:10) + scale_colour_manual(values = sz_cols, name = "Size tercile") +
  labs(x = "First-impression-disagreement decile (within size tercile)", y = "Turnover")
save_iae_fig((pA | pB) + patchwork::plot_annotation(tag_levels = "A"), "held_f06_consequences", w = 11.4, h = 4.6)
rm(d, da, tv); gc()

## ============================ tab:announcements_held =========================
dl <- read_panel("daily_ann_windows_long")
dl[, `:=`(date = as.Date(date), anndats = as.Date(anndats))]
setorder(dl, permno, anndats, date)
dl[, event := .GRP, by = .(permno, anndats)]
dl[, idx := seq_len(.N), by = event]
dl[, k0 := { w <- which(date >= anndats); if (length(w)) w[1L] else NA_integer_ }, by = event]
dl <- dl[!is.na(k0)]
dl[, k := idx - k0]
dl <- dl[k %between% c(-30L, 35L)]
dl[, turn := vol / (shrout * 1000)]
dl <- dl[is.finite(turn) & turn > 0]
dl[, lto := log(turn)]
dl[, `:=`(W_ann = as.integer(k %between% c(-1L, 1L)), W_post = as.integer(k %between% c(2L, 10L)))]
d <- read_completed(c("permno","yq","belief_disp","first_ret_disp","analyst_disp","logme","rvol_trail"))
for (v in c("belief_disp","first_ret_disp","analyst_disp")) d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
dl[, yq_ann := year(anndats) * 4L + (month(anndats) - 1L) %/% 3L]
dl <- merge(dl, d[, .(permno, yq = yq + 1L, z_first_ret_disp, z_analyst_disp, z_belief_disp, logme, lrvol_trail)],
            by.x = c("permno","yq_ann"), by.y = c("permno","yq"))
dl <- dl[is.finite(z_first_ret_disp) & is.finite(z_analyst_disp) & is.finite(z_belief_disp) &
         is.finite(logme) & is.finite(lrvol_trail)]
cat(sprintf("HELD announcements: events %s | event-days %s\n", big(uniqueN(dl$event)), big(nrow(dl))))
for (z in c("z_first_ret_disp","z_analyst_disp","z_belief_disp")) {
  dl[, (paste0(z, "_ann"))  := get(z) * W_ann]
  dl[, (paste0(z, "_post")) := get(z) * W_post] }
CA <- ~ permno + yq_ann
m_fr <- feols(lto ~ z_first_ret_disp + W_ann + W_post + z_first_ret_disp_ann + z_first_ret_disp_post +
                logme + lrvol_trail | permno + date, dl, cluster = CA)
m_an <- feols(lto ~ z_analyst_disp + W_ann + W_post + z_analyst_disp_ann + z_analyst_disp_post +
                logme + lrvol_trail | permno + date, dl, cluster = CA)
m_be <- feols(lto ~ z_belief_disp + W_ann + W_post + z_belief_disp_ann + z_belief_disp_post +
                logme + lrvol_trail | permno + date, dl, cluster = CA)
m_hr <- feols(lto ~ z_first_ret_disp + z_analyst_disp + W_ann + W_post + z_first_ret_disp_ann + z_first_ret_disp_post +
                z_analyst_disp_ann + z_analyst_disp_post + logme + lrvol_trail | permno + date, dl, cluster = CA)
m_ev <- feols(lto ~ W_ann + W_post + z_first_ret_disp_ann + z_first_ret_disp_post +
                z_analyst_disp_ann + z_analyst_disp_post | event + date, dl, cluster = CA)
ms <- list(m_fr, m_an, m_be, m_hr, m_ev)
stopifnot(length(unique(vapply(ms, nobs, numeric(1)))) == 1L)
fwrite(rbindlist(lapply(seq_along(ms), function(k) { ct <- coeftable(ms[[k]])
  data.table(column = k, term = rownames(ct), b = ct[, 1], se = ct[, 2], t = ct[, 3], p = ct[, 4], N = nobs(ms[[k]])) })),
  file.path(IAE_OUT, "announcements_held_coefficients.csv"))
rows <- list(c("z_first_ret_disp", "First-impression dispersion"),
             c("z_first_ret_disp_ann", "First-impression dispersion $\\times$ announcement"),
             c("z_first_ret_disp_post", "First-impression dispersion $\\times$ post window"),
             c("z_analyst_disp_ann", "Analyst-forecast dispersion $\\times$ announcement"),
             c("z_analyst_disp_post", "Analyst-forecast dispersion $\\times$ post window"),
             c("z_belief_disp_ann", "Belief dispersion $\\times$ announcement"),
             c("z_belief_disp_post", "Belief dispersion $\\times$ post window"),
             c("W_ann", "Announcement window $[-1,+1]$"),
             c("W_post", "Post window $[+2,+10]$"),
             c("z_analyst_disp", "Analyst-forecast dispersion"),
             c("z_belief_disp", "Belief dispersion"),
             c("lrvol_trail", "Current volatility"),
             c("logme", "Log size"))
lines <- c("\\begin{tabular}{lccccc}", "\\toprule", num_head(5), "\\midrule",
  unlist(lapply(rows, function(r) coef_rows(r[2], ms, r[1]))), "\\midrule",
  trow("Fixed effects", c(rep("Stock, day", 4), "\\tcell{Announcement,\\\\day}")),
  nobs_row(ms), "\\bottomrule", "\\end{tabular}")
write_iae("tab:announcements_held", lines, "ta_announcements_held.tex")
