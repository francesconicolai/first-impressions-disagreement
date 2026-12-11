# =============================================================================
#  main_12_consequences_fig.R -- Figure f06_consequences (volatility and turnover
#  across disagreement deciles), on the completed-history population
#  (04_build_completed_panel.R).
#  volatility by within-quarter belief-dispersion decile; Panel B turnover by
#  first-impression-dispersion decile within size terciles (zero history
#  dispersion excluded from the sort). The console diagnostics of the source are
#  kept; the script writes no table.
#
#  Output: output/figures/f06_consequences.{pdf,png}, output/v5_main/consequences_fig_{a,b}.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
d <- read_completed(c("permno", "yq", "belief_disp", "first_ret_disp", "analyst_disp",
                      "n_mgr", "logme", "rvol_fwd", "rvol_trail", "turnover", "qdvol"))
# Standardize the disagreement measures, breadth, and analyst dispersion within
# quarter (per-SD loadings, era-comparable).
for (v in c("belief_disp", "first_ret_disp", "n_mgr", "analyst_disp"))
  d[, (paste0("z_", v)) := zscore(get(v)), by = yq]

# Log realized-volatility outcomes (winsorized to the [0.02, 3] support, as in
# the verified source script).
cap_rv <- function(x) pmin(pmax(x, 0.02), 3.0)
d[, lrvol_fwd   := log(cap_rv(rvol_fwd))]
d[, lrvol_trail := log(cap_rv(rvol_trail))]
# Log turnover (capped to a sane support, as in the source scope script).
d[, ltn := log(pmin(pmax(turnover, 1e-4), 200))]

cat(sprintf("\nstock-quarters (>= %d managers): %s\n", MIN_MGR, format(nrow(d), big.mark = ",")))

## =====================  (A) VOLATILITY  ====================================
# Future realized volatility (next 12m) on belief dispersion, net of current
# volatility, size, breadth; then on first-impression dispersion; then net of
# analyst-forecast dispersion.
cat("\n=== (A) FUTURE REALIZED VOLATILITY (next 12m) ~ belief dispersion ===\n")
vv <- d[is.finite(lrvol_fwd) & is.finite(lrvol_trail) & is.finite(logme)]
v1 <- feols(lrvol_fwd ~ z_belief_disp + lrvol_trail + logme + z_n_mgr | yq,
            vv, cluster = ~ permno + yq)
v2 <- feols(lrvol_fwd ~ z_first_ret_disp + lrvol_trail + logme + z_n_mgr | yq,
            vv, cluster = ~ permno + yq)
v3 <- feols(lrvol_fwd ~ z_belief_disp + z_analyst_disp + lrvol_trail + logme + z_n_mgr | yq,
            vv[is.finite(analyst_disp)], cluster = ~ permno + yq)

gb <- function(m, v) if (v %in% rownames(coeftable(m))) coef(m)[v] else NA_real_
gt <- function(m, v) if (v %in% rownames(coeftable(m))) coeftable(m)[v, "t value"] else NA_real_
cat(sprintf("  belief dispersion            %+.4f (t %+.1f)   [net of current vol, size, breadth]\n",
            gb(v1, "z_belief_disp"), gt(v1, "z_belief_disp")))
cat(sprintf("  first-impression dispersion  %+.4f (t %+.1f)\n",
            gb(v2, "z_first_ret_disp"), gt(v2, "z_first_ret_disp")))
cat(sprintf("  belief disp net analyst-disp %+.4f (t %+.1f) | analyst-disp %+.4f (t %+.1f)\n",
            gb(v3, "z_belief_disp"), gt(v3, "z_belief_disp"),
            gb(v3, "z_analyst_disp"), gt(v3, "z_analyst_disp")))

## =====================  (B) VOLUME (HONEST, CONTROLLED)  ====================
# Log turnover on first-impression dispersion: raw, then with size, breadth, and
# volatility partialled out. We report the controlled coefficient and the
# INCREMENTAL within-R2 (disagreement's marginal explanatory share of turnover).
cat("\n=== (B) TRADING VOLUME ~ first-impression dispersion (controlled) ===\n")
tv <- d[is.finite(turnover) & turnover > 0 & is.finite(logme) & is.finite(lrvol_trail) & is.finite(z_n_mgr) & is.finite(z_first_ret_disp)]
wr2 <- function(m) tryCatch(fitstat(m, "wr2")$wr2, error = function(e) NA_real_)

m_raw  <- feols(ltn ~ z_first_ret_disp | yq, tv, cluster = ~ permno + yq)
m_ctrl <- feols(ltn ~ z_first_ret_disp + logme + z_n_mgr + lrvol_trail | yq,
                tv[is.finite(lrvol_trail)], cluster = ~ permno + yq)
m_base <- feols(ltn ~ logme + z_n_mgr + lrvol_trail | yq,
                tv[is.finite(lrvol_trail)], cluster = ~ permno + yq)
inc <- wr2(m_ctrl) - wr2(m_base)
cat(sprintf("  raw (no controls)   %+.4f (t %+.1f)  => +1 SD ~ %+.0f%% turnover\n",
            gb(m_raw, "z_first_ret_disp"), gt(m_raw, "z_first_ret_disp"),
            100 * (exp(gb(m_raw, "z_first_ret_disp")) - 1)))
cat(sprintf("  + size,breadth,vol  %+.4f (t %+.1f)  => +1 SD ~ %+.0f%% turnover\n",
            gb(m_ctrl, "z_first_ret_disp"), gt(m_ctrl, "z_first_ret_disp"),
            100 * (exp(gb(m_ctrl, "z_first_ret_disp")) - 1)))
cat(sprintf("  within-R2: controls only %.3f -> + disagreement %.3f  => INCREMENTAL %.3f (%.1f%% of turnover variation)\n",
            wr2(m_base), wr2(m_ctrl), inc, 100 * inc))

# Size-stratified decile gap: top vs bottom first-impression-disagreement decile
# turnover, computed WITHIN size terciles (so the size confound is removed).
cat("\n=== size-stratified: top vs bottom disagreement-decile turnover, WITHIN size terciles ===\n")
# The decile sort drops stock-quarters whose holders all entered in the same
# quarter, where every holder carries an identical anchor and first-impression
# dispersion is zero by construction. They are kept in the regressions above and
# excluded from the sort and the figure, as in Figure 5.
tv <- tv[first_ret_disp > 0]
tv[, sz := cut(logme, quantile(logme, 0:3 / 3, na.rm = TRUE),
               labels = c("small", "mid", "large"), include.lowest = TRUE), by = yq]
tv[, dq := pmin(pmax(ceiling(frank(first_ret_disp, ties.method = "first") / .N * 10), 1L), 10L),
   by = .(yq, sz)]
g <- tv[!is.na(sz), {
  m <- mean(turnover, na.rm = TRUE)
  s <- sd(turnover, na.rm = TRUE) / sqrt(.N)
  .(turn = m, lo = m - 1.96 * s, hi = m + 1.96 * s)
}, by = .(sz, dq)]
ratio <- numeric()
for (s in c("small", "mid", "large")) {
  gg <- g[sz == s]
  rs <- gg[dq == 10, turn] / gg[dq == 1, turn]
  ratio[s] <- rs
  cat(sprintf("  %-6s  bottom-decile turnover %.2f | top-decile %.2f | ratio %.2fx\n",
              s, gg[dq == 1, turn], gg[dq == 10, turn], rs))
}
cat(sprintf("  raw top/bottom ratio (NOT size-controlled, for comparison): %.2fx\n",
            tv[dq == 10, mean(turnover, na.rm = TRUE)] / tv[dq == 1, mean(turnover, na.rm = TRUE)]))

## =====================  TABLE (retired -- results relocated)  ===============
# Volatility and turnover tables appear in main_09_offsetting.R and main_11_noninfo.R;
# turnover) in one table, with the dependent variable shown only in a bottom row.
# Section 6 now presents each outcome where it is discussed, with the dependent
# variable in a spanning header at the top of the table:
#   * TURNOVER moves into the trading-volume exhibit alongside offsetting churn
#   * FUTURE VOLATILITY is the mirror exhibit against earnings surprises
#     to alternative controls is Table~\ref{tab:cons_robust} (a11).
# The volatility DV in this script is log realized volatility; the featured
# Section 6 volatility result uses the standardized DV of 08/a11, so the loadings
# here (v1--v3) are kept only as console diagnostics. This script keeps those
# diagnostics and the consequences FIGURE below; it no longer emits a table.

## =====================  FIGURE  ============================================
# Panel A: future realized volatility by belief-dispersion decile (with 95% CIs).
da <- d[is.finite(lrvol_fwd) & is.finite(belief_disp)]
da[, ddec := pmin(pmax(ceiling(frank(belief_disp, ties.method = "first") / .N * 10), 1L), 10L), by = yq]
pa_dat <- da[, {
  m <- mean(rvol_fwd, na.rm = TRUE)
  s <- sd(rvol_fwd, na.rm = TRUE) / sqrt(.N)
  .(rv = m, lo = m - 1.96 * s, hi = m + 1.96 * s)
}, by = ddec][order(ddec)]

pA <- ggplot(pa_dat, aes(ddec, rv)) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Belief-dispersion decile (within quarter)",
       y = "Future realised volatility")

# Panel B: turnover by first-impression-disagreement decile, one line per size
# tercile -- the ~2x top/bottom gap that survives size. Each point carries a 95%
# interval on the cell mean, as in Panel A; the colour comes from an aesthetic,
# so the whisker is drawn with the shared constants rather than estimates().
pb_dat <- g[!is.na(sz)]
pb_dat[, sz := factor(sz, levels = c("small", "mid", "large"),
                      labels = c("Small", "Mid", "Large"))]
sz_cols <- c(Small = unname(PAL["gold"]), Mid = unname(PAL["teal"]), Large = unname(PAL["navy"]))

pB <- ggplot(pb_dat, aes(dq, turn, colour = sz, group = sz)) +
  geom_line(linewidth = LW_SERIES) +
  geom_pointrange(aes(ymin = lo, ymax = hi), linewidth = LW_WHISK, size = PT_RANGE) +
  scale_x_continuous(breaks = 1:10) +
  scale_colour_manual(values = sz_cols, name = "Size tercile") +
  labs(x = "First-impression-disagreement decile (within size tercile)",
       y = "Turnover")

p <- (pA | pB) + patchwork::plot_annotation(tag_levels = "A")
save_fig(p, "f06_consequences", w = 11.4, h = 4.6)

cat("\n-> f06_consequences.{pdf,png}  (this script emits no table; the old t06 was retired from the paper)\n")
cat("done.\n")
fwrite(pa_dat, file.path(OUTD, "consequences_fig_a.csv")); fwrite(pb_dat, file.path(OUTD, "consequences_fig_b.csv"))
