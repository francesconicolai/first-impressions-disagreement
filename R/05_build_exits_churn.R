# =============================================================================
#  05_build_exits_churn.R -- DERIVED PANEL: full sales to zero as active trades.
#  (logic unchanged). Used by main_09_offsetting.R (tab:offsetting, f09) and by
#  the share-based / robustness churn exhibits.
#
#  build_exits.R -- full sales to zero as active trades.
#
#  The weight-based trade of b04_active_weight.py (active_w = w - w_passive) is
#  defined only on rows where the fund holds the stock at the current report, so a
#  position that is sold entirely never appears as a trade, while a purchase from
#  zero does (w_passive = 0). This script adds the missing exits: for a stock the
#  fund held at its previous report and does not hold at the current report, the
#  active trade is 0 - w_passive, the buy-and-hold weight the position would have
#  reached (b04 formula). Share-based trade (a21): the exit is minus the prior
#  ownership fraction, shares / shares outstanding at the previous report.
#  Excluded: one-report reporting gaps (the position reappears at the following
#  report flagged bridge_prev, which b03 carries through), stocks without a CRSP
#  stock-quarter record at the exit quarter (delistings), and fund-quarters
#  outside the 10-499 holdings screen at the exit quarter.
#  Output: derived/exits_trades.parquet (fundno, yq, permno, active_w, n_holdings, dS).
#  Reads only the build panels; writes only the derived panel.
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
rp <- function(f, cols) read_panel(sub("[.]parquet$", "", f), cols)
YQ_MAX <- 2024L * 4L + 3L

h <- rp("holdings_panel.parquet", c("fundno","yq","permno","w","n_holdings","bridge_prev","shares","shrout"))
h <- h[yq <= YQ_MAX]; h[, fundno := as.integer(fundno)]
sq <- rp("stock_qret.parquet", c("permno","yq","qret"))
setorder(sq, permno, yq); sq[, cgr := cumprod(1 + fifelse(is.na(qret), 0, pmin(pmax(qret, -0.8), 3.0))), by = permno]

cal <- unique(h[, .(fundno, yq)]); setorder(cal, fundno, yq)
cal[, `:=`(next_yq = shift(yq, -1L), next2_yq = shift(yq, -2L)), by = fundno]
h <- merge(h, cal, by = c("fundno","yq"), all.x = TRUE)
h <- merge(h, sq[, .(permno, yq, cgr0 = cgr)], by = c("permno","yq"), all.x = TRUE)
h <- merge(h, sq[, .(permno, next_yq = yq, cgr1 = cgr)], by = c("permno","next_yq"), all.x = TRUE)
h[, w_fwd := w * (cgr1 / cgr0)]
h[, Gself := sum(w_fwd, na.rm = TRUE), by = .(fundno, yq)]
h[, w_pass_next := w_fwd / Gself]
h[, so_prev := shrout * 1000]

# validation: the passive weight of continuing positions reproduces b04
ap <- rp("active_panel.parquet", c("fundno","yq","permno","w_passive","active_w","n_holdings"))
ap[, fundno := as.integer(fundno)]
chk <- merge(h[!is.na(next_yq) & is.finite(w_pass_next), .(fundno, permno, yq = next_yq, wp = w_pass_next)],
             ap[w_passive > 0, .(fundno, permno, yq, w_passive)], by = c("fundno","permno","yq"))
cat(sprintf("validation vs b04 on %s continuing positions: max abs diff %.2e, corr %.8f\n",
            format(nrow(chk), big.mark = ","), chk[, max(abs(wp - w_passive))], chk[, cor(wp, w_passive)]))

# exit candidates: held at the previous report, absent at the fund's next report
cand <- h[!is.na(next_yq) & is.finite(w_pass_next) & w_pass_next > 0,
          .(fundno, permno, yq = next_yq, next2_yq, w_pass_next, dS = -(shares / so_prev))]
held_now <- unique(h[, .(fundno, permno, yq)])
ex <- cand[!held_now, on = .(fundno, permno, yq)]
n0 <- nrow(ex)
bridged <- unique(h[bridge_prev == TRUE, .(fundno, permno, next2_yq = yq)])
ex <- ex[!bridged, on = .(fundno, permno, next2_yq)]
n1 <- nrow(ex)
ex <- ex[sq[!is.na(qret), .(permno, yq)], on = .(permno, yq), nomatch = 0L]
n2 <- nrow(ex)
fq <- unique(h[, .(fundno, yq, n_holdings)])
ex <- merge(ex, fq, by = c("fundno","yq"))
ex <- ex[n_holdings %between% c(10L, 499L)]
ex[, active_w := -w_pass_next]
ex[!is.finite(dS), dS := NA_real_]
cat(sprintf("exits: %s candidates | %s after removing reporting gaps | %s with a CRSP record | %s in screened fund-quarters\n",
            format(n0, big.mark = ","), format(n1, big.mark = ","), format(n2, big.mark = ","), format(nrow(ex), big.mark = ",")))
cat(sprintf("held rows in the screened active panel: %s | exits add %.1f%% trade rows; mean exit trade %.5f vs mean |held trade| %.5f\n",
            format(ap[n_holdings %between% c(10L, 499L), .N], big.mark = ","),
            100 * nrow(ex) / ap[n_holdings %between% c(10L, 499L), .N], ex[, mean(active_w)],
            ap[n_holdings %between% c(10L, 499L), mean(abs(active_w))]))
write_parquet(ex[, .(fundno, yq, permno, active_w, n_holdings, dS)], file.path(DERIV_DIR, "exits_trades.parquet"))
cat("-> derived/exits_trades.parquet\n")
