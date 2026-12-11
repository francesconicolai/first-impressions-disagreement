# =============================================================================
#  ia_B_level_slope.R -- Anchoring is a LEVEL bias, not a responsiveness bias.
#
#  Beliefs anchor to purchase-time experience (a level shift), but managers who
#  anchor more do NOT respond less to clean public news. We build a fund-level
#  anchoring score from the belief side and ask whether it dampens the TRADE
#  response to analyst earnings-forecast revisions. It does not: the
#  shock x anchoring interaction is not negative (if anything positive), even
#  though news clearly moves trades. Column 2 estimates the anchoring score on
#  each fund's first half and tests on its second half, so the score involves no
#  same-sample or look-ahead information.
#
#  This is the paper's signature distinction from sticky-expectations /
#  under-reaction theories, which are slope (responsiveness) stories.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

av <- read_panel("active_panel", c("fundno","yq","permno","active_w","has_passive","spell_id","holding_age","n_holdings"))
ap <- read_panel("alpha_panel",  c("fundno","yq","permno","alpha","ivar"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
ib <- read_panel("ibes_signals", c("permno","yq","EPS_REV"))
d <- merge(av, ap, by = c("fundno","yq","permno"))
d <- merge(d, sq, by = c("permno","yq"))
d <- merge(d, ib, by = c("permno","yq"), all.x = TRUE)
d <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & has_passive &
         !is.na(qret) & !is.na(logme) & !is.na(alpha) & !is.na(ivar)]
r4 <- build_r4f()
d <- add_first_impression(d, r4)
d <- d[!is.na(first4) & !is.na(rec4)]
qs <- quantile(d$alpha, c(.005, .995), na.rm = TRUE); d[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
d[, z_alpha := zscore(alpha)]                          # global standardization (Panel A)
d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
d[, z_first4 := zscore(first4), by = yq]
d[, z_rec    := zscore(rec4),   by = yq]

## --- fund-level anchoring score A_f (belief side, full sample) ------------
d[, prod := zscore(alpha) * (z_first4 - z_rec), by = yq]
af <- d[!is.na(prod), .(Araw = mean(prod), n = .N), by = fundno][n >= 150]
af[, A_f := as.numeric(scale(Araw))]
d <- merge(d, af[, .(fundno, A_f)], by = "fundno")

## --- trade response and news shock ---------------------------------------
setorder(d, spell_id, yq)
d[, active_w_lag := shift(active_w), by = spell_id]
d[, R := abs(active_w - active_w_lag) * 1e4]           # in basis points of weight (readable)
d[, aw_lag_abs := abs(active_w_lag) * 1e4]
d[, S := zscore(abs(EPS_REV)), by = yq]

## --- trade response to news x anchoring (the SLOPE) -----------------------
## Clustering: fund, stock, and quarter (the shock varies at stock x quarter).
e <- d[!is.na(S) & !is.na(R) & !is.na(A_f) & !is.na(aw_lag_abs)]
mB <- feols(R ~ S + S:A_f + A_f + aw_lag_abs + logme + holding_age + logivar | yq,
            e, cluster = ~ fundno + permno + yq)

## split-sample variant: A_f from each fund's FIRST half, tested on the second
## half (no same-sample or look-ahead information in the score)
d[, half2 := yq > median(yq), by = fundno]
af1 <- d[half2 == FALSE & !is.na(prod), .(Araw = mean(prod), n = .N), by = fundno][n >= 75]
af1[, A_f := as.numeric(scale(Araw))]
e2 <- d[half2 == TRUE, !c("A_f")]
e2 <- merge(e2, af1[, .(fundno, A_f)], by = "fundno")
e2 <- e2[!is.na(S) & !is.na(R) & !is.na(A_f) & !is.na(aw_lag_abs)]
mB2 <- feols(R ~ S + S:A_f + A_f + aw_lag_abs + logme + holding_age + logivar | yq,
             e2, cluster = ~ fundno + permno + yq)

cat(sprintf("\nnews moves trades (b1):      %+.4f bp (t %+.1f) | split-sample %+.4f bp (t %+.1f)\n",
            coef(mB)["S"], coeftable(mB)["S","t value"],
            coef(mB2)["S"], coeftable(mB2)["S","t value"]))
cat(sprintf("shock x anchoring (b2):      %+.4f bp (t %+.1f) | split-sample %+.4f bp (t %+.1f)   <- NOT the under-reaction sign\n",
            coef(mB)["S:A_f"], coeftable(mB)["S:A_f","t value"],
            coef(mB2)["S:A_f"], coeftable(mB2)["S:A_f","t value"]))

## per-quintile response-to-news slope
e[, Aq := cut(A_f, quantile(A_f, 0:5/5), include.lowest = TRUE, labels = FALSE)]
mq <- feols(R ~ S * factor(Aq) + aw_lag_abs + logme | yq, e, cluster = ~ fundno + permno + yq)
ct <- coef(mq)
slopes <- data.table(Aq = 1:5)
slopes[, slope := ct["S"] + c(0, ct[grep("^S:factor\\(Aq\\)", names(ct))])]
## standard error of each quintile slope (a linear combination of coefficients)
V <- vcov(mq)
se_of <- function(q) if (q == 1) sqrt(V["S", "S"]) else {
  cc <- sprintf("S:factor(Aq)%d", q); sqrt(V["S", "S"] + V[cc, cc] + 2 * V["S", cc]) }
slopes[, se := vapply(Aq, se_of, numeric(1))]
slopes[, `:=`(lo = slope - 1.96 * se, hi = slope + 1.96 * se)]
slopes <- merge(slopes, e[, .(Amean = mean(A_f)), by = Aq], by = "Aq")
cat("response-to-news slope by anchoring quintile (Q1 low .. Q5 high):\n  ",
    paste(sprintf("Q%d:%.5f", slopes$Aq, slopes$slope), collapse = "  "), "\n")

save_tex(list("Full-sample" = mB, "Split-sample" = mB2),
         file = "t04_level_slope.tex",
         title = "Anchoring does not dampen the trade response to news. Active-trade magnitude on an analyst-revision shock, the shock interacted with fund anchoring, and controls.",
         label = "tab:levelslope",
         notes = "The dependent variable is the active-trade magnitude in basis points of portfolio weight. Shock = $|$analyst FY1 EPS-forecast revision$|$, standardized within quarter; anchoring = the fund-level loading of perceived alpha on the first-impression versus recent return, standardized across funds. Column 1 estimates the anchoring score on the full sample; column 2 estimates it on each fund's first half and tests on the second half, so the score involves no same-sample information. A dampened response to news predicts a negative interaction. Quarter fixed effects; three-way (fund, stock, and quarter) clustered t-statistics. IBES coverage restricts the sample to ~1999 onward.")

## --- Signature figure: the trade response to news is flat across anchoring -
## Each point is the response-to-news slope in an anchoring quintile, with a
## 95% confidence interval. A dampened response (under-reaction) would slope
## down across the quintiles; it does not.
pB <- ggplot(slopes, aes(Aq, slope)) +
  ref_line(0) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(breaks = 1:5, labels = c("Q1\nlow","Q2","Q3","Q4","Q5\nhigh")) +
  labs(x = "Fund anchoring", y = "dResponse / dShock")
save_fig(pB, "f04_level_slope", w = 6.6, h = 4.2)
cat("-> t04_level_slope.tex, f04_level_slope.{pdf,png}\n")
