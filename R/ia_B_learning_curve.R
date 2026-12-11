# =============================================================================
#  ia_B_learning_curve.R -- It is learning, not mechanical extrapolation.
#
#  Two signatures of genuine Bayesian learning over a holding spell:
#   (A) the UPDATING GAIN -- how much the belief revises per unit of the current
#       return -- FALLS with holding age (the posterior tightens with experience);
#   (B) position CONVICTION (portfolio weight) GROWS with holding age.
#  Mechanical extrapolation would imply neither: a fixed extrapolative rule keeps
#  the gain constant and does not accumulate conviction. Learning does both.
#
#  Figure only (f07_learning_curve): two panels --
#   (A) updating gain by holding-age bucket, with 95% CIs, log-age x;
#   (B) conviction (fund-quarter-adjusted weight) by age, with the fitted log-age trend + 95% CI.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

gp <- merge(read_panel("gp_alpha_panel", c("fundno","yq","permno","alpha","w","n_holdings","spell_id","holding_age")),
            read_panel("stock_qret", c("permno","yq","qret")), by = c("permno","yq"))
gp <- gp[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(qret) & !is.na(alpha)]
setorder(gp, spell_id, yq)
qs <- quantile(gp$alpha, c(.005, .995), na.rm = TRUE); gp[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
# belief revision over ONE quarter only: require the previous in-spell report to
# be the adjacent calendar quarter, so a semi-annual reporter's two-quarter
# revision is never paired with a single quarter's return
gp[, dm := fifelse(yq - shift(yq) == 1L, alpha - shift(alpha), NA_real_), by = spell_id]
gp[, r  := pmin(pmax(qret, -0.8), 3.0)]
gp[, z_dm := zscore(dm), by = yq]; gp[, z_r := zscore(r), by = yq]

## --- (A) updating gain by holding age -------------------------------------
g2 <- gp[holding_age >= 2 & is.finite(z_dm) & is.finite(z_r)]
g2[, agebkt := cut(holding_age, c(0, 2, 4, 8, 16, Inf))]
# Plot each bucket at the mean holding age it actually contains, computed from the
# estimation sample, instead of a hand-set midpoint. ia_B_mechanism_sim.R reads these
# positions so the simulated profiles are drawn on exactly the same x as the data.
MIDS <- g2[, .(mid = mean(holding_age)), by = agebkt][order(agebkt), mid]
cat(sprintf("age-bucket positions (mean age in bucket): %s\n",
            paste(sprintf("%.1f", MIDS), collapse = ", ")))
mg <- feols(z_dm ~ i(agebkt, z_r) | fundno^yq, g2, cluster = ~ permno + yq)
ct <- coeftable(mg)
gains <- data.table(mid = MIDS, b = ct[, "Estimate"], se = ct[, "Std. Error"])
gains[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
cat(sprintf("\ngain: young (age %.0f) %.3f  ->  old (age %.0f) %.3f   (declines = learning)\n",
            MIDS[1], gains$b[1], MIDS[5], gains$b[5]))
# Hand the measured profile to ia_B_mechanism_sim.R, which plots it against the
# simulated mechanical and learning benchmarks. 07 runs before a13 in run_all.
fwrite(gains, file.path(dirname(FIG_DIR), "gain_profile_data.csv"))

## --- (B) conviction grows with age ----------------------------------------
mc <- feols(w ~ log(holding_age) | fundno^yq, gp, cluster = ~ permno + yq)
b_conv <- coef(mc)["log(holding_age)"]; t_conv <- coeftable(mc)["log(holding_age)","t value"]
cat(sprintf("conviction: d(weight)/d(log age) = %+.5f (t %+.1f)  (grows = posterior tightens)\n",
            b_conv, t_conv))
# Plot the WITHIN fund-by-quarter relationship the regression above estimates. Raw means
# fall with age through composition -- which positions survive to old age differs across
# funds and quarters -- so partial out fundno^yq (additive demean, re-centred) before binning.
wbar <- mean(gp$w, na.rm = TRUE)
gp[, w_fq := w - mean(w, na.rm = TRUE) + wbar, by = .(fundno, yq)]
conv <- gp[holding_age <= 40, {
  m <- mean(w_fq, na.rm = TRUE)
  s <- sd(w_fq, na.rm = TRUE) / sqrt(sum(is.finite(w_fq)))
  .(w = m, se = s, lo = m - 1.96 * s, hi = m + 1.96 * s)
}, by = .(age = holding_age)][order(age)]
cat(sprintf("conviction (binned, fund-quarter adj): age %.0f %.5f -> age %.0f %.5f\n",
            conv$age[1], conv$w[1], conv$age[nrow(conv)], conv$w[nrow(conv)]))
# The composition the fund-quarter FE removes: a position only reaches high age in a
# fund that kept it, and those funds run larger books. Since weights sum to one, the
# larger book carries a smaller average weight, which tilts the RAW age profile down
# even as the within-cell profile rises. Both profiles reported for the text.
cmp <- gp[holding_age <= 40, .(raw = mean(w, na.rm = TRUE), within = mean(w_fq, na.rm = TRUE),
                               nhold = mean(n_holdings, na.rm = TRUE)),
          by = .(age = holding_age)][order(age)]
f <- cmp[1]; l <- cmp[nrow(cmp)]
cat(sprintf("composition: raw weight age %.0f %.5f -> age %.0f %.5f (%+.1f%%) | within %.5f -> %.5f (%+.1f%%)\n",
            f$age, f$raw, l$age, l$raw, 100 * (l$raw / f$raw - 1),
            f$within, l$within, 100 * (l$within / f$within - 1)))
cat(sprintf("             holdings count of contributing fund-quarters: %.0f -> %.0f\n",
            f$nhold, l$nhold))
# Hand the conviction profile to ia_B_mechanism_sim.R as well, which assembles the
# three-panel main-text figure from these two profiles plus the simulated benchmarks.
fwrite(conv, file.path(dirname(FIG_DIR), "conviction_profile_data.csv"))

## --- Figure ---------------------------------------------------------------
# The main-text figure needs the simulated mechanical and learning benchmarks
# alongside these two profiles, so ia_B_mechanism_sim.R assembles it from the two
# CSVs written above and owns f07_learning_curve.{pdf,png}. This script does not
# draw it, to keep a single writer for that file.
cat("-> gain_profile_data.csv, conviction_profile_data.csv",
    "(figure assembled by ia_B_mechanism_sim.R)\n")
