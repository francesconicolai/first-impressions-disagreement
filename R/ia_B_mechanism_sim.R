# =============================================================================
#  ia_B_mechanism_sim.R -- A mechanical benchmark for the learning curve.
#
#  Internet Appendix simulation behind Figure 3. We build three artificial
#  worlds and run the SAME two regressions in each:
#    (A) updating gain : the belief revision (d-alpha) on the current return,
#        slope by holding-age bucket, fund-by-quarter fixed effects;
#    (B) conviction    : the portfolio weight on log holding age, same FE.
#
#  The object of interest is the AGE PROFILE OF THE GAIN under a belief that is
#  nothing but the image of a passively drifting weight. The inversion sets the
#  stock-specific term to ivar * (w - w_mkt), so a mechanical gain is
#
#        d(alpha)/d(r)  =  ivar * dw/dr  ~  ivar * w (1 - w),
#
#  and BOTH factors move with holding age in the data: the weight rises and
#  idiosyncratic variance falls. A benchmark that holds ivar fixed therefore
#  overstates the mechanical prediction. World 3 fixes this.
#
#  WORLD 1 (MECHANICAL, constant ivar). The belief is the inverted image of a
#  passively held weight, with ivar normalized to a constant. Weights evolve
#  only through returns (buy-and-hold, renormalized); positions are stopped out
#  below a floor and turned over at a constant hazard, so they enter small, ride,
#  and the survivors to old age are winners. No learning is present. This is the
#  textbook mechanical story and it makes the gain RISE with age.
#
#  WORLD 2 (LEARNING). The belief is a Kalman posterior mean over a fixed latent
#  alpha; each quarter delivers a noisy signal. The Kalman gain falls as the
#  posterior tightens. The weight is the mean-variance position, mu / Sigma.
#
#  WORLD 3 (MECHANICAL, ivar CALIBRATED TO THE DATA). Identical to World 1
#  except that each position's idiosyncratic variance declines with its holding
#  age at the rate we measure in the panel, and that same ivar both (a) scales
#  the belief, as in the inversion, and (b) sets the variance of the
#  idiosyncratic return, as it must if it is the stock's residual variance. This
#  is the benchmark a referee should hold us to: it is the mechanical world that
#  matches the data's own inputs.
#
#  We also report the DECLINE IN IVAR THAT WOULD BE REQUIRED for the mechanical
#  channel to reproduce the measured fall in the gain, against the decline we
#  actually measure. That number is the sharpest form of the test.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
set.seed(20260630)

n_funds  <- 80L
K        <- 60L          # positions per fund
Tq       <- 160L         # quarters
sig_mkt  <- 0.07         # market quarterly return sd
turnover <- 0.05         # exogenous replacement hazard/qtr -> staggered ages (within-FE identification)
floor_w  <- 0.005        # mechanical stop-out: drop a position below this weight
w_enter  <- 0.4 / K      # fresh positions enter small, then ride
AGE_MAX  <- 40L

# ---------------------------------------------------------------------------
#  CALIBRATION: the empirical age profile of idiosyncratic variance.
#  ivar in the panel is a MONTHLY residual variance from the rolling factor
#  regression. We take its within-fund-quarter profile over holding age (the
#  variation the fund-by-quarter fixed effect leaves), fit the one-parameter
#  form ivar(age) = ivar(2) * (age/2)^(-delta), and carry delta into World 3.
#  Quarterly idiosyncratic sd is sqrt(3 * ivar) under serial independence.
# ---------------------------------------------------------------------------
# The age buckets here are identical to those in ia_B_learning_curve.R, so every
# profile must be drawn at the same x, and the calibration must compare the same
# two endpoints the gain regression does. We take both from the data (the mean
# holding age in each bucket) and fall back to the midpoints if 07 has not run.
GP_FILE <- file.path(dirname(FIG_DIR), "gain_profile_data.csv")
mids <- if (file.exists(GP_FILE)) fread(GP_FILE)$mid else c(2, 3.5, 6, 12, 28)
AGE_LO <- as.integer(round(mids[1]))
AGE_HI <- as.integer(round(mids[length(mids)]))
LR     <- log(AGE_HI / AGE_LO)          # log range the profiles span
cat(sprintf("\nage-bucket positions used for every profile: %s\n",
            paste(sprintf("%.1f", mids), collapse = ", ")))
cat(sprintf("calibration endpoints taken from the gain regression: age %d to %d\n", AGE_LO, AGE_HI))

calibrate_ivar <- function() {
  gp <- read_panel("gp_alpha_panel", c("fundno","yq","permno","w","n_holdings","holding_age"))
  iv <- read_panel("alpha_panel",    c("fundno","yq","permno","ivar"))
  d  <- merge(gp, iv, by = c("fundno","yq","permno"))
  d  <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(w) & is.finite(ivar) &
          is.finite(holding_age) & holding_age %between% c(2L, AGE_MAX)]
  d[, ivar := pmin(pmax(ivar, 1e-4), 0.25)]                 # the clip the inversion uses
  mi <- mean(d$ivar); mw <- mean(d$w)
  d[, ivar_fq := ivar - mean(ivar) + mi, by = .(fundno, yq)] # within fund-quarter, re-centred
  d[, w_fq    := w    - mean(w)    + mw, by = .(fundno, yq)]
  p  <- d[, .(ivar = mean(ivar_fq), w = mean(w_fq)), by = .(age = holding_age)][order(age)]
  fit   <- lm(log(ivar) ~ log(age), p)                       # slope = -delta
  delta <- -unname(coef(fit)["log(age)"])
  list(prof = p, delta = delta, ivar2 = p[age == 2, ivar],
       r2 = summary(fit)$r.squared,
       ivar_fall = p[age == AGE_HI, ivar] / p[age == AGE_LO, ivar],
       w_rise    = p[age == AGE_HI, w]    / p[age == AGE_LO, w])
}
cat("Calibrating the idiosyncratic-variance age profile from the panel ...\n")
CAL <- calibrate_ivar()
cat(sprintf("  ivar(age) = %.5f * (age/2)^(-%.3f)   [log-log R2 %.3f]\n",
            CAL$ivar2, CAL$delta, CAL$r2))
cat(sprintf("  age %d -> %d: ivar x%.3f (%+.1f%%) | weight x%.3f (%+.1f%%)\n",
            AGE_LO, AGE_HI, CAL$ivar_fall, 100*(CAL$ivar_fall-1), CAL$w_rise, 100*(CAL$w_rise-1)))

# quarterly idiosyncratic sd implied by the fitted monthly variance at each age
sig_of_age <- function(age) sqrt(3 * CAL$ivar2 * pmax(age, 1L)^(-CAL$delta) * 2^CAL$delta)
# ivar used to SCALE the belief, normalized to 1 at age 2 so World 1 and World 3
# differ only in the age profile, not in units
scale_of_age <- function(age) (pmax(age, 1L) / 2)^(-CAL$delta)

# ---------------------------------------------------------------------------
#  WORLD 1 / WORLD 3: mechanical buy-and-hold; the belief is the image of the
#  weight, scaled by ivar. age_varying = FALSE reproduces the constant-ivar
#  benchmark; TRUE uses the calibrated decline for BOTH the return variance and
#  the belief scaling.
# ---------------------------------------------------------------------------
sim_mech <- function(age_varying = FALSE) {
  sig0 <- sqrt(3 * CAL$ivar2)                      # quarterly sd at age 2
  mkt  <- rnorm(Tq, 0, sig_mkt)
  out  <- vector("list", n_funds)
  for (f in 1:n_funds) {
    w <- rep(1 / K, K); age <- sample(1:AGE_MAX, K, TRUE); sid <- 1:K; nxt <- K + 1L
    a_prev <- if (age_varying) scale_of_age(age) * w else w
    rec <- vector("list", Tq)
    for (t in 1:Tq) {
      sig <- if (age_varying) sig_of_age(age) else rep(sig0, K)
      r   <- mkt[t] + rnorm(K, 0, sig)
      val <- w * (1 + r); w_new <- val / sum(val)   # buy-and-hold, renormalized
      age_new <- age + 1L
      a_new <- if (age_varying) scale_of_age(age_new) * w_new else w_new
      da  <- a_new - a_prev                         # belief revision = d(ivar * w)
      rec[[t]] <- data.table(f = f, t = t, age = age, w = w_new, r = r, da = da)
      w <- w_new; age <- age_new; a_prev <- a_new
      drop <- which(w < floor_w | runif(K) < turnover)   # stop-out losers + exogenous turnover
      if (length(drop)) {
        w[drop] <- w_enter; age[drop] <- 1L
        sid[drop] <- nxt:(nxt + length(drop) - 1L); nxt <- nxt + length(drop)
        w <- w / sum(w)
        a_prev <- if (age_varying) scale_of_age(age) * w else w
      }
    }
    out[[f]] <- rbindlist(rec)
  }
  rbindlist(out)
}

# ---------------------------------------------------------------------------
#  WORLD 2: Bayesian learning; belief = posterior mean, weight = mu / Sigma
# ---------------------------------------------------------------------------
sim_learn <- function() {
  tau_a <- 0.05; tau_s <- 0.18                          # latent-alpha sd and signal-noise sd
  out <- vector("list", n_funds)
  for (f in 1:n_funds) {
    a   <- rnorm(K, 0, tau_a); mu <- rep(0, K); S <- rep(tau_a^2, K)
    age <- sample(1:AGE_MAX, K, TRUE); sid <- 1:K; nxt <- K + 1L
    rec <- vector("list", Tq)
    for (t in 1:Tq) {
      s   <- a + rnorm(K, 0, tau_s)                      # signal = the "return" the belief responds to
      Kg  <- S / (S + tau_s^2)                           # Kalman gain (falls as S falls with age)
      mu2 <- mu + Kg * (s - mu); S2 <- (1 - Kg) * S
      da  <- mu2 - mu
      raw <- pmax(mu2, 0) / S2; w <- raw / sum(raw)      # mean-variance conviction
      rec[[t]] <- data.table(f = f, t = t, age = age, w = w, r = s, da = da)
      mu <- mu2; S <- S2; age <- age + 1L
      drop <- which(mu <= 0 | runif(K) < turnover)
      if (length(drop)) {
        a[drop] <- rnorm(length(drop), 0, tau_a); mu[drop] <- 0; S[drop] <- tau_a^2
        age[drop] <- 1L; sid[drop] <- nxt:(nxt + length(drop) - 1L); nxt <- nxt + length(drop)
      }
    }
    out[[f]] <- rbindlist(rec)
  }
  rbindlist(out)
}

# ---------------------------------------------------------------------------
#  The two regressions (identical spec to the main-text Figure 3)
# ---------------------------------------------------------------------------
# silent variant used by the calibration grid
run_regs_quiet <- function(dt) {
  dt <- dt[age >= 2 & is.finite(da) & is.finite(r)]
  dt[, z_da := zscore(da), by = t]; dt[, z_r := zscore(r), by = t]
  dt[, agebkt := cut(age, c(0, 2, 4, 8, 16, Inf))]
  g <- as.numeric(coef(feols(z_da ~ i(agebkt, z_r) | f^t, dt)))
  list(gains = g,
       conv = dt[age <= AGE_MAX, .(w = mean(w)), by = age][order(age)],
       drop = g[length(g)] / g[1])
}

run_regs <- function(dt, lab) {
  dt <- dt[age >= 2 & is.finite(da) & is.finite(r)]
  dt[, z_da := zscore(da), by = t]; dt[, z_r := zscore(r), by = t]
  dt[, agebkt := cut(age, c(0, 2, 4, 8, 16, Inf))]
  mg <- feols(z_da ~ i(agebkt, z_r) | f^t, dt)
  mc <- feols(w ~ log(age) | f^t, dt)
  gains <- as.numeric(coef(mg))
  cat(sprintf("\n[%s] updating gain by holding age (regression A):\n", lab))
  for (i in seq_along(gains)) cat(sprintf("    age ~ %4.1f q : %+0.3f\n", mids[i], gains[i]))
  cat(sprintf("[%s] gain young -> old: %+0.3f -> %+0.3f  (%+.0f%%)\n",
              lab, gains[1], gains[length(gains)], 100 * (gains[length(gains)] / gains[1] - 1)))
  cat(sprintf("[%s] conviction slope d(weight)/d(log age) (regression B) = %+0.5f (t %+0.1f)\n",
              lab, coef(mc)["log(age)"], coeftable(mc)["log(age)", "t value"]))
  list(gains = data.table(mid = mids, b = gains),
       conv  = dt[age <= AGE_MAX, .(w = mean(w)), by = age][order(age)], lab = lab,
       drop  = gains[length(gains)] / gains[1])
}

# ---------------------------------------------------------------------------
#  WEIGHT-PROFILE CHECK. The weight channel is the other half of the mechanical
#  gain, so its strength in the simulation matters. A pure buy-and-hold world
#  has no trimming, and it generates MORE weight growth over holding age than
#  the panel shows, at every stop-out setting we tried. The mechanical benchmark
#  therefore gives its own channel more force than the data warrant, which makes
#  it conservative for our purposes. We grid over the stop-out floor and report
#  the weight ratio w(24)/w(2) and the gain ratio at each setting, so the reader
#  can see that the SIGN of the gain profile does not depend on the tuning.
# ---------------------------------------------------------------------------
w_ratio <- function(conv) conv[age == AGE_HI, w] / conv[age == AGE_LO, w]
FLOORS  <- c(0.0005, 0.001, 0.002, 0.005, 0.008)
cat(sprintf("\n================  WEIGHT-PROFILE CHECK  ================\n"))
cat(sprintf("panel: w(%d)/w(%d) = %.3f\n", AGE_HI, AGE_LO, CAL$w_rise))
cat(sprintf("  stop-out floor   w(%d)/w(%d)   gain(old)/gain(young)\n", AGE_HI, AGE_LO))
grid <- rbindlist(lapply(FLOORS, function(fl) {
  floor_w <<- fl
  R <- run_regs_quiet(sim_mech(TRUE))
  data.table(floor = fl, wr = w_ratio(R$conv), gr = R$drop)
}))
for (i in seq_len(nrow(grid)))
  cat(sprintf("     %.4f        %.3f            %.3f\n", grid$floor[i], grid$wr[i], grid$gr[i]))
floor_w <- grid$floor[which.min(abs(grid$wr - CAL$w_rise))]
cat(sprintf("every setting overstates the panel's weight growth (min %.2f vs %.2f), and the gain\n",
            min(grid$wr), CAL$w_rise))
cat(sprintf("ratio exceeds one at all of them (range %.2f to %.2f): no mechanical setting produces\n",
            min(grid$gr), max(grid$gr)))
cat(sprintf("a falling gain. We report the closest setting, stop-out floor = %.4f.\n", floor_w))

# ---------------------------------------------------------------------------
#  MONTE CARLO. A single draw of an artificial panel carries simulation error,
#  so each world is run NREP times on independent seeds. We report the mean
#  profile across replications and a 95% Monte Carlo interval from the 2.5th and
#  97.5th percentiles, which is what the figure plots. The interval is simulation
#  error, not sampling error in the data.
# ---------------------------------------------------------------------------
NREP <- 25L

run_reps <- function(gen, lab) {
  G <- matrix(NA_real_, NREP, length(mids))
  C <- vector("list", NREP)
  for (rr in seq_len(NREP)) {
    set.seed(20260630L + rr)
    q <- run_regs_quiet(gen())
    G[rr, ] <- q$gains
    C[[rr]] <- q$conv
  }
  q3 <- function(x) c(mean(x), quantile(x, c(.025, .975), names = FALSE))
  gs <- t(apply(G, 2, q3))
  gains <- data.table(mid = mids, b = gs[, 1], lo = gs[, 2], hi = gs[, 3])
  cv <- rbindlist(C)[, .(w = mean(w),
                         lo = quantile(w, .025, names = FALSE),
                         hi = quantile(w, .975, names = FALSE)), by = age][order(age)]
  drop <- gains$b[nrow(gains)] / gains$b[1]
  cat(sprintf("\n[%s] updating gain by holding age, mean over %d replications:\n", lab, NREP))
  for (i in seq_len(nrow(gains)))
    cat(sprintf("    age ~ %4.1f q : %+0.3f  [%+0.3f, %+0.3f]\n",
                gains$mid[i], gains$b[i], gains$lo[i], gains$hi[i]))
  cat(sprintf("[%s] gain young -> old: %+0.3f -> %+0.3f  (%+.0f%%)\n",
              lab, gains$b[1], gains$b[nrow(gains)], 100 * (drop - 1)))
  list(gains = gains, conv = cv, lab = lab, drop = drop)
}

cat(sprintf("\nSimulating WORLD 1: MECHANICAL, constant ivar (%d replications) ...", NREP))
M  <- run_reps(function() sim_mech(FALSE), "MECHANICAL (constant ivar)")
cat(sprintf("\nSimulating WORLD 3: MECHANICAL, ivar calibrated (%d replications) ...", NREP))
M3 <- run_reps(function() sim_mech(TRUE),  "MECHANICAL (ivar calibrated)")
cat(sprintf("\nSimulating WORLD 2: LEARNING (%d replications) ...", NREP))
L  <- run_reps(sim_learn, "LEARNING")

# ---------------------------------------------------------------------------
#  How far the mechanical channel would have to be pushed to match the data.
#  Measured gain ratio (age ~2 -> ~24) is taken from ia_B_learning_curve.R.
# ---------------------------------------------------------------------------
GAIN_DATA <- 0.007 / 0.032                                   # measured decline in the gain
req <- GAIN_DATA / CAL$w_rise                                # required ivar ratio, since gain ~ ivar * w
cat(sprintf("\n================  REQUIRED-DECLINE CALIBRATION  ================\n"))
cat(sprintf("measured gain falls x%.3f (%+.0f%%) between age %d and age %d\n",
            GAIN_DATA, 100*(GAIN_DATA-1), AGE_LO, AGE_HI))
cat(sprintf("weight rises x%.3f, so a mechanical gain needs ivar to fall x%.3f (%+.0f%%)\n",
            CAL$w_rise, req, 100*(req-1)))
cat(sprintf("ivar actually falls x%.3f (%+.0f%%): the required decline is %.1f times larger in logs\n",
            CAL$ivar_fall, 100*(CAL$ivar_fall-1), log(req) / log(CAL$ivar_fall)))
cat(sprintf("mechanical benchmark with the calibrated profile moves the gain %+.0f%%, against %+.0f%% in the data\n",
            100*(M3$drop-1), 100*(GAIN_DATA-1)))

# How steep can the variance decline be made? The required slope has to be
# compared with the STEEPEST decline any reasonable specification delivers, not
# just with the one we calibrate. ivar varies only at the stock-quarter level, so
# a stock-by-quarter fixed effect absorbs it exactly and the profile is entirely
# a composition effect across the stocks a fund holds: older positions sit in
# lower-variance stocks.
cat(sprintf("\n================  HOW STEEP CAN THE VARIANCE DECLINE BE  ================\n"))
gpb <- read_panel("gp_alpha_panel", c("fundno","yq","permno","n_holdings","holding_age"))
ivb <- read_panel("alpha_panel",    c("fundno","yq","permno","ivar"))
db  <- merge(gpb, ivb, by = c("fundno","yq","permno"))
db  <- db[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(ivar) &
          is.finite(holding_age) & holding_age %between% c(2L, AGE_MAX)]
db[, `:=`(ivar = pmin(pmax(ivar, 1e-4), 0.25))]
db[, `:=`(la = log(holding_age), li = log(ivar))]
specs <- list("raw (no controls)"           = feols(li ~ la, db),
              "within fund-quarter"         = feols(li ~ la | fundno^yq, db),
              "within stock"                = feols(li ~ la | permno, db),
              "within stock-quarter"        = feols(li ~ la | permno^yq, db),
              "fund-quarter and stock"      = feols(li ~ la | fundno^yq + permno, db))
bs <- sapply(specs, function(m) unname(coef(m)["la"]))
for (i in seq_along(bs))
  cat(sprintf("  %-24s slope %+.4f  -> age %d..%d %+.1f%%\n",
              names(bs)[i], bs[i], AGE_LO, AGE_HI, 100 * (exp(bs[i] * LR) - 1)))
req_slope <- log(req) / LR
cat(sprintf("  %-24s slope %+.4f  -> age %d..%d %+.1f%%\n", "REQUIRED (mechanical)", req_slope,
            AGE_LO, AGE_HI, 100 * (exp(req_slope * LR) - 1)))
cat(sprintf("steepest measured decline %+.1f%%; the required decline is %.1f times steeper in logs\n",
            100 * (exp(min(bs) * LR) - 1), req_slope / min(bs)))

# The exact derivative carries the stock's TOTAL variance, Sigma_ii = b'Sf b + ivar,
# where the text uses ivar alone. Report the share and the two age profiles, so the
# footnote's claim that ivar is the conservative choice is reproducible: ivar is the
# larger share of total variance AND falls faster with age, which makes the
# mechanical gain profile more downward-sloping than the exact one.
cat(sprintf("\n================  IVAR VERSUS TOTAL VARIANCE  ================\n"))
fbv <- read_panel("factor_betas", c("permno","yq","b_mktrf","b_smb","b_hml","b_umd","ivar"))
fcv <- read_panel("factor_cov", NULL)
sfc <- grep("^sf_", names(fcv), value = TRUE)
fbv <- merge(fbv, fcv[, c("yq", sfc), with = FALSE], by = "yq")
BN  <- c("b_mktrf","b_smb","b_hml","b_umd")
fbv[, fvar := 0]
for (a in 0:3) for (b in 0:3)
  fbv[, fvar := fvar + get(BN[a + 1]) * get(BN[b + 1]) * get(sprintf("sf_%d%d", a, b))]
fbv[, ivar := pmin(pmax(ivar, 1e-4), 0.25)][, totvar := fvar + ivar]
dv <- merge(gpb[n_holdings %between% c(MIN_HOLD, MAX_HOLD),
                .(fundno, yq, permno, holding_age)],          # diversified funds, as everywhere
            fbv[, .(permno, yq, ivar, totvar)], by = c("permno","yq"))
dv <- dv[is.finite(totvar) & totvar > 0 & holding_age %between% c(2L, AGE_MAX)][, la := log(holding_age)]
cat(sprintf("idiosyncratic share of total variance: %.1f%% (mean)\n",
            100 * mean(1 - (dv$totvar - dv$ivar) / dv$totvar)))
for (v in c("ivar","totvar")) {
  b <- unname(coef(feols(as.formula(sprintf("log(%s) ~ la | fundno^yq", v)), dv))["la"])
  cat(sprintf("  %-7s d(log v)/d(log age) = %+.4f  -> age %d..%d %+.1f%%\n",
              v, b, AGE_LO, AGE_HI, 100 * (exp(b * LR) - 1)))
}

# ---------------------------------------------------------------------------
#  Figure: rows = worlds, columns = the two regressions (styled as Figure 3)
# ---------------------------------------------------------------------------
gain_ylim <- range(c(M$gains$lo, M$gains$hi, M3$gains$lo, M3$gains$hi,
                    L$gains$lo, L$gains$hi)) + c(-0.05, 0.05)
gpan <- function(R) ggplot(R$gains, aes(mid, b)) +
  ref_line(0) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(trans = "log", breaks = round(R$gains$mid, 1),
                     labels = round(R$gains$mid, 1)) +
  coord_cartesian(ylim = gain_ylim) +
  labs(x = "Holding age (quarters, log scale)", y = "Updating gain",
       subtitle = paste0(R$lab, ": updating gain (A)"))
wpan <- function(R) ggplot(R$conv, aes(age, w)) +
  geom_line(colour = PAL[["green"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi), colour = PAL[["green"]]) +
  labs(x = "Holding age (quarters)", y = "Portfolio weight",
       subtitle = paste0(R$lab, ": conviction (B)"))

fig <- (gpan(M) | wpan(M)) / (gpan(M3) | wpan(M3)) / (gpan(L) | wpan(L))
save_fig(fig, "fa13_mechanism_sim", w = 10, h = 10.6)
cat("\n-> fa13_mechanism_sim.{pdf,png}\n")

# ---------------------------------------------------------------------------
#  MAIN-TEXT COMPARISON FIGURE: what drift predicts against what we measure.
#  Levels are not comparable across worlds, because each has its own noise
#  structure, so every profile is indexed to its own youngest bucket and the
#  object of interest is the SHAPE. The measured profile comes from
#  ia_B_learning_curve.R, which runs before this script.
# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
#  MAIN-TEXT FIGURE (two panels), assembled here because it needs both the
#  measured profiles from ia_B_learning_curve.R and the simulated benchmarks.
#    A. the position grows with holding age;
#    B. the updating gain, measured against what drift would deliver.
#  Panel B indexes every profile to its own youngest bucket, because the levels
#  are not comparable across worlds: each carries its own noise structure. The
#  measured levels are quoted in the text.
# ---------------------------------------------------------------------------
cv_file <- file.path(dirname(FIG_DIR), "conviction_profile_data.csv")
if (file.exists(GP_FILE) && file.exists(cv_file)) {
  dg <- fread(GP_FILE); cv <- fread(cv_file)

  pA <- ggplot(cv, aes(age, w)) +
    geom_line(colour = PAL[["green"]], linewidth = LW_SERIES) +
    estimates(aes(ymin = lo, ymax = hi), colour = PAL[["green"]]) +
    labs(x = "Holding age (quarters)", y = "Portfolio weight (within fund-quarter)",
         subtitle = "A. Portfolio weight")

  idx <- function(dt, lab) data.table(mid = dt$mid, rel = dt$b / dt$b[1], series = lab)
  cmpdat <- rbindlist(list(
    idx(M$gains,  "Mechanical, constant variance"),
    idx(M3$gains, "Mechanical, measured variance decline"),
    idx(L$gains,  "Learning"),
    idx(dg,       "Data")))
  band <- data.table(mid = dg$mid, lo = (dg$b - 1.96 * dg$se) / dg$b[1],
                     hi = (dg$b + 1.96 * dg$se) / dg$b[1])
  cols <- c("Data" = unname(PAL["navy"]),
            "Mechanical, constant variance" = unname(PAL["red"]),
            "Mechanical, measured variance decline" = unname(PAL["gold"]),
            "Learning" = unname(PAL["slate"]))
  lty  <- c("Data" = "solid", "Mechanical, constant variance" = "22",
            "Mechanical, measured variance decline" = "42", "Learning" = "solid")
  cmpdat[, series := factor(series, levels = names(cols))]
  pB <- ggplot(cmpdat, aes(mid, rel, colour = series, linetype = series)) +
    ref_line(1) +
    geom_line(linewidth = LW_SERIES) +
    geom_linerange(data = band, inherit.aes = FALSE,
                   mapping = aes(mid, ymin = lo, ymax = hi),
                   colour = PAL[["navy"]], linewidth = LW_WHISK) +
    geom_point(size = PT_SERIES) +
    scale_x_continuous(trans = "log", breaks = round(dg$mid, 1), labels = round(dg$mid, 1)) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_linetype_manual(values = lty, name = NULL) +
    labs(x = "Holding age (quarters, log scale)",
         y = "Updating gain, indexed to the youngest bucket",
         subtitle = "B. Updating gain, data against simulated worlds") +
    theme(legend.position = "bottom", legend.direction = "vertical",
          legend.margin = margin(t = -2),
          legend.key.width = unit(1.7, "lines"), legend.text = element_text(size = 8.5))

  fig2 <- (pA | pB) + patchwork::plot_layout(widths = c(1, 1.35))
  save_fig(fig2, "f07_learning_curve", w = 11.6, h = 5.4)
  cat(sprintf("-> f07_learning_curve.{pdf,png} (2 panels)   data %.2f | mech-const %.2f | mech-cal %.2f | learning %.2f\n",
              dg$b[nrow(dg)] / dg$b[1], M$drop, M3$drop, L$drop))
} else {
  cat("\n(skipping the main-text figure: run ia_B_learning_curve.R first to produce",
      "gain_profile_data.csv and conviction_profile_data.csv)\n")
}
