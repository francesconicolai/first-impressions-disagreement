# =============================================================================
#  ia_B_learning_kbuckets.R -- robustness of the serial-position curve to
#  the number of buckets.
#
#  The main serial-position figure (Figure~\ref{fig:learncurve}) splits the middle
#  of the spell into three equal sub-buckets, five segments in all. A referee can
#  ask whether the near-zero middle is an artifact of using only three middle
#  buckets. Here we hold the two end windows fixed at the first four quarters
#  (primacy) and the last four quarters (recency) -- the objects the paper defines
#  -- and refine only the middle, into M = 3, 6, 8 sub-buckets, giving 5, 8, and 10
#  segments. On one common sample the middle stays flat and near zero at every
#  granularity while the two ends stay high, so the U is not an artifact of the
#  middle segmentation. Quarter (not stock-by-quarter) fixed effects, so the common
#  recent return is left in and the last window carries recency, as in the main
#  figure.
#
#  (Equal fractional buckets of the whole spell are the wrong cut here: the first
#  fractional bucket is round(h/K) quarters, which for a typical spell is one or
#  two quarters rather than the fixed first-impression year, so it mechanically
#  dilutes primacy. Primacy is a fixed four-quarter window, not a fixed fraction.)
#
#  Emits: fa_learning_kbuckets.{pdf,png}.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

MS   <- c(3L, 6L, 8L)                 # middle sub-buckets -> 5, 8, 10 segments
MIN_AGE <- 8L + max(MS)               # common sample: ends (8q) plus M distinct middle quarters

# --- positions: spell id, holding age, perceived alpha, firm controls --------
av <- read_panel("active_panel", c("fundno","yq","permno","spell_id","holding_age","n_holdings"))
ap <- read_panel("alpha_panel",  c("fundno","yq","permno","alpha","ivar"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
d  <- merge(av, ap, by = c("fundno","yq","permno"))
d  <- merge(d,  sq, by = c("permno","yq"))
d  <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) &
        !is.na(alpha) & !is.na(ivar) & !is.na(logme) & !is.na(qret) &
        !is.na(spell_id) & !is.na(holding_age) & holding_age >= 1L]

# cumulative spell log-return by holding age (the experience path of the position)
setorder(d, spell_id, yq)
d[, lgr   := log1p(pmin(pmax(qret, -0.8), 3.0))]
d[, cumlg := cumsum(lgr), by = spell_id]
qs <- quantile(d$alpha, c(.005, .995), na.rm = TRUE); d[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
d[, z_alpha := zscore(alpha)]                            # standardized once, as in the main figure
d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]

# lookup of cumulative return at an arbitrary holding age within a spell (built on
# the FULL age path, so boundaries below MIN_AGE are still recoverable)
la <- d[, .(spell_id, age = holding_age, cumlg)]; setkey(la, spell_id, age)
cum_at <- function(sid, target_age) {
  q <- data.table(spell_id = sid, age = as.integer(pmax(target_age, 0L)))
  v <- la[q, on = .(spell_id, age), roll = TRUE]$cumlg   # nearest observed age <= target
  v[is.na(v) | target_age <= 0L] <- 0
  v
}

S <- d[holding_age >= MIN_AGE]                           # common regression sample

# --- fixed 4q ends; middle split into M equal sub-buckets --------------------
fit_M <- function(M) {
  b <- copy(S)
  b[, cum4      := cum_at(spell_id, rep(4L, .N))]        # cum return at age 4
  b[, cum_hm4   := cum_at(spell_id, holding_age - 4L)]   # cum return at age h-4
  Bm <- matrix(0, nrow(b), M + 1); Bm[, 1] <- b$cum4; Bm[, M + 1] <- b$cum_hm4
  for (j in 1:(M - 1))                                   # interior middle boundaries in [4, h-4]
    Bm[, j + 1] <- cum_at(b$spell_id, 4L + as.integer(round((b$holding_age - 8L) * j / M)))
  b[, z_first := zscore(cum4), by = yq]                  # first 4 quarters (primacy)
  b[, z_last  := zscore(cumlg - cum_hm4), by = yq]       # last 4 quarters (recency)
  mterms <- sprintf("z_mid%d", 1:M)
  for (j in 1:M) { b[, .mm := Bm[, j + 1] - Bm[, j]]; b[, (mterms[j]) := zscore(.mm), by = yq] }
  terms <- c("z_first", mterms, "z_last")
  m  <- feols(as.formula(sprintf("z_alpha ~ %s + logme + logivar | yq", paste(terms, collapse = " + "))),
              b, cluster = ~ permno + yq)
  ct <- coeftable(m)[terms, , drop = FALSE]
  pos <- c(0.06, 0.06 + 0.88 * (1:M) / (M + 1), 0.94)    # first at 0.06, last at 0.94
  data.table(M = M, seg = M + 2L, pos = pos,
             b = ct[, "Estimate"], se = ct[, "Std. Error"], nobs = m$nobs)
}

fig <- rbindlist(lapply(MS, fit_M))
fig[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
fig[, panel := factor(sprintf("%d segments", seg), levels = sprintf("%d segments", MS + 2L))]

cat(sprintf("\nserial-position robustness | common sample: spells >= %dq | N = %s\n",
            MIN_AGE, formatC(fig$nobs[1], format = "d", big.mark = ",")))
for (mm in MS) { f <- fig[M == mm]; nseg <- mm + 2L
  cat(sprintf("  %2d segments: first %.3f | middle [%.3f, %.3f] | last %.3f\n",
              nseg, f$b[1], min(f$b[2:(nseg - 1)]), max(f$b[2:(nseg - 1)]), f$b[nseg])) }

# --- figure: the U survives every middle refinement --------------------------
p <- ggplot(fig, aes(pos, b)) +
  ref_line(0) +
  geom_line(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(aes(ymin = lo, ymax = hi)) +
  facet_wrap(~ panel, nrow = 1) +
  scale_x_continuous(breaks = c(0.06, 0.5, 0.94), labels = c("first 4q","middle","last 4q"),
                     limits = c(0, 1)) +
  labs(x = "Position in the holding period", y = "Loading of belief on segment return (per SD)")
save_fig(p, "fa_learning_kbuckets", w = 9.5, h = 3.6)
cat("\n-> fa_learning_kbuckets.{pdf,png}\n")
