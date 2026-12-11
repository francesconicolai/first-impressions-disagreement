# =============================================================================
#  ia_B_weighting_fit.R -- APPENDIX: the experience-weighting function, monotone
#  recency versus a primacy term.
#
#  The experience-effects literature fits a monotone weight on past returns that
#  declines from the most recent experience, with a recency parameter of about
#  1.3 to 1.5 \citep{MalmendierNagel2011, Malmendier2021}. On the holdings panel
#  we fit the same monotone weight and ask whether a primacy term improves the
#  fit. The weight on the return experienced at spell-age j (j=1 oldest, j=a
#  current) is w(j;lambda) = j^lambda / sum_{j'} j'^lambda, so lambda>0 puts more
#  weight on recent spell-ages; A(lambda) = sum_j w(j;lambda) r_j is the weighted
#  experienced return. We pick the best monotone-recency lambda (lambda>=0) by
#  fit, then compare the monotone model to the same model augmented with the
#  first-impression (primacy) and the recent (recency) returns.
#
#  This is the panel counterpart to the footnote-10 test of Malmendier-Nagel
#  (2011), who report that non-monotone weights did not improve fit in repeated
#  cross-sections. Quarter fixed effects and firm controls, matching the
#  serial-position curve of Figure~\ref{fig:learncurve}.
#
#  Output: output/tables/ta28_weighting_fit.tex   (Internet Appendix, tab:weightfit)
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")

wr2 <- function(m) tryCatch(fixest::fitstat(m, "wr2")$wr2, error = function(e) NA_real_)
CL  <- ~ permno + yq

# --- the paper's serial-position frame (ia_B_learning_buckets.R) ---------
av <- read_panel("active_panel", c("fundno","yq","permno","spell_id","holding_age","n_holdings"))
ap <- read_panel("alpha_panel",  c("fundno","yq","permno","alpha","ivar"))
sq <- read_panel("stock_qret",   c("permno","yq","qret","logme"))
d  <- merge(av, ap, by = c("fundno","yq","permno"))
d  <- merge(d,  sq, by = c("permno","yq"))
d  <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) &
        !is.na(alpha) & !is.na(ivar) & !is.na(logme) & !is.na(qret) &
        !is.na(spell_id) & !is.na(holding_age) & holding_age >= 1]
qs <- quantile(d$alpha, c(.005, .995), na.rm = TRUE); d[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]
d[, z_alpha := zscore(alpha)]
d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
setorder(d, spell_id, holding_age)
d[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
d[, cumlg := cumsum(lgr), by = spell_id]
la <- d[, .(spell_id, age = holding_age, cumlg)]; setkey(la, spell_id, age)
cum_at <- function(sid, target_age) {
  q <- data.table(spell_id = sid, age = as.integer(pmax(target_age, 0L)))
  v <- la[q, on = .(spell_id, age), roll = TRUE]$cumlg
  v[is.na(v) | target_age <= 0L] <- 0; v
}
d[, seg_start := cum_at(spell_id, rep(4L, .N))]                 # first 4q return (primacy)
d[, seg_end   := cumlg - cum_at(spell_id, holding_age - 4L)]    # last 4q return (recency)

A_lambda <- function(lam) {
  d[, ww := (as.numeric(holding_age))^lam]
  d[, num := cumsum(ww * lgr), by = spell_id]
  d[, den := cumsum(ww),        by = spell_id]
  a <- d$num / d$den; d[, c("ww","num","den") := NULL]; a
}

S <- d[holding_age >= 8L]                                       # need an experience path

# --- best monotone-recency lambda (lambda>=0) by fit -------------------------
grid <- c(0, 0.5, 1, 1.5, 2, 3, 5)
r2 <- sapply(grid, function(lam) {
  S[, A := A_lambda(lam)[d$holding_age >= 8L]]; S[, zA_mono := zscore(A), by = yq]
  wr2(feols(z_alpha ~ zA_mono + logme + logivar | yq, S, cluster = CL))
})
lam_rec <- grid[which.max(r2)]
cat(sprintf("best monotone-recency lambda = %.1f (within-R2 %.4f); grid R2: %s\n",
            lam_rec, max(r2), paste(sprintf("%.1f:%.4f", grid, r2), collapse = " ")))

# --- monotone vs primacy vs recency add-ons ----------------------------------
S[, A := A_lambda(lam_rec)[d$holding_age >= 8L]]
S[, zA_mono := zscore(A),        by = yq]
S[, z_first := zscore(seg_start), by = yq]
S[, z_rec   := zscore(seg_end),   by = yq]
m1 <- feols(z_alpha ~ zA_mono                     + logme + logivar | yq, S, cluster = CL)
m2 <- feols(z_alpha ~ zA_mono + z_first           + logme + logivar | yq, S, cluster = CL)
m3 <- feols(z_alpha ~ zA_mono           + z_rec   + logme + logivar | yq, S, cluster = CL)
m4 <- feols(z_alpha ~ zA_mono + z_first + z_rec   + logme + logivar | yq, S, cluster = CL)
cat(sprintf("monotone wR2 %.5f | +primacy %.5f (dR2 %+.5f) | +recency %.5f (dR2 %+.5f)\n",
            wr2(m1), wr2(m2), wr2(m2)-wr2(m1), wr2(m3), wr2(m3)-wr2(m1)))

notes <- sprintf(paste(
  "The dependent variable is perceived alpha (winsorized at 0.5/99.5 and standardized).",
  "The monotone experienced return is $A(\\lambda)=\\sum_j w(j;\\lambda)\\,r_j$ with",
  "$w(j;\\lambda)=j^{\\lambda}/\\sum_{j'} j'^{\\lambda}$ over the returns experienced at spell-ages",
  "$j=1,\\dots,a$ (age $1$ oldest), so $\\lambda>0$ weights recent spell-ages more; the recency",
  "parameter that best fits on its own is $\\lambda=%.1f$, within the 1.3--1.5 range estimated by",
  "\\citet{MalmendierNagel2011}. Column~1 uses this monotone weight alone; columns~2--4 add the",
  "first-impression (first four quarters) and the recent (last four quarters) returns. All returns",
  "standardized within quarter; log size and log idiosyncratic variance and quarter fixed effects",
  "included; holding spells of at least eight quarters. $t$-statistics in parentheses, two-way",
  "clustered by stock and quarter."), lam_rec)

save_tex(list("Monotone" = m1, "+ Primacy" = m2, "+ Recency" = m3, "Both" = m4),
         file = "ta28_weighting_fit.tex",
         title = "The experience-weighting function: does a primacy term improve fit over the best monotone recency weight?",
         label = "tab:weightfit",
         keep = c("zA_mono","z_first","z_rec"),
         headers = c("Monotone", "+ Primacy", "+ Recency", "Both"),
         show_spec = FALSE, within_r2 = TRUE, notes = notes,
         overrides = c(zA_mono = "Monotone experience-weighted return"))
cat("-> ta28_weighting_fit.tex\n")
