# =============================================================================
#  ia_A_reliability.R -- Split-window reliability of the recovered alpha.
#
#  The paper states that classical measurement error inflates the standard
#  deviation of the recovered alpha, so a loading stated in SDs of measured
#  alpha understates the movement of the belief itself. This script quantifies
#  the part of that understatement that comes from ESTIMATING THE RISK MODEL,
#  by rebuilding the inversion twice per sampled quarter with betas,
#  idiosyncratic variances, and the factor covariance estimated on DISJOINT
#  halves of the sixty-month window (odd versus even months). The two half
#  inversions share the reported holdings, so noise in the weights is common to
#  both and the correlation below does NOT capture it: the resulting bound on
#  the attenuation is a LOWER bound.
#
#  Let r be the within-quarter correlation of the two half-window alphas.
#  Each half uses about thirty months against the shipped sixty, so the shipped
#  alpha's reliability with respect to risk-model noise is the split-half
#  (Spearman-Brown) adjustment  rel = 2r/(1+r),  and a loading stated in SDs of
#  measured alpha understates the loading in SDs of the (risk-model-)noise-free
#  belief by at least the factor  1/sqrt(rel).
#
#  Design: QSAMPLE evenly spaced quarters spanning the sample; within each, the
#  full f01/f02 pipeline is mirrored per half (cov-method betas, NaN-aware,
#  clipped as in f02; benchmark = cap-weighted betas; fund active exposure;
#  alpha = beta'(Sf a) + ivar (w - mktwt)).
#
#  Output: console log only (the paper cites the headline correlation and the
#  implied factor; no table).
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
set.seed(42)

FACT <- c("mktrf","smb","hml","umd")
WIN  <- 60L; MINOBS_H <- 12L
## twenty quarters, every eighth quarter from 1985Q1
QS <- seq(1985L*4L, 2023L*4L, by = 8L)
cat(sprintf("sampled quarters: %d (%d..%d)\n", length(QS), min(QS) %/% 4L, max(QS) %/% 4L))

## ---- monthly returns and factors -------------------------------------------
ff <- setDT(arrow::read_parquet(FF_FILE))
ff[, dt := as.Date(date)]
ff[, ym := as.integer(format(dt,"%Y"))*12L + as.integer(format(dt,"%m")) - 1L]
ff <- ff[, c("ym","rf",FACT), with = FALSE]

MSFD <- file.path(DATA_ROOT, "crsp_stock", "msf")
mf   <- list.files(MSFD, pattern = "^msf_[0-9]{4}\\.parquet$", full.names = TRUE)
MS <- rbindlist(lapply(mf, function(f) {
  m <- setDT(arrow::read_parquet(f, col_select = c("permno","date","ret")))
  m[, dt := as.Date(date)]
  m[, ym := as.integer(format(dt,"%Y"))*12L + as.integer(format(dt,"%m")) - 1L]
  m[, ret := suppressWarnings(as.numeric(ret))]
  m[is.finite(ret), .(permno = as.integer(permno), ym, ret)]
}))
MS <- merge(MS, ff[, .(ym, rf)], by = "ym")
MS[, exc := ret - rf][, c("ret","rf") := NULL]
setkey(MS, permno, ym)
cat(sprintf("monthly excess returns: %s rows\n", format(nrow(MS), big.mark=",")))

HP <- read_panel("alpha_panel", c("fundno","yq","permno","w","n_holdings"))
HP <- HP[yq %in% QS & n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
HP[, `:=`(permno = as.integer(permno), yq = as.integer(yq))]
MW <- read_panel("stock_qret", c("permno","yq","mktwt"))
MW[, `:=`(permno = as.integer(permno), yq = as.integer(yq))]

## ---- per-quarter, per-half inversion ---------------------------------------
half_betas <- function(long, ffh) {
  ## Sf and factor means from the half's months; cov(r,F) per stock NaN-aware
  Fm <- as.matrix(ffh[, ..FACT]); Sf <- cov(Fm)
  fbar <- colMeans(Fm)
  long <- merge(long, ffh, by = "ym")
  st <- long[, {
    n <- .N
    if (n < MINOBS_H) NULL else {
      mr <- mean(exc)
      cv <- vapply(FACT, function(k) mean(exc*get(k)) - mr*mean(get(k)), 0)
      list(n = n, vr = var(exc), c1 = cv[1], c2 = cv[2], c3 = cv[3], c4 = cv[4])
    }
  }, by = permno]
  Ci <- as.matrix(st[, .(c1,c2,c3,c4)])
  B  <- Ci %*% solve(Sf)                      # beta_i = Sf^-1 cov(r,F), row-wise
  B  <- pmin(pmax(B, -4), 4)                  # f02 clipping
  iv <- pmin(pmax(st$vr - rowSums(B*Ci), 1e-4), 0.25)
  data.table(permno = st$permno, b1 = B[,1], b2 = B[,2], b3 = B[,3], b4 = B[,4],
             ivar = iv, Sf = list(Sf))
}

alpha_half <- function(bh, hq, mw) {
  Sf <- bh$Sf[[1]]
  d <- merge(hq, bh[, .(permno,b1,b2,b3,b4,ivar)], by = "permno")
  d <- merge(d, mw, by = "permno", all.x = TRUE); d[!is.finite(mktwt), mktwt := 0]
  ## benchmark betas: cap-weighted across unique stocks
  bb <- d[mktwt > 0 & !duplicated(permno), .(bench1 = sum(b1*mktwt)/sum(mktwt), bench2 = sum(b2*mktwt)/sum(mktwt),
                       bench3 = sum(b3*mktwt)/sum(mktwt), bench4 = sum(b4*mktwt)/sum(mktwt))]
  ## fund active factor exposure a = sum w beta - bench, then Sf a
  fb <- d[, .(f1 = sum(w*b1), f2 = sum(w*b2), f3 = sum(w*b3), f4 = sum(w*b4)), by = fundno]
  A  <- as.matrix(fb[, .(f1 - bb$bench1, f2 - bb$bench2, f3 - bb$bench3, f4 - bb$bench4)])
  SfA <- A %*% t(Sf)
  fb[, `:=`(s1 = SfA[,1], s2 = SfA[,2], s3 = SfA[,3], s4 = SfA[,4])]
  d <- merge(d, fb[, .(fundno,s1,s2,s3,s4)], by = "fundno")
  d[, alpha_fac  := b1*s1 + b2*s2 + b3*s3 + b4*s4]
  d[, alpha_idio := ivar*(w - mktwt)]
  d[, alpha := alpha_fac + alpha_idio]
  d[, .(fundno, permno, alpha, alpha_fac, alpha_idio)]
}

res <- list(); k <- 0L
for (qy in QS) {
  yr <- qy %/% 4L; q <- qy %% 4L
  ym_end <- yr*12L + 3L*q + 2L
  win <- (ym_end - WIN + 1L):ym_end
  hq  <- HP[yq == qy, .(fundno, permno, w)]
  if (nrow(hq) < 1000L) next
  perms <- unique(hq$permno)
  long <- MS[permno %in% perms & ym %in% win]
  mw   <- MW[yq == qy, .(permno, mktwt)]
  out <- vector("list", 2L)
  for (h in 0:1) {
    ffh <- ff[ym %in% win & ym %% 2L == h]
    bh  <- half_betas(long[ym %% 2L == h], ffh)
    out[[h+1L]] <- alpha_half(bh, hq, mw)
  }
  m <- merge(out[[1]], out[[2]], by = c("fundno","permno"), suffixes = c("_1","_2"))
  ## winsorize each half as the baseline winsorizes alpha
  for (v in c("alpha_1","alpha_2")) m[[v]] <- winsor(m[[v]], .005)
  k <- k + 1L
  res[[k]] <- data.table(yq = qy, n = nrow(m),
    r_alpha = cor(m$alpha_1, m$alpha_2),
    r_fac   = cor(m$alpha_fac_1,  m$alpha_fac_2),
    r_idio  = cor(m$alpha_idio_1, m$alpha_idio_2))
  cat(sprintf("  %d Q%d  positions %s | corr alpha %.3f (fac %.3f, idio %.3f)\n",
      yr, q + 1L, format(nrow(m), big.mark=","), res[[k]]$r_alpha,
      res[[k]]$r_fac, res[[k]]$r_idio))
}
R <- rbindlist(res)

## ---- the headline ----------------------------------------------------------
r_med <- median(R$r_alpha); r_pool <- R[, sum(r_alpha*n)/sum(n)]
sb    <- function(r) 2*r/(1+r)                      # split-half adjustment
fac   <- function(r) 1/sqrt(sb(r))
cat("\n=============================================================================\n")
cat(sprintf("half-window alpha correlation: median %.3f | position-weighted %.3f | range [%.3f, %.3f] over %d quarters\n",
    r_med, r_pool, min(R$r_alpha), max(R$r_alpha), nrow(R)))
cat(sprintf("split-half (Spearman-Brown) reliability of the SHIPPED sixty-month alpha,\n"))
cat(sprintf("with respect to risk-model estimation noise: 2r/(1+r) = %.3f (median r)\n", sb(r_med)))
cat(sprintf("implied attenuation factor for an SD-unit loading: 1/sqrt(rel) = %.2f\n", fac(r_med)))
cat("\nSCOPE. The two halves share the reported holdings, so weight-level noise is\n")
cat("common to both and is NOT captured: the factor above is a LOWER bound on the\n")
cat("total understatement. Components: median corr factor part ")
cat(sprintf("%.3f, idiosyncratic part %.3f.\n", median(R$r_fac), median(R$r_idio)))
cat(sprintf("\nPAPER-READY: r = %.2f, rel = %.2f, factor at least %.2f\n",
    r_med, sb(r_med), fac(r_med)))
