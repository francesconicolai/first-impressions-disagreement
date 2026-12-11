# =============================================================================
#  ia_D_placebo_entry.R -- INTERNET APPENDIX tab:placebo_entry: random entry
#  dates on the same stock, with and without stock-volatility controls.
#
#  Each of NDRAW draws assigns
#  every manager-stock pair of the origin sample a random entry date drawn
#  uniformly from the stock's own return history, recomputes first-impression
#  dispersion, and re-estimates the loading of belief dispersion in the three
#  columns (stock + quarter FE; stock + quarter FE with recent, idiosyncratic,
#  and long-run volatility controls; quarter FE with the controls) on the
#  Output: output/tables/t05b_placebo.tex. Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")
NDRAW <- as.integer(Sys.getenv("NDRAW", "10000"))

cm <- iad_read("completed_fund_managers_A", c("manager","permno","yq","alpha_static","ret_mgr"))
z <- cm[, .(a = mean(alpha_static), r0 = first(ret_mgr)), by = .(manager, permno, yq)]; rm(cm); gc()
D <- iad_read("table_common_sample_A", c("permno","yq","z_belief_disp","z_first_ret_disp","rvol_trail"))
z <- merge(z, D[, .(permno, yq)], by = c("permno","yq"))
setorder(D, permno, yq); D[, gid := .I]
z <- merge(z, D[, .(permno, yq, gid)], by = c("permno","yq"))
## volatility controls
sq <- read_panel("stock_qret", c("permno","yq","qret")); sq <- sq[!is.na(qret)]; sq[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
setorder(sq, permno, yq); sq[, `:=`(n = seq_len(.N), s1 = cumsum(lgr), s2 = cumsum(lgr^2)), by = permno]
sq[, lrvol := fifelse(n >= 8, log(sqrt(pmax((s2 - s1^2 / n) / (n - 1), 1e-8))), NA_real_)]
D <- merge(D, sq[, .(permno, yq, lrvol)], by = c("permno","yq"), all.x = TRUE)
fb <- read_panel("factor_betas", c("permno","yq","ivar")); D <- merge(D, fb, by = c("permno","yq"), all.x = TRUE)
setorder(D, gid)
D[, `:=`(c_rec = zscore(log(pmin(pmax(rvol_trail, 0.02), 3))), c_med = zscore(log(pmin(pmax(ivar, 1e-4), 0.25))), c_lr = zscore(lrvol)), by = yq]
ok0 <- D[, is.finite(c_rec) & is.finite(c_med) & is.finite(c_lr)]
say("stock-quarters %s; with all three volatility controls %s", big(nrow(D)), big(sum(ok0)))
## placebo machinery: pair-level uniform draw over the stock's return history
r4 <- build_r4f()[is.finite(r4f), .(permno, yq, r4f)]; setorder(r4, permno, yq)
pc <- r4[, .(np = .N), by = permno]; pc[, off := cumsum(shift(np, fill = 0L))]; r4vals <- r4$r4f
pairs <- unique(z[, .(manager, permno, r0)]); pairs[, pid := .I]; pairs <- merge(pairs, pc, by = "permno"); setorder(pairs, pid)
SK <- merge(z[, .(manager, permno, gid)], pairs[, .(manager, permno, pid)], by = c("manager","permno"))
RT <- data.table(gid = SK$gid, rr = 0.0); prow <- SK$pid; G <- nrow(D)
say("manager-stock pairs %s", big(nrow(pairs)))
disp <- function(rr_pair) { set(RT, j = "rr", value = rr_pair[prow])
  ag <- RT[, .(S1 = sum(rr), S2 = sum(rr * rr), n = .N), by = gid]
  d <- rep(NA_real_, G); d[ag$gid] <- sqrt(pmax((ag$S2 - ag$S1^2 / ag$n) / (ag$n - 1), 0)); d }
yb <- D$z_belief_disp; qq <- D$yq; perm <- D$permno
X <- as.matrix(D[, .(c_rec, c_med, c_lr)])
fit4 <- function(dvec) {
  zd <- ave(dvec, qq, FUN = function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
  ok <- is.finite(zd) & is.finite(yb) & ok0; out <- c()
  for (fe in c("A", "D")) {
    fl <- if (fe == "A") list(qq[ok]) else list(perm[ok], qq[ok])
    yd <- fixest::demean(yb[ok], fl); xd <- fixest::demean(zd[ok], fl)
    out[paste0(fe, "_nc")] <- sum(yd * xd) / sum(xd^2)
    Cd <- fixest::demean(X[ok, , drop = FALSE], fl)
    ry <- lm.fit(Cd, yd)$residuals; rx <- lm.fit(Cd, xd)$residuals
    out[paste0(fe, "_c")] <- sum(ry * rx) / sum(rx^2) }
  out }
Tr <- fit4(disp(pairs$r0))
## actual loadings with clustered t-statistics
D[, fd_true := disp(pairs$r0)]; D[, z_fd := zscore(fd_true), by = yq]; x <- D[ok0]
m1 <- feols(z_belief_disp ~ z_first_ret_disp | permno + yq, x, cluster = ~ permno + yq)
m2 <- feols(z_belief_disp ~ z_fd + c_rec + c_med + c_lr | permno + yq, x, cluster = ~ permno + yq)
m3 <- feols(z_belief_disp ~ z_fd + c_rec + c_med + c_lr | yq, x, cluster = ~ permno + yq)
say("actual: %.4f (t %.2f) | %.4f (t %.2f) | %.4f (t %.2f) | N %s", coef(m1)[1], tval(m1, "z_first_ret_disp"),
    coef(m2)["z_fd"], tval(m2, "z_fd"), coef(m3)["z_fd"], tval(m3, "z_fd"), big(m1$nobs))
# projections of the dependent variable and the controls are prepared once, each draw
# recomputes only the placebo dispersion, and draws run in parallel (SIM_THREADS);
# used R's generator, so individual draws differ from it.
iad_pl_cpp(); NTH <- as.integer(Sys.getenv("SIM_THREADS", max(1L, parallel::detectCores() - 1L)))
zd0 <- ave(disp(pairs$r0), qq, FUN = function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
okr <- is.finite(zd0) & is.finite(yb) & ok0
SPC <- list(A = iad_pl_spec(yb[okr], perm[okr], qq[okr], FALSE, X[okr, ]),
            D = iad_pl_spec(yb[okr], perm[okr], qq[okr], TRUE,  X[okr, ]))
qid <- match(qq, sort(unique(qq))) - 1L
KR <- pl_run(r4vals, pairs$off, pairs$np, pairs$r0, prow - 1L, SK$gid - 1L, G, qid, max(qid) + 1L,
             which(okr) - 1L, unname(SPC), NDRAW, 20260924L, NTH)
stopifnot(KR$bad_draws == 0L)
colnames(KR$coef) <- c("A_nc", "A_c", "D_nc", "D_c"); PL <- KR$coef[-1, , drop = FALSE]
say("kernel check against fixest on the actual dates: max difference %.2e", max(abs(KR$coef[1, colnames(PL)] - Tr[colnames(PL)])))
stopifnot(max(abs(KR$coef[1, colnames(PL)] - Tr[colnames(PL)])) < 1e-6)
for (k in colnames(PL)) say("PLACEBO %s: mean %.4f [%.4f, %.4f] | actual %.4f | draws at or above %d",
    k, mean(PL[, k]), quantile(PL[, k], .025), quantile(PL[, k], .975), Tr[k], sum(PL[, k] >= Tr[k]))
cols <- c("D_nc", "D_c", "A_c"); MS <- list(list(m1, "z_first_ret_disp"), list(m2, "z_fd"), list(m3, "z_fd"))
rng <- function(k) sprintf("[%s, %s]", fmt_num(quantile(PL[, k], .025)), fmt_num(quantile(PL[, k], .975)))
write_fragment("tab:placebo_entry", c("\\begin{tabular}{lccc}", "\\toprule", " & (1) & (2) & (3) \\\\", "\\midrule",
  sprintf("Actual entry dates & %s \\\\", paste(sapply(MS, function(z) coef_cell(coef(z[[1]])[[z[[2]]]], tval(z[[1]], z[[2]]))), collapse = " & ")),
  sprintf(" & %s \\\\", paste(sapply(MS, function(z) t_cell(tval(z[[1]], z[[2]]))), collapse = " & ")),
  sprintf("Random entry dates on the same stock, mean over %s draws & %s \\\\", big(NDRAW), paste(sapply(cols, function(k) fmt_num(mean(PL[, k]))), collapse = " & ")),
  sprintf("Random entry dates, 2.5th to 97.5th percentile & %s \\\\", paste(sapply(cols, rng), collapse = " & ")),
  sprintf("Draws with a loading at or above the actual loading & %s \\\\", paste(sapply(cols, function(k) sprintf("%d / %s", sum(PL[, k] >= Tr[k]), big(NDRAW))), collapse = " & ")),
  "\\midrule",
  "Stock-volatility controls & No & Yes & Yes \\\\", "Fixed effects & Stock, quarter & Stock, quarter & Quarter \\\\",
  "Dependent variable & Belief dispersion & Belief dispersion & Belief dispersion \\\\",
  sprintf("Observations & %s \\\\", paste(sapply(MS, function(z) big(z[[1]]$nobs)), collapse = " & ")),
  "\\bottomrule", "\\end{tabular}"), "t05b_placebo.tex")
