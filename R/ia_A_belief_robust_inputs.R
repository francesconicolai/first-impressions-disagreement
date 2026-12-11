# =============================================================================
#  ia_A_belief_robust_inputs.R -- DERIVED INPUTS for tab:rb_belief (Panels A and B).
#
#  Step 1 (risk models).
#  betas, idiosyncratic variances and factor covariances under CAPM, FF3, FF4
#  (the baseline; reproduces build/factor_betas to 1e-10), FF5 and FF6, with the
#  f01 conventions (>= 24 monthly observations, sample covariances, betas capped
#  at +-4, ivar in [1e-4, 0.25]).
#  Step 2 (belief variants).
#  diversified-fund position of universe A (held + eligible zeros) re-inverted
#  (i) under each risk model and (ii) under the Garleanu-Pedersen aim portfolio
#  at trading speeds 0.10, 0.15, 0.18, 0.25, 0.50, 1.00 (clipped, normalized aim
#  from the active panel, FF4 risk); the stored alpha is reproduced exactly under
#  FF4. Adds the fund-first anchor (first held quarter with a finite size), the
#  prior-report flag, and the primacy-sample flag.
#
#  Output: derived/v5_iab_rb/risk_inputs/{capm,ff3,ff4,ff5,ff6}_{betas.parquet,cov.rds},
#          derived/v5_iab_rb/fund_anchors.parquet, derived/v5_iab_rb/variants/v_<yq>.parquet
# =============================================================================
Sys.setenv(MF_UNIVERSE = "A")
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); arrow::set_cpu_count(2)
suppressPackageStartupMessages(library(dplyr))
RB <- file.path(DERIV_DIR, "v5_iab_rb"); RI <- file.path(RB, "risk_inputs"); VD <- file.path(RB, "variants")
for (p in c(RB, RI, VD)) dir.create(p, showWarnings = FALSE, recursive = TRUE)
rd <- function(f, cols = NULL) as.data.table(if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = cols))
say <- function(...) { cat(format(Sys.time()), paste0(..., collapse = ""), "\n"); flush.console() }

## ============================ Step 1: risk inputs =============================
fact <- c("mktrf","smb","hml","rmw","cma","umd")
mods <- list(capm = 1L, ff3 = 1:3, ff4 = c(1:3, 6L), ff5 = 1:5, ff6 = 1:6)
if (!file.exists(file.path(RI, "ff6_cov.rds"))) {
  ym <- function(x) as.integer(format(as.Date(x), "%Y")) * 12L + as.integer(format(as.Date(x), "%m")) - 1L
  ff4 <- rd(file.path(DATA_ROOT, "ff/factors_monthly.parquet")); ff4[, ym := ym(date)]
  ff5 <- rd(file.path(DATA_ROOT, "ff/fivefactors_monthly.parquet")); ff5[, ym := ym(date)]
  ff <- merge(ff4[, .(ym, rf, mktrf, smb, hml, umd)], ff5[, .(ym, rmw, cma)], by = "ym")
  ff <- ff[complete.cases(ff)]
  ms <- rbindlist(lapply(list.files(file.path(DATA_ROOT, "crsp_stock/msf"), pattern = "\\.parquet$", full.names = TRUE), function(f) {
    x <- rd(f, c("permno","date","ret")); x[, .(permno = as.integer(permno), ym = ym(date), ret = suppressWarnings(as.numeric(ret)))] }))
  ms <- merge(ms, ff[, .(ym, rf)], by = "ym")[is.finite(ret), .(permno, ym, exc = ret - rf)]
  stopifnot(!anyDuplicated(ms, by = c("permno","ym"))); setkey(ms, ym)
  minym <- min(ms$ym)
  qends <- sort(unique(ms[ym %% 12L %in% c(2L, 5L, 8L, 11L) & ym >= 1980L * 12L + 2L & ym < 2025L * 12L, ym]))
  parts <- setNames(vector("list", length(mods)), names(mods)); covparts <- parts
  risk <- function(win, modidx, minobs = 24L) {
    F <- as.matrix(ff[match(win, ym), ..fact]); Fc <- sweep(F, 2, colMeans(F)); Sf6 <- crossprod(Fc) / (nrow(Fc) - 1L)
    sub <- ms[.(win), nomatch = 0L]
    wide <- dcast(sub, ym ~ permno, value.var = "exc")
    R <- as.matrix(wide[match(win, ym), -1]); perms <- as.integer(names(wide)[-1L]); mask <- is.finite(R)
    n <- colSums(mask); keep <- n >= minobs; R <- R[, keep, drop = FALSE]; mask <- mask[, keep, drop = FALSE]; n <- n[keep]; perms <- perms[keep]
    R0 <- R; R0[!mask] <- 0; rb <- colSums(R0) / n
    cross <- crossprod(R0, Fc) - rb * crossprod(mask, Fc)
    covrf <- cross / (n - 1L); vr <- (colSums(R0 * R0) - n * rb * rb) / (n - 1L)
    lapply(modidx, function(j) { S <- Sf6[j, j, drop = FALSE]; B <- covrf[, j, drop = FALSE] %*% solve(S)
      iv <- pmax(1e-6, vr - rowSums((B %*% S) * B))
      d <- as.data.table(B); setnames(d, paste0("b_", fact[j])); d[, `:=`(permno = perms, ivar = pmin(.25, pmax(1e-4, iv)))]
      for (v in paste0("b_", fact[j])) set(d, j = v, value = pmin(4, pmax(-4, d[[v]])))
      list(b = d, S = S) })
  }
  for (qe in qends) {
    qy <- (qe %/% 12L) * 4L + (qe %% 12L) %/% 3L
    win <- ff[ym >= max(qe - 59L, minym) & ym <= qe, ym]; if (length(win) < 24L) next
    z <- risk(win, mods)
    for (m in names(mods)) { z[[m]]$b[, yq := qy]; parts[[m]][[length(parts[[m]]) + 1L]] <- z[[m]]$b; covparts[[m]][[as.character(qy)]] <- z[[m]]$S }
    if (qy %% 4L == 3L) say("Risk inputs through ", qy %/% 4L)
  }
  # FF4 must reproduce the stored baseline risk inputs
  base <- read_panel("factor_betas"); bc <- paste0("b_", fact[mods$ff4])
  for (v in bc) set(base, j = v, value = pmin(4, pmax(-4, base[[v]])))
  base[, ivar := pmin(.25, pmax(1e-4, ivar))]
  v <- merge(base, rbindlist(parts$ff4), by = c("permno","yq"), suffixes = c("_old","_new"))
  err <- max(sapply(c(bc, "ivar"), function(k) max(abs(v[[paste0(k, "_old")]] - v[[paste0(k, "_new")]]))))
  say("FF4 reproduction of build/factor_betas: max abs error ", err, " on ", nrow(v), " rows")
  stopifnot(err < 1e-10, nrow(v) == nrow(base))
  for (m in names(mods)) { arrow::write_parquet(rbindlist(parts[[m]]), file.path(RI, paste0(m, "_betas.parquet")))
                           saveRDS(covparts[[m]], file.path(RI, paste0(m, "_cov.rds"))) }
  rm(ms, parts, covparts, base, v); gc(verbose = FALSE)
}

## ============================ Step 2: belief variants =========================
ap  <- arrow::open_dataset(file.path(BUILD_DIR, "alpha_panel_A.parquet"))
act <- arrow::open_dataset(file.path(BUILD_DIR, "active_panel.parquet"))
sq <- read_panel("stock_qret", c("permno","yq","logme","mktwt")); r4 <- build_r4f()
sq <- merge(sq, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
anchors_file <- file.path(RB, "fund_anchors.parquet")
if (!file.exists(anchors_file)) {
  h <- as.data.table(ap %>% filter(n_holdings >= 10, n_holdings <= 499, held) %>% select(fundno, permno, yq) %>% collect())
  h <- merge(h, sq[is.finite(logme), .(permno, yq)], by = c("permno","yq"))
  anchors <- h[, .(first_ever = min(yq)), by = .(fundno, permno)]; rm(h); gc(verbose = FALSE)
  anchors <- merge(anchors, r4[, .(permno, first_ever = yq, first4 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
  arrow::write_parquet(anchors, anchors_file)
} else anchors <- rd(anchors_file)
rm(r4); gc(verbose = FALSE)
vm <- c("capm","ff3","ff4","ff5","ff6"); R <- list()
for (m in vm) {
  b <- rd(file.path(RI, paste0(m, "_betas.parquet"))); bc <- grep("^b_", names(b), value = TRUE)
  b <- merge(b, sq[, .(permno, yq, mktwt)], by = c("permno","yq"), all.x = TRUE)
  bench <- b[is.finite(mktwt), lapply(.SD, function(x) sum(x * mktwt) / sum(mktwt)), by = yq, .SDcols = bc]
  b[!is.finite(mktwt), mktwt := 0]
  R[[m]] <- list(b = b, bc = bc, bench = bench, S = readRDS(file.path(RI, paste0(m, "_cov.rds"))))
}
cal <- unique(read_panel("holdings_panel", c("fundno","yq"))[yq <= 2024L * 4L + 3L])
cal[, fundno := as.integer(fundno)]; setorder(cal, fundno, yq)
cal[, next_q := shift(yq, type = "lead"), by = fundno]
prior <- cal[!is.na(next_q), .(fundno, yq = next_q, prior_ok = TRUE)]; rm(cal)
invert <- function(h, r, weights = NULL) {
  b <- r$b[yq >= min(h$yq) & yq <= max(h$yq)]; bc <- r$bc
  x <- merge(h[, .(id, fundno, permno, yq, w)], b, by = c("permno","yq"))
  stopifnot(nrow(x) == nrow(h))
  wx <- if (is.null(weights)) x else merge(weights[, .(fundno, permno, yq, w)], b, by = c("permno","yq"))
  bf <- wx[, lapply(.SD, function(z) sum(z * w)), by = .(fundno, yq), .SDcols = bc]
  bf <- merge(bf, r$bench, by = "yq", suffixes = c("", "_bench"))
  sf <- paste0("s", seq_along(bc))
  bf[, (sf) := { A <- as.matrix(.SD[, ..bc]) - as.matrix(.SD[, paste0(bc, "_bench"), with = FALSE])
                 as.data.table(A %*% t(r$S[[as.character(.BY$yq)]])) }, by = yq]
  x <- merge(x, bf[, c("fundno","yq", sf), with = FALSE], by = c("fundno","yq"))
  if (!is.null(weights)) {
    x[, w := NULL]; x <- merge(x, weights[, .(fundno, permno, yq, w)], by = c("fundno","permno","yq"), all.x = TRUE); x[is.na(w), w := 0] }
  x[, a := rowSums(as.matrix(.SD[, ..bc]) * as.matrix(.SD[, ..sf])) + ivar * (w - mktwt)]
  x[order(id), .(alpha = a, ivar)]
}
for (lo in seq(1980L * 4L, 2024L * 4L, by = 8L)) {
  hi <- min(lo + 8L, 2025L * 4L); target <- file.path(VD, sprintf("v_%d.parquet", lo))
  if (file.exists(target)) { say("Existing variant block ", lo); next }
  h <- as.data.table(ap %>% filter(yq >= lo, yq < hi, n_holdings >= 10, n_holdings <= 499) %>%
         select(fundno, permno, yq, w, alpha, held) %>% collect())
  h[, `:=`(fundno = as.integer(fundno), permno = as.integer(permno), yq = as.integer(yq), id = .I)]
  out <- copy(h[, .(id, fundno, permno, yq, held, alpha)])
  for (m in vm) {
    v <- invert(h, R[[m]]); out[, (paste0("a_", m)) := v$alpha]
    if (m == "ff4") { err <- max(abs(out$alpha - v$alpha)); stopifnot(err < 1e-10); out[, ivar := v$ivar] }
  }
  a <- as.data.table(act %>% filter(yq >= lo, yq < hi, n_holdings >= 10, n_holdings <= 499, shrcd == 10 | shrcd == 11) %>%
         select(fundno, permno, yq, w, w_passive, active_w) %>% collect())
  for (lam in c(.1, .15, .18, .25, .5, 1)) {
    a[, aim := pmax(0, w_passive + active_w / lam)]; a[, aim := aim / sum(aim), by = .(fundno, yq)]
    v <- invert(h, R$ff4, a[, .(fundno, permno, yq, w = aim)])
    out[, (sprintf("a_gp%03d", round(100 * lam))) := v$alpha]
  }
  out <- merge(out, prior, by = c("fundno","yq"), all.x = TRUE); out[is.na(prior_ok), prior_ok := FALSE]
  out <- merge(out, anchors, by = c("fundno","permno"), all.x = TRUE)
  out <- merge(out, sq[, .(permno, yq, logme, rec4)], by = c("permno","yq"), all.x = TRUE)
  out[, primacy_ok := is.finite(first4) & is.finite(rec4) & is.finite(logme) & yq >= first_ever + 4L]
  out[, id := NULL]; arrow::write_parquet(arrow::Table$create(out), target)
  say("Variant block ", lo, ": ", nrow(out), " rows, FF4 reproduction error ", err)
  rm(h, a, v, out); gc(verbose = FALSE)
}
say("VARIANT BUILD COMPLETE")
