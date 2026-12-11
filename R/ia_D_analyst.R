# =============================================================================
#  ia_D_analyst.R -- INTERNET APPENDIX tab:analyst_level and tab:analyst_origin:
#  the first impression in analysts' stated beliefs (IBES detail files).
#
#  (unchanged estimation; the fragment writer follows the manuscript layout).
#  Level: an analyst's belief relative to the stock-quarter consensus (FY1 EPS,
#  12-month price target, reversed recommendation) on the four-quarter return
#  beginning in her coverage-initiation quarter; belief dates at least four
#  quarters after initiation; stock x quarter FE (and analyst x quarter FE).
#  Origin: dispersion of the same analysts' beliefs on the dispersion of their
#  first-impression returns (at least three analysts), stock and quarter FE, with
#  size, volatility, idiosyncratic variance, and beta. The same-stock random-
#  printed to the log. Two-way (stock, quarter) clustering.
#  Outputs: output/tables/ta_analyst_level.tex, ta_analyst_origin.tex,
#           ta_analyst_horserace.tex.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); setFixest_nthreads(2)
IB  <- file.path(DATA_ROOT, "ibes")
t0 <- Sys.time(); CL <- ~ permno + yq; NDRAW <- as.integer(Sys.getenv("PLACEBO_DRAWS", "10000")); set.seed(20260922)
say <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(Sys.time() - t0, units = "mins")), sprintf(...), "\n", sep = "")
RES <- list()
rec <- function(tag, m, vars) for (v in vars) if (v %in% names(coef(m)))
  RES[[length(RES) + 1]] <<- data.table(tag = tag, var = v, b = unname(coef(m)[v]), t = unname(tval(m, v)), N = m$nobs,
                                        wr2 = tryCatch(unname(fitstat(m, "wr2")$wr2), error = function(e) NA_real_))
put <- function(tag, var, b, t = NA_real_, N = NA_integer_) RES[[length(RES) + 1]] <<- data.table(tag = tag, var = var, b = b, t = t, N = N, wr2 = NA_real_)
cf <- function(m, v) if (v %in% names(coef(m))) sprintf("%+.4f (t %.1f)", coef(m)[v], tval(m, v)) else "--"
to_yq <- function(d) { d <- as.Date(d); as.integer(format(d, "%Y")) * 4L + (as.integer(format(d, "%m")) - 1L) %/% 3L }
rp <- function(f, cols = NULL) { x <- if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = dplyr::all_of(cols)); setDT(x); x[] }

## ---- links and stock windows ----------------------------------------------------------
L <- rp(file.path(IB, "ibcrsphist.parquet"))[score <= 2, .(ticker, permno, sdate = as.Date(sdate), edate = as.Date(edate), score)]
link <- function(dt, datecol) {           # ticker -> permno valid at the date; best score if several
  x <- merge(dt, L, by = "ticker", allow.cartesian = TRUE)
  x <- x[get(datecol) >= sdate & get(datecol) <= edate]
  setorder(x, score); x <- unique(x, by = names(dt))
  x[, c("sdate", "edate", "score") := NULL]; x[] }
r4 <- build_r4f()                          # permno x quarter: r4f (t..t+3), r4b (t-3..t)
sq <- read_panel("stock_qret", c("permno","yq","logme"))
rv <- read_panel("stock_rvol", c("permno","yq","rvol_trail"))
fb <- read_panel("factor_betas", c("permno","yq","ivar","b_mktrf"))
# the stock's own return history for the random-initiation-date placebo
sqg <- r4[is.finite(r4f), .(permno, yq, r4f)]; setorder(sqg, permno, yq)
pc <- sqg[, .(np = .N), by = permno]; pc[, off := cumsum(shift(np, fill = 0L))]; r4vals <- sqg$r4f

## ---- initiation dates (every horizon of det_epsus) -----------------------------------
SP <- rp(file.path(IB, "analyst_firm_span.parquet"))
SP <- SP[is.finite(analys) & analys > 0, .(ticker, analys = as.integer(analys), first_ann = as.Date(first_ann), n_fcst)]
SP[, q0 := to_yq(first_ann)]
SP <- link(SP, "first_ann")
SP <- merge(SP, r4[, .(permno, q0 = yq, first4 = r4f)], by = c("permno","q0"), all.x = TRUE)
SP <- merge(SP, r4[, .(permno, q0 = yq + 1L, pre4 = r4b)], by = c("permno","q0"), all.x = TRUE)   # r4b at q0-1: quarters q0-4..q0-1
say("analyst-stock pairs with a linked initiation date: %s; with a realized first-impression window: %s; initiation years %d..%d",
    big(nrow(SP)), big(sum(is.finite(SP$first4))), min(SP$q0) %/% 4, max(SP$q0) %/% 4)

## ---- the same-stock random-initiation-date placebo (tab:placebo_entry design) ----------
# projections of the dependent variable prepared once, only the placebo dispersion
# recomputed per draw, in parallel (SIM_THREADS). Draw d of the k-th placebo (EPS k = 0,
# VERIFY_OLD_DRAWS=1 replays those old 1,000 draws through the new kernel and prints them.
source("00_ia_d_helpers.R"); iad_pl_cpp(); NTH <- as.integer(Sys.getenv("SIM_THREADS", max(1L, parallel::detectCores() - 1L)))
PL_CALL <- 0L
placebo <- function(rows, pairs, G, ycol, label) {
  # rows: one row per analyst-stock-quarter in the origin cells, with gid and pid; pairs: pid, permno, ret_true, np, off
  RT <- data.table(gid = rows$gid, rr = 0.0); pair_row <- rows$pid; npair <- nrow(pairs)
  Gn <- nrow(G); zb <- G[[ycol]]; perm <- G$permno; q <- G$yq; qi <- as.integer(factor(q))
  disp_z <- function(rr_pair) {
    set(RT, j = "rr", value = rr_pair[pair_row])
    ag <- RT[, .(S1 = sum(rr), S2 = sum(rr * rr), n = .N), by = gid]
    d <- rep(NA_real_, Gn); d[ag$gid] <- sqrt(pmax((ag$S2 - ag$S1^2 / ag$n) / (ag$n - 1), 0))
    dd <- data.table(q = qi, d = d); dd[, `:=`(mu = mean(d, na.rm = TRUE), s = sd(d, na.rm = TRUE)), by = q]
    (d - dd$mu) / dd$s }
  stat <- function(rr_pair) {                     # the R computation, used to check the kernel
    zd <- disp_z(rr_pair); ok <- is.finite(zd) & is.finite(zb)
    yA <- fixest::demean(zb[ok], list(q[ok])); xA <- fixest::demean(zd[ok], list(q[ok]))
    yD <- fixest::demean(zb[ok], list(perm[ok], q[ok])); xD <- fixest::demean(zd[ok], list(perm[ok], q[ok]))
    c(loadA = sum(yA * xA) / sum(xA^2), loadD = sum(yD * xD) / sum(xD^2)) }
  Tr <- stat(pairs$ret_true)
  okr <- is.finite(disp_z(pairs$ret_true)) & is.finite(zb)
  SPC <- list(A = iad_pl_spec(zb[okr], perm[okr], q[okr], FALSE), D = iad_pl_spec(zb[okr], perm[okr], q[okr], TRUE))
  qid <- qi - 1L
  run <- function(nd, seed, given = NULL) {
    R <- pl_run(r4vals, pairs$off, pairs$np, pairs$ret_true, pair_row - 1L, rows$gid - 1L, Gn, qid, max(qid) + 1L,
                which(okr) - 1L, unname(SPC), nd, seed, NTH, given_values = given)
    stopifnot(R$bad_draws == 0L); R$coef[, c(1, 3), drop = FALSE] }
  KR <- run(NDRAW, 20260922L + PL_CALL); PL_CALL <<- PL_CALL + 1L
  say("PLACEBO %s kernel check against fixest on the actual dates: max difference %.2e", label, max(abs(KR[1, ] - Tr)))
  stopifnot(max(abs(KR[1, ] - Tr)) < 1e-6)
  M <- KR[-1, , drop = FALSE]; dimnames(M) <- list(NULL, c("loadA","loadD"))
  if (nzchar(Sys.getenv("VERIFY_OLD_DRAWS"))) {   # the old R draws (continuing the set.seed(20260922) stream)
    MO <- do.call(rbind, lapply(1:20, function(ch) {
      V <- sapply(1:50, function(j) r4vals[pairs$off + as.integer(ceiling(runif(npair) * pairs$np))])
      if (ch == 1L) { s1 <- stat(V[, 1]); o <- run(50L, 0L, V)[-1, , drop = FALSE]
        say("PLACEBO %s old draw 1: kernel vs R max difference %.2e", label, max(abs(o[1, ] - s1))); stopifnot(max(abs(o[1, ] - s1)) < 1e-6); o }
      else run(50L, 0L, V)[-1, , drop = FALSE] }))
    say("PLACEBO %s OLD DRAWS, NEW CODE (1,000): quarter FE mean %.4f [%.4f, %.4f], share at or above %.3f | stock + quarter FE mean %.4f [%.4f, %.4f], share at or above %.3f",
        label, mean(MO[, 1]), quantile(MO[, 1], .025), quantile(MO[, 1], .975), mean(MO[, 1] >= Tr[1]),
        mean(MO[, 2]), quantile(MO[, 2], .025), quantile(MO[, 2], .975), mean(MO[, 2] >= Tr[2])) }
  for (k in c("loadA","loadD")) { fe <- if (k == "loadA") "yq" else "permno+yq"
    put(paste("PLACEBO", label, fe), "true", unname(Tr[k])); put(paste("PLACEBO", label, fe), "mean", mean(M[, k]))
    put(paste("PLACEBO", label, fe), "q025", unname(quantile(M[, k], .025))); put(paste("PLACEBO", label, fe), "q975", unname(quantile(M[, k], .975)))
    put(paste("PLACEBO", label, fe), "share_ge", mean(M[, k] >= Tr[k]), N = NDRAW) }
  say("PLACEBO %s (%d draws): quarter FE true %.4f, placebo mean %.4f [%.4f, %.4f], share at or above %.3f | stock + quarter FE true %.4f, placebo mean %.4f [%.4f, %.4f], share at or above %.3f",
      label, NDRAW, Tr["loadA"], mean(M[,"loadA"]), quantile(M[,"loadA"], .025), quantile(M[,"loadA"], .975), mean(M[,"loadA"] >= Tr["loadA"]),
      Tr["loadD"], mean(M[,"loadD"]), quantile(M[,"loadD"], .025), quantile(M[,"loadD"], .975), mean(M[,"loadD"] >= Tr["loadD"]))
  invisible(M) }
pair_table <- function(rows, idcols) {
  pairs <- unique(rows[, c(idcols, "permno", "first4"), with = FALSE]); setnames(pairs, "first4", "ret_true")
  pairs <- merge(pairs, pc, by = "permno")      # pairs whose belief-date stock has no return grid drop out here, so pid is assigned afterwards
  pairs[, pid := .I]; pairs }

## ---- EPS FY1 forecasts ------------------------------------------------------------------
F <- rp(file.path(IB, "det_epsus_fy1.parquet"), c("ticker","analys","value","fpedats","anndats","revdats","usfirm"))
if ("usfirm" %in% names(F)) F <- F[is.na(usfirm) | usfirm == 1]
F <- F[is.finite(value) & is.finite(analys) & analys > 0]
F[, `:=`(analys = as.integer(analys), anndats = as.Date(anndats), revdats = as.Date(revdats), fpedats = as.Date(fpedats))]
F[, yq := to_yq(anndats)]
setorder(F, ticker, analys, yq, anndats, revdats)
F <- F[, .SD[.N], by = .(ticker, analys, yq)]                                   # the analyst's latest FY1 forecast in the quarter
md <- F[, .N, by = .(ticker, yq, fpedats)]; setorder(md, ticker, yq, -N); md <- unique(md, by = c("ticker","yq"))
F <- merge(F, md[, .(ticker, yq, fpe_mode = fpedats)], by = c("ticker","yq"))[fpedats == fpe_mode]   # same fiscal period as the modal analyst
F[, `:=`(n_all = .N, mean_all = mean(value)), by = .(ticker, yq)]
F <- F[n_all >= 2]
F[, dev := pmin(pmax((value - mean_all) / pmax(abs(mean_all), 0.01), -5), 5)]
F <- link(F, "anndats")
F <- merge(F, SP[, .(ticker, analys, q0, first4, pre4)], by = c("ticker","analys"))
E <- F[yq >= q0 + 4L & is.finite(first4)]; rm(F); gc()
E[, `:=`(zdev = zscore(dev), zf = zscore(first4), zpre = zscore(pre4)), by = yq]
E[, `:=`(adev = abs(dev), gap = abs(first4 - mean(first4))), by = .(permno, yq)]
E[, `:=`(zadev = zscore(adev), zgap = zscore(gap)), by = yq]
E <- E[is.finite(zdev) & is.finite(zf)]
say("EPS level sample: %s analyst-stock-quarters, %s analysts, %s stocks, %s pairs, beliefs %d..%d",
    big(nrow(E)), big(uniqueN(E$analys)), big(uniqueN(E$permno)), big(uniqueN(E[, .(ticker, analys)])), min(E$yq) %/% 4, max(E$yq) %/% 4)
mE <- list()
mE$e1 <- feols(zdev ~ zf | permno^yq, E, cluster = CL)
mE$e2 <- feols(zdev ~ zf + zpre | permno^yq, E[is.finite(zpre)], cluster = CL)
mE$e3 <- feols(zdev ~ zf | permno^yq + analys^yq, E, cluster = CL)
mE$e4 <- feols(zdev ~ zf | permno^yq, E[yq - q0 <= 12L], cluster = CL)
mE$e5 <- feols(zdev ~ zf | permno^yq, E[yq - q0 > 12L], cluster = CL)
mE$e6 <- feols(zadev ~ zgap | permno^yq, E[is.finite(zadev) & is.finite(zgap)], cluster = CL)     # |deviation from consensus| on |distance of the first impression from the cell mean|
mE$e7 <- feols(zdev ~ zf | permno^yq, E[yq >= 1999L * 4L], cluster = CL)                          # the price-target era
for (k in names(mE)) { rec(paste0("EPS ", k), mE[[k]], c("zf","zpre","zgap")); say("EPS [%s] first impression %s | pre-initiation %s | |gap| %s | N=%s", k, cf(mE[[k]],"zf"), cf(mE[[k]],"zpre"), cf(mE[[k]],"zgap"), big(mE[[k]]$nobs)) }

## ---- origin of analyst disagreement (EPS) ----------------------------------------------
G <- E[, .(n_a = .N, adisp = sd(value) / pmax(abs(mean(value)), 0.01), fidisp = sd(first4), mean_f = mean(value)), by = .(permno, yq)][n_a >= 3]
G[, adisp := pmin(adisp, 5)]
pub <- read_panel("ibes_signals", c("permno","yq","DISP"))
G <- merge(G, pub, by = c("permno","yq"), all.x = TRUE)
G <- merge(G, sq, by = c("permno","yq"), all.x = TRUE); G <- merge(G, rv, by = c("permno","yq"), all.x = TRUE); G <- merge(G, fb, by = c("permno","yq"), all.x = TRUE)
G[, `:=`(z_ad = zscore(adisp), z_fd = zscore(fidisp), z_pub = zscore(DISP), lsz = zscore(logme),
         lrv = zscore(log(pmin(pmax(rvol_trail, 0.02), 3))), livar = zscore(log(ivar)), zbeta = zscore(b_mktrf)), by = yq]
G <- G[is.finite(z_ad) & is.finite(z_fd)]; setorder(G, permno, yq); G[, gid := .I]
Gc <- G[is.finite(lsz) & is.finite(lrv) & is.finite(livar) & is.finite(zbeta)]
say("EPS origin sample: %s stock-quarters (>= 3 analysts with completed windows); with controls %s; with the published DISP %s; analysts per stock-quarter mean %.1f median %d",
    big(nrow(G)), big(nrow(Gc)), big(sum(is.finite(G$z_pub))), mean(G$n_a), as.integer(median(G$n_a)))
mO <- list()
mO$o1 <- feols(z_ad ~ z_fd | yq, G, cluster = CL)
mO$o2 <- feols(z_ad ~ z_fd | permno + yq, G, cluster = CL)
mO$o3 <- feols(z_ad ~ z_fd + lsz + lrv + livar + zbeta | yq, Gc, cluster = CL)
mO$o4 <- feols(z_ad ~ z_fd + lsz + lrv + livar + zbeta | permno + yq, Gc, cluster = CL)
mO$o5 <- feols(z_pub ~ z_fd | yq, G[is.finite(z_pub)], cluster = CL)
mO$o6 <- feols(z_pub ~ z_fd | permno + yq, G[is.finite(z_pub)], cluster = CL)
for (k in names(mO)) { rec(paste0("ORIGIN ", k), mO[[k]], c("z_fd","lsz","lrv","livar","zbeta")); say("ORIGIN [%s] first-impression dispersion %s | within R2 %.4f | N=%s", k, cf(mO[[k]],"z_fd"), fitstat(mO[[k]], "wr2")$wr2, big(mO[[k]]$nobs)) }
prs <- pair_table(E, c("ticker","analys"))
rows <- merge(E[, .(ticker, analys, permno, yq)], prs[, .(ticker, analys, permno, pid)], by = c("ticker","analys","permno"))
rows <- merge(rows, G[, .(permno, yq, gid)], by = c("permno","yq"))
placebo(rows, prs, G, "z_ad", "EPS")
rm(E, rows); gc()

## ---- price targets (12-month, 1999 onward) ---------------------------------------------
PT <- rp(file.path(IB, "ptgdet.parquet"), c("ticker","amaskcd","horizon","value","curr","anndats","usfirm"))
if ("usfirm" %in% names(PT)) PT <- PT[is.na(usfirm) | usfirm == 1]
PT <- PT[is.finite(value) & value > 0 & is.finite(amaskcd) & (is.na(horizon) | horizon == 12) & (is.na(curr) | curr == "USD")]
PT[, `:=`(amaskcd = as.integer(amaskcd), anndats = as.Date(anndats))]; PT[, yq := to_yq(anndats)]
chk <- unique(PT[, .(ticker, analys = amaskcd)]); chk[, in_span := paste(ticker, analys) %in% paste(SP$ticker, SP$analys)]
say("price-target analyst codes matching an EPS-span code on the same ticker: %.1f%% of %s pairs", 100 * mean(chk$in_span), big(nrow(chk)))
setorder(PT, ticker, amaskcd, yq, anndats); PT <- PT[, .SD[.N], by = .(ticker, amaskcd, yq)]
PT[, `:=`(n_all = .N, mean_pt = mean(value)), by = .(ticker, yq)]; PT <- PT[n_all >= 2]
PT[, ldev := pmin(pmax(log(value / mean_pt), -1), 1)]
PT <- link(PT, "anndats")
PT <- merge(PT, SP[, .(ticker, amaskcd = analys, q0, first4, pre4)], by = c("ticker","amaskcd"))   # EPS-span initiation (every horizon, from 1976)
P <- PT[yq >= q0 + 4L & is.finite(first4)]; rm(PT); gc()
P[, `:=`(zdev = zscore(ldev), zf = zscore(first4), zpre = zscore(pre4)), by = yq]
P[, `:=`(adev = abs(ldev), gap = abs(first4 - mean(first4))), by = .(permno, yq)]
P[, `:=`(zadev = zscore(adev), zgap = zscore(gap)), by = yq]
P <- P[is.finite(zdev) & is.finite(zf)]
say("PT level sample (EPS-span initiation): %s analyst-stock-quarters, %s analysts, %s stocks, beliefs %d..%d", big(nrow(P)), big(uniqueN(P$amaskcd)), big(uniqueN(P$permno)), min(P$yq) %/% 4, max(P$yq) %/% 4)
mP <- list()
mP$p1 <- feols(zdev ~ zf | permno^yq, P, cluster = CL)
mP$p2 <- feols(zdev ~ zf + zpre | permno^yq, P[is.finite(zpre)], cluster = CL)
mP$p3 <- feols(zdev ~ zf | permno^yq + amaskcd^yq, P, cluster = CL)
mP$p4 <- feols(zadev ~ zgap | permno^yq, P[is.finite(zadev) & is.finite(zgap)], cluster = CL)
mP$p5 <- feols(zdev ~ zf | permno^yq, P[yq - q0 <= 12L], cluster = CL)
mP$p6 <- feols(zdev ~ zf | permno^yq, P[yq - q0 > 12L], cluster = CL)
for (k in names(mP)) { rec(paste0("PT ", k), mP[[k]], c("zf","zpre","zgap")); say("PT [%s] first impression %s | pre-initiation %s | |gap| %s | N=%s", k, cf(mP[[k]],"zf"), cf(mP[[k]],"zpre"), cf(mP[[k]],"zgap"), big(mP[[k]]$nobs)) }
GP <- P[, .(n_a = .N, pdisp = sd(log(value)), fidisp = sd(first4)), by = .(permno, yq)][n_a >= 3]
GP <- merge(GP, sq, by = c("permno","yq"), all.x = TRUE); GP <- merge(GP, rv, by = c("permno","yq"), all.x = TRUE); GP <- merge(GP, fb, by = c("permno","yq"), all.x = TRUE)
GP[, `:=`(z_pd = zscore(pdisp), z_fd = zscore(fidisp), lsz = zscore(logme), lrv = zscore(log(pmin(pmax(rvol_trail, 0.02), 3))), livar = zscore(log(ivar)), zbeta = zscore(b_mktrf)), by = yq]
GP <- GP[is.finite(z_pd) & is.finite(z_fd)]; setorder(GP, permno, yq); GP[, gid := .I]
GPc <- GP[is.finite(lsz) & is.finite(lrv) & is.finite(livar) & is.finite(zbeta)]
say("PT origin sample: %s stock-quarters; with controls %s; analysts per stock-quarter mean %.1f", big(nrow(GP)), big(nrow(GPc)), mean(GP$n_a))
mO$p1 <- feols(z_pd ~ z_fd | yq, GP, cluster = CL); mO$p2 <- feols(z_pd ~ z_fd | permno + yq, GP, cluster = CL)
mO$p3 <- feols(z_pd ~ z_fd + lsz + lrv + livar + zbeta | yq, GPc, cluster = CL); mO$p4 <- feols(z_pd ~ z_fd + lsz + lrv + livar + zbeta | permno + yq, GPc, cluster = CL)
for (k in c("p1","p2","p3","p4")) { rec(paste0("ORIGIN PT ", k), mO[[k]], c("z_fd","lsz","lrv","livar","zbeta")); say("ORIGIN PT [%s] first-impression dispersion %s | within R2 %.4f | N=%s", k, cf(mO[[k]],"z_fd"), fitstat(mO[[k]], "wr2")$wr2, big(mO[[k]]$nobs)) }
prs <- pair_table(P, c("ticker","amaskcd"))
rows <- merge(P[, .(ticker, amaskcd, permno, yq)], prs[, .(ticker, amaskcd, permno, pid)], by = c("ticker","amaskcd","permno"))
rows <- merge(rows, GP[, .(permno, yq, gid)], by = c("permno","yq"))
placebo(rows, prs, GP, "z_pd", "PT")

## ---- price-target horse race and cross-fitted analyst sensitivity (tab:analyst_horserace) ----
isig <- read_panel("ibes_signals", c("permno","yq","PTIR","FEPS","DISP"))
SP_hr <- merge(SP[, .(ticker, amaskcd = analys, permno, q0, first4)],
               r4[, .(permno, q0 = yq - 1L, first4_y1 = r4f)], by = c("permno","q0"), all.x = TRUE)
SP_hr <- merge(SP_hr, isig[, .(permno, q0 = yq, fep_init = FEPS)], by = c("permno","q0"), all.x = TRUE)
P_hr <- merge(P[, .(ticker, amaskcd, permno, yq, value, ldev, zdev, zf)],
              SP_hr[, .(ticker, amaskcd, q0, first4, first4_y1, fep_init)], by = c("ticker","amaskcd"))
P_hr <- P_hr[yq >= q0 + 5L & is.finite(first4) & is.finite(first4_y1)]
G_hr <- P_hr[, .(n_a = .N, pdisp = sd(log(value)), fidisp = sd(first4), fidisp_y1 = sd(first4_y1),
                 fep_disp = if (sum(is.finite(fep_init)) >= 2) sd(fep_init, na.rm = TRUE) else NA_real_),
             by = .(permno, yq)][n_a >= 3]
G_hr <- merge(G_hr, isig[, .(permno, yq, eps_disp = DISP)], by = c("permno","yq"), all.x = TRUE)
G_hr <- merge(G_hr, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
need_hr <- c("pdisp","fidisp","fidisp_y1","fep_disp","eps_disp","rec4")
G_hr <- G_hr[Reduce(`&`, lapply(G_hr[, ..need_hr], is.finite))]
for (v in c("pdisp","fidisp","fidisp_y1","fep_disp","eps_disp")) G_hr[, paste0("z_", v) := zscore(get(v)), by = yq]
G_hr[, labs_rec := zscore(abs(rec4)), by = yq]
G_hr <- G_hr[is.finite(z_pdisp) & is.finite(z_fidisp) & is.finite(z_fidisp_y1) & is.finite(z_fep_disp) & is.finite(z_eps_disp) & is.finite(labs_rec)]
mHR <- list(
  h1 = feols(z_pdisp ~ z_fidisp | yq, G_hr, cluster = CL),
  h2 = feols(z_pdisp ~ z_fidisp + z_fep_disp | yq, G_hr, cluster = CL),
  h3 = feols(z_pdisp ~ z_fidisp + z_eps_disp | yq, G_hr, cluster = CL),
  h4 = feols(z_pdisp ~ z_fidisp + z_fep_disp + z_eps_disp + labs_rec | yq, G_hr, cluster = CL),
  h5 = feols(z_pdisp ~ z_fidisp_y1 + z_fep_disp + z_eps_disp + labs_rec | yq, G_hr, cluster = CL),
  h6 = feols(z_pdisp ~ z_fidisp + z_fep_disp + z_eps_disp + labs_rec | permno + yq, G_hr, cluster = CL))

# Cross-fitted analyst sensitivity theta_a (odd vs even stocks, >= 20 obs & >= 5 stocks per half)
P[, `:=`(n_cell = .N, half = permno %% 2L), by = .(permno, yq)]
wa <- P[n_cell >= 2]
wa[, `:=`(ad = zdev - mean(zdev), fd = zf - mean(zf)), by = .(permno, yq)]
ea <- wa[, { vx <- sum(fd^2); if (.N >= 20 && uniqueN(permno) >= 5 && vx > 0) list(th = sum(ad * fd) / vx) }, by = .(amaskcd, half)]
ba <- dcast(ea, amaskcd ~ half, value.var = "th"); setnames(ba, c("amaskcd","t0","t1")); ba <- ba[is.finite(t0) & is.finite(t1)]
xa <- merge(wa, ea[, .(amaskcd, half = 1L - half, th_x = th)], by = c("amaskcd","half"))
qba <- quantile(ea$th, 0:5 / 5); xa[, qx := cut(th_x, qba, include.lowest = TRUE, labels = FALSE)]
mAQ <- lapply(1:5, function(k) feols(ad ~ fd, xa[qx == k], cluster = ~ amaskcd + permno))
# Also check orthogonality with recency sensitivity phi_a
Pa_r <- merge(P[, .(amaskcd, permno, yq, half, ldev, zdev, zf)], isig[is.finite(PTIR) & PTIR > -0.95, .(permno, yq, PTIR)], by = c("permno","yq"))
Pa_r <- merge(Pa_r, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"))
Pa_r <- Pa_r[is.finite(rec4)]
Pa_r[, `:=`(zptir = zscore(pmin(pmax(log1p(PTIR) + ldev, -1), 2)), zr = zscore(rec4)), by = yq]
dm_a <- fixest::demean(as.matrix(Pa_r[, .(zptir, zr)]), list(Pa_r$permno, Pa_r$yq))
Pa_r[, `:=`(asq = dm_a[, 1], rsq = dm_a[, 2])]
ear <- Pa_r[, { vx <- sum(rsq^2); if (.N >= 20 && uniqueN(permno) >= 5 && vx > 0) list(phi = sum(asq * rsq) / vx) }, by = .(amaskcd, half)]
bar <- dcast(ear, amaskcd ~ half, value.var = "phi"); setnames(bar, c("amaskcd","r0","r1")); bar <- bar[is.finite(r0) & is.finite(r1)]
ba_both <- merge(ba[, .(amaskcd, th = 0.5 * (t0 + t1))], bar[, .(amaskcd, ph = 0.5 * (r0 + r1))], by = "amaskcd")
corr_a_pr <- cor(ba_both$th, ba_both$ph)
say("Analyst theta_a: N=%d, split-half corr=%.3f, corr(theta_a, phi_a)=%.3f | Q1..Q5: %s",
    nrow(ba), cor(ba$t0, ba$t1), corr_a_pr, paste(sprintf("%+.3f", sapply(mAQ, function(m) coef(m)["fd"])), collapse = " "))
P2a <- merge(P, ea[, .(amaskcd, half = 1L - half, th_x = th)], by = c("amaskcd","half"), all.x = TRUE)
P2a[, p := th_x * zf]
Ga <- P2a[, if (sum(is.finite(p)) >= 3) list(pdisp = sd(log(value)), fidisp = sd(first4), ad = sd(p, na.rm = TRUE), th_sd = sd(th_x, na.rm = TRUE), nm = .N), by = .(permno, yq)][nm >= 3]
Ga[, `:=`(z_pd = zscore(pdisp), z_fd = zscore(fidisp), z_ad = zscore(ad), z_th = zscore(th_sd)), by = yq]
Ga <- Ga[is.finite(z_pd) & is.finite(z_fd) & is.finite(z_ad) & is.finite(z_th)]
mAD <- list(
  q_fd = feols(z_pd ~ z_fd | yq, Ga, cluster = CL),
  q_th = feols(z_pd ~ z_th | yq, Ga, cluster = CL),
  q_ad = feols(z_pd ~ z_ad | yq, Ga, cluster = CL),
  s_fd = feols(z_pd ~ z_fd | permno + yq, Ga, cluster = CL),
  s_th = feols(z_pd ~ z_th | permno + yq, Ga, cluster = CL),
  s_ad = feols(z_pd ~ z_ad | permno + yq, Ga, cluster = CL))
rm(P, P_hr, P2a, Pa_r, wa, xa, rows); gc()

## ---- recommendations (1993 onward) ------------------------------------------------------
RC <- rp(file.path(IB, "recddet.parquet"), c("ticker","amaskcd","ireccd","anndats","usfirm"))
if ("usfirm" %in% names(RC)) RC <- RC[is.na(usfirm) | usfirm == 1]
RC[, ireccd := suppressWarnings(as.numeric(ireccd))]
RC <- RC[is.finite(ireccd) & is.finite(amaskcd)]; RC[, `:=`(amaskcd = as.integer(amaskcd), anndats = as.Date(anndats))]; RC[, yq := to_yq(anndats)]
setorder(RC, ticker, amaskcd, yq, anndats); RC <- RC[, .SD[.N], by = .(ticker, amaskcd, yq)]
RC[, n_all := .N, by = .(ticker, yq)]; RC <- RC[n_all >= 2]; RC[, recv := 3 - ireccd]
RC <- link(RC, "anndats")
RC <- merge(RC, SP[, .(ticker, amaskcd = analys, q0, first4, pre4)], by = c("ticker","amaskcd"))
R <- RC[yq >= q0 + 4L & is.finite(first4)]; rm(RC); gc()
R[, `:=`(zrec = zscore(recv), zf = zscore(first4), zpre = zscore(pre4)), by = yq]; R <- R[is.finite(zrec) & is.finite(zf)]
say("REC level sample (EPS-span initiation): %s analyst-stock-quarters, %s analysts, %s stocks", big(nrow(R)), big(uniqueN(R$amaskcd)), big(uniqueN(R$permno)))
mR <- list()
mR$r1 <- feols(zrec ~ zf | permno^yq, R, cluster = CL)
mR$r2 <- feols(zrec ~ zf + zpre | permno^yq, R[is.finite(zpre)], cluster = CL)
mR$r3 <- feols(zrec ~ zf | permno^yq + amaskcd^yq, R, cluster = CL)
for (k in names(mR)) { rec(paste0("REC ", k), mR[[k]], c("zf","zpre")); say("REC [%s] first impression %s | pre-initiation %s | N=%s", k, cf(mR[[k]],"zf"), cf(mR[[k]],"zpre"), big(mR[[k]]$nobs)) }

## ---- fragments ------------------------------------------------------------------------------
Rt <- rbindlist(RES)
dir.create(file.path(PKG_ROOT, "output", "v5_iad"), showWarnings = FALSE, recursive = TRUE)
fwrite(Rt[grepl("^PLACEBO", tag)], file.path(PKG_ROOT, "output", "v5_iad", "analyst_placebo.csv"))   # numbers quoted in the caption and text
gb <- function(tg, vv) { r <- Rt[tag == tg & var == vv]; if (!nrow(r)) "" else coef_cell(r$b[1], r$t[1]) }
gt <- function(tg, vv) { r <- Rt[tag == tg & var == vv]; if (!nrow(r)) "" else t_cell(r$t[1], 1) }
n_ <- function(tg) big(Rt[tag == tg]$N[1]); w_ <- function(tg) fmt_num(Rt[tag == tg]$wr2[1])
two <- function(lab, cols, vv) c(sprintf("%s & %s \\\\", lab, paste(sapply(cols, gb, vv = vv), collapse = " & ")),
                                 sprintf(" & %s \\\\", paste(sapply(cols, gt, vv = vv), collapse = " & ")))
cL <- c("EPS e1","EPS e2","EPS e3","PT p1","PT p2","PT p3","REC r1","REC r2","REC r3")
FE2 <- "\\tcell{Stock $\\times$\\\\quarter}"; FE3 <- "\\tcell{Stock $\\times$ quarter,\\\\analyst $\\times$ quarter}"
write_fragment("tab:analyst_level", c("\\begin{tabular}{lccccccccc}", "\\toprule",
  " & \\multicolumn{3}{c}{FY1 EPS forecast} & \\multicolumn{3}{c}{Price target} & \\multicolumn{3}{c}{Recommendation} \\\\",
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
  " & (1) & (2) & (3) & (4) & (5) & (6) & (7) & (8) & (9) \\\\", "\\midrule",
  two("Return in the year after initiation", cL, "zf"), two("Return in the year before initiation", cL, "zpre"), "\\midrule",
  sprintf("Fixed effects & %s \\\\", paste(rep(c(FE2, FE2, FE3), 3), collapse = " & ")),
  sprintf("Observations & %s \\\\", paste(sapply(cL, n_), collapse = " & ")), "\\bottomrule", "\\end{tabular}"), "ta_analyst_level.tex")
cO <- c("ORIGIN o2","ORIGIN o4","ORIGIN PT p2","ORIGIN PT p4")
write_fragment("tab:analyst_origin", c("\\begin{tabular}{lcccc}", "\\toprule",
  " & \\multicolumn{2}{c}{EPS-forecast dispersion} & \\multicolumn{2}{c}{Price-target dispersion} \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  " & (1) & (2) & (3) & (4) \\\\", "\\midrule",
  two("First-impression dispersion", cO, "z_fd"), two("Log size", cO, "lsz"), two("Current volatility", cO, "lrv"),
  two("Log idiosyncratic variance", cO, "livar"), two("Market beta", cO, "zbeta"), "\\midrule",
  "Fixed effects & Stock, quarter & Stock, quarter & Stock, quarter & Stock, quarter \\\\",
  sprintf("Within $R^2$ & %s \\\\", paste(sapply(cO, w_), collapse = " & ")),
  sprintf("Observations & %s \\\\", paste(sapply(cO, n_), collapse = " & ")), "\\bottomrule", "\\end{tabular}"), "ta_analyst_origin.tex")

## ---- tab:analyst_horserace fragment ---------------------------------------------------------
hrc <- function(ms, v) {
  b <- sapply(ms, function(m) { ct <- coeftable(m); if (v %in% rownames(ct)) coef_cell(ct[v, 1], ct[v, 3]) else "" })
  t <- sapply(ms, function(m) { ct <- coeftable(m); if (v %in% rownames(ct)) t_cell(ct[v, 3], 1) else "" })
  c(sprintf("%s & %s \\\\", v, paste(b, collapse = " & ")), sprintf(" & %s \\\\", paste(t, collapse = " & ")))
}
hrow <- function(lab, ms, v) { r <- hrc(ms, v); r[1] <- sub(paste0("^", v), lab, r[1]); r }
qcell <- function(m) c(coef_cell(coef(m)[1], tval(m, 1)), t_cell(tval(m, 1), 1))
ad_row <- function(lab, m_q, m_s) {
  cq <- qcell(m_q); cs <- qcell(m_s)
  c(sprintf("%s & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", lab, cq[1], cs[1]),
    sprintf(" & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", cq[2], cs[2]),
    sprintf("\\quad Within $R^2$ & \\multicolumn{3}{c}{%.4f} & \\multicolumn{3}{c}{%.4f} \\\\",
            fitstat(m_q, "wr2")$wr2, fitstat(m_s, "wr2")$wr2))
}
write_fragment("tab:analyst_horserace", c("\\begin{tabular}{lcccccc}", "\\toprule",
  "\\multicolumn{7}{l}{\\textbf{Panel A: Price-target dispersion horse race}} \\\\",
  " & (1) & (2) & (3) & (4) & (5) & (6) \\\\", "\\midrule",
  hrow("First-impression dispersion", mHR, "z_fidisp"),
  hrow("First-full-year dispersion", mHR, "z_fidisp_y1"),
  hrow("Initiation earnings-yield dispersion", mHR, "z_fep_disp"),
  hrow("Contemporaneous EPS-forecast dispersion", mHR, "z_eps_disp"),
  hrow("$|$Recent return$|$", mHR, "labs_rec"), "\\midrule",
  "Fixed effects & Quarter & Quarter & Quarter & Quarter & Quarter & Stock, quarter \\\\",
  sprintf("Within $R^2$ & %s \\\\", paste(sapply(mHR, function(m) sprintf("%.3f", fitstat(m, "wr2")$wr2)), collapse = " & ")),
  sprintf("Observations & %s \\\\", paste(sapply(mHR, function(m) big(nobs(m))), collapse = " & ")),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{7}{l}{\\textbf{Panel B: Cross-fitted analyst sensitivity ($\\theta_a$) and anchor dispersion}} \\\\",
  " & \\multicolumn{3}{c}{Quarter FE} & \\multicolumn{3}{c}{Stock and quarter FE} \\\\", "\\midrule",
  ad_row("First-impression dispersion alone", mAD$q_fd, mAD$s_fd),
  ad_row("Sensitivity dispersion ($\\operatorname{SD}(\\theta_a)$) alone", mAD$q_th, mAD$s_th),
  ad_row("Anchor dispersion ($\\operatorname{SD}(\\theta_a z(r))$) alone", mAD$q_ad, mAD$s_ad),
  "\\addlinespace",
  sprintf("Held-out quintiles Q1 / Q3 / Q5 & \\multicolumn{6}{c}{%s \\;/\\; %s \\;/\\; %s} \\\\",
          coef_cell(coef(mAQ[[1]])["fd"], tval(mAQ[[1]], "fd")),
          coef_cell(coef(mAQ[[3]])["fd"], tval(mAQ[[3]], "fd")),
          coef_cell(coef(mAQ[[5]])["fd"], tval(mAQ[[5]], "fd"))),
  sprintf("Split-half corr($\\theta_a$) / corr($\\theta_a, \\phi_a$) & \\multicolumn{6}{c}{%.3f \\;/\\; %.3f \\; (%s analysts)} \\\\",
          cor(ba$t0, ba$t1), corr_a_pr, big(nrow(ba))),
  sprintf("Stock-quarter observations & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\", big(nobs(mAD$q_fd)), big(nobs(mAD$s_fd))),
  "\\bottomrule", "\\end{tabular}"), "ta_analyst_horserace.tex")
say("done")
