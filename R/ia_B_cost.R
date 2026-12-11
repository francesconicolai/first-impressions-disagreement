# =============================================================================
#  ia_B_cost.R -- INTERNET APPENDIX tab:cost and tab:cost_domain: returns to
#  the portfolio tilts implied by the estimated history loadings.
#
#  One construction (a9_cost.R): delta_w = b sd(alpha) z(anchor) / ivar, winsorized
#  at 0.5/99.5, demeaned within fund-quarter, >= 10 anchored positions; funds
#  equal-weighted into a quarterly series; four-factor and window-factor alphas;
#  a size- and volatility-matched donor anchor over the same calendar window;
#  Newey-West (4) t-statistics; 8-quarter moving-block bootstrap (2,000 draws).
#  Each column reproduces its source run, including its random-number sequence
#  (set.seed(510), then the donor draws and bootstraps in the source order):
#
#  tab:cost
#   (1) Fund first-impression anchor, baseline (held + eligible zeros) and
#       Table 3 (resp. positive-position Table 3) first-impression coefficient,
#       estimated here; sd(alpha) from the held rows of the predetermined primacy
#       sample; logme screen; donors exclude the own stock; actual and donor tilts
#       on identical positions.
#   (3) Spell-entry anchor, positive positions: the original a9_cost.R (b = 0.015).
#       scripts/s4_tilt_by_coverage.R (positive positions, b = 0.010, fund
#       first-impression anchor) by analyst-coverage and size tercile at the
#       belief date.
#
#  Output: output/tables/ta9_cost.tex (tab:cost), ta9_cost_domain.tex (tab:cost_domain)
# =============================================================================
Sys.setenv(MF_UNIVERSE = "A")
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_b_helpers.R")
setDTthreads(2)
stopifnot(UNIVERSE == "A")

## ---- universe readers ------------------------------------------------------------
ap_read <- function(univ, cols) {
  if (univ == "A") return(read_panel("alpha_panel", cols))
  x <- .read(BUILD_DIR, "alpha_panel", setdiff(cols, "held")); x[, held := TRUE]; x[] }

## ---- the Table 3 first-impression coefficient in each universe -------------------
primacy_b <- function(univ) {
  r4 <- build_r4f()
  ap <- ap_read(univ, c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
  ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
  ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
  ap <- add_first_impression(ap, r4); ap <- ap[!is.na(first4) & !is.na(rec4) & yq >= first_ever + 4L]
  std_alpha(ap); ap[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  ap[, z_first4 := zscore(first4), by = yq]; ap[, z_rec := zscore(rec4), by = yq]
  m <- feols(z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq, ap, cluster = ~ permno + yq)
  cat(sprintf("[%s] primacy coefficient %.17g (N %s)\n", univ, coef(m)[["z_first4"]], big(nobs(m))))
  coef(m)[["z_first4"]]
}
B_A <- primacy_b("A"); gc(verbose = FALSE)
B_H <- primacy_b("HELD"); gc(verbose = FALSE)

## ---- stock grid, donor pool, factors (a9_cost.R) ----------------------------------
sq <- read_panel("stock_qret", c("permno", "yq", "qret", "logme"))[!is.na(qret)]
sq[, lgr := log1p(pmin(pmax(qret, -0.8), 3.0))]
rng  <- sq[, .(lo = min(yq), hi = max(yq)), by = permno]
grid <- rng[, .(yq = seq(lo, hi)), by = permno]
grid <- merge(grid, sq[, .(permno, yq, lgr)], by = c("permno", "yq"), all.x = TRUE)
grid[is.na(lgr), lgr := 0]; setorder(grid, permno, yq)
grid[, cum := cumsum(lgr), by = permno]
grid[, `:=`(r4f = shift(cum, 3L, type = "lead") - shift(cum, 1L),
            r8f = (shift(cum, 7L, type = "lead") - shift(cum, 1L)) / 2,
            r4b = cum - shift(cum, 4L),
            mom_4 = cum - shift(cum, 4L),
            ret_5_12 = shift(cum, 4L) - shift(cum, 12L),
            ret_13_20 = shift(cum, 12L) - shift(cum, 20L)), by = permno]
rv <- read_panel("stock_rvol", c("permno", "yq", "rvol_trail"))
pool <- merge(grid[, .(permno, yq, r4f)], sq[, .(permno, yq, logme)], by = c("permno", "yq"))
pool <- merge(pool, rv, by = c("permno", "yq"), all.x = TRUE)
pool <- pool[is.finite(logme) & is.finite(rvol_trail)]
pool[, `:=`(size_q = pmin(pmax(ceiling(frank(logme, ties.method = "first") / .N * 5), 1L), 5L),
            vol_q  = pmin(pmax(ceiling(frank(rvol_trail, ties.method = "first") / .N * 5), 1L), 5L)), by = yq]
pool[, bucket := paste0(yq, "_", size_q, "_", vol_q)]
PL <- pool[is.finite(r4f), .(bucket, permno, v = r4f)]
PSPLIT <- split(seq_len(nrow(PL)), PL$bucket)

# strict = TRUE: a redraw is taken from the other stocks of the bucket (run_cost.R);
# strict = FALSE: the original single redraw from the whole bucket (a9_cost.R, s4)
draw_donor <- function(req, strict) {
  res <- rep(NA_real_, nrow(req)); dperm <- rep(NA_integer_, nrow(req))
  rq <- split(seq_len(nrow(req)), req$bucket)
  for (b in names(rq)) {
    rows <- PSPLIT[[b]]
    if (is.null(rows)) next
    take <- rows[sample.int(length(rows), length(rq[[b]]), replace = TRUE)]
    res[rq[[b]]] <- PL$v[take]; dperm[rq[[b]]] <- PL$permno[take]
  }
  hit <- which(!is.na(dperm) & dperm == req$own)
  for (i in hit) {
    rows <- PSPLIT[[req$bucket[i]]]
    if (strict) {
      rows <- rows[PL$permno[rows] != req$own[i]]
      if (length(rows)) { j <- rows[sample.int(length(rows), 1L)]; res[i] <- PL$v[j] } else res[i] <- NA_real_
    } else if (length(rows) > 1L) { j <- rows[sample.int(length(rows), 1L)]; res[i] <- PL$v[j] }
  }
  res
}
nw_mean <- function(s, L = 4) {
  u <- s - mean(s); n <- length(s); v <- sum(u^2) / n
  for (l in 1:L) { w <- 1 - l / (L + 1); v <- v + 2 * w * sum(u[(l + 1):n] * u[1:(n - l)]) / n }
  mean(s) / sqrt(v / n)
}
block_ci <- function(s, B = 2000, len = 8) {
  n <- length(s); starts <- seq_len(n - len + 1L)
  ms <- replicate(B, { idx <- unlist(lapply(sample(starts, ceiling(n / len), TRUE),
                                            function(st) st:(st + len - 1L)))[1:n]
                       4e4 * mean(s[idx]) })
  quantile(ms, c(.025, .975))
}
ffq <- ff_quarterly()
wfac <- function(v) {
  x <- merge(grid[, c("permno", "yq", v), with = FALSE],
             sq[, .(permno, yq = yq - 1L, fwd1 = qret)], by = c("permno", "yq"))
  x <- x[is.finite(get(v)) & is.finite(fwd1)]
  x[, N := .N, by = yq]; x <- x[N >= 100]
  x[, dec := pmin(pmax(ceiling(frank(get(v), ties.method = "first") / .N * 10), 1L), 10L), by = yq]
  x[, .(f = mean(fwd1[dec == 10]) - mean(fwd1[dec == 1])), by = yq]
}
FW <- Reduce(function(a, b) merge(a, b, by = "yq"),
             list(setnames(wfac("mom_4"), "f", "f_mom"),
                  setnames(wfac("ret_5_12"), "f", "f_512"),
                  setnames(wfac("ret_13_20"), "f", "f_1320")))

tilt_series <- function(d, anchor_col, keep_col, SD_A) {
  x <- d[, .(fundno, yq, permno, a = get(anchor_col), ivar_f, fwd1, keep = get(keep_col))]
  x <- x[keep == TRUE & is.finite(a) & is.finite(fwd1)]
  x[, z := zscore(a), by = yq]
  x[, dw := SD_A * z / ivar_f]
  qs2 <- quantile(x$dw, c(.005, .995), na.rm = TRUE)
  x[, dw := pmin(pmax(dw, qs2[1]), qs2[2])]
  x[, dw := dw - mean(dw), by = .(fundno, yq)]
  x[, n := .N, by = .(fundno, yq)]; x <- x[n >= 10]
  fq <- x[, .(rb = sum(dw * fwd1), gross = sum(abs(dw))), by = .(fundno, yq)]
  fq[, .(B = mean(rb), gross = mean(gross), nf = .N), by = yq][order(yq)]
}
assess_tilt <- function(d, anchor, donor, keep, bhat, SD_A) {
  A <- tilt_series(d, anchor, keep, SD_A); D <- tilt_series(d, donor, keep, SD_A)
  M <- merge(A[, .(yq, B, gross, nf)], D[, .(yq, Bd = B)], by = "yq")
  M <- merge(M, ffq[, .(yq = yq - 1L, mktrf, smb, hml, umd)], by = "yq")
  M <- merge(M, FW, by = "yq", all.x = TRUE)
  M <- M[is.finite(B) & is.finite(Bd)]
  setorder(M, yq)
  f1 <- lm(B ~ mktrf + smb + hml + umd, M)
  f2 <- lm(B ~ mktrf + smb + hml + umd + f_mom + f_512 + f_1320, M[is.finite(f_mom + f_512 + f_1320)])
  dd <- M$B - M$Bd
  r <- list(gross = 1e4 * bhat * mean(M$gross),
       raw = 4e4 * bhat * mean(M$B), t_raw = nw_mean(M$B),
       a4 = 4e4 * bhat * coef(f1)[[1]], t_a4 = nw_t(f1)[[1]],
       aw = 4e4 * bhat * coef(f2)[[1]], t_aw = nw_t(f2)[[1]],
       don = 4e4 * bhat * mean(M$Bd), t_don = nw_mean(M$Bd),
       dif = 4e4 * bhat * mean(dd), t_dif = nw_mean(dd),
       ci = unname(block_ci(dd * bhat)), nf = as.integer(round(mean(M$nf))), nq = nrow(M))
  cat(sprintf("  tilt %s: gross %.1f%% | raw %+.2f (t %.2f) | dif %+.2f (t %.2f) CI [%+.2f, %+.2f] | nf %d nq %d\n",
              anchor, r$gross / 100, r$raw, r$t_raw, r$dif, r$t_dif, r$ci[1], r$ci[2], r$nf, r$nq))
  r
}

## ---- (1)-(2) fund first-impression anchor: run_cost.R, universes A and HELD ----
spst <- unique(read_panel("holdings_panel", c("spell_id", "spell_start_yq")))
fund_first <- function(univ, bfirst) {
  set.seed(510)
  ap <- ap_read(univ, c("fundno", "yq", "permno", "alpha", "ivar", "n_holdings", "spell_id", "held"))
  ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq"))
  ap <- ap[is.finite(logme) & n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(alpha) & is.finite(ivar)]
  d <- add_first_impression(ap, grid[, .(permno, yq, r4f, r8f, r4b)])
  scale_rows <- d$held & is.finite(d$first4) & is.finite(d$rec4) & d$yq >= d$first_ever + 4L
  scale_rows[is.na(scale_rows)] <- FALSE
  qs <- quantile(d$alpha[scale_rows], c(.005, .995), na.rm = TRUE)
  SD_A <- sd(pmin(pmax(d$alpha[scale_rows], qs[1]), qs[2]))
  cat(sprintf("[%s] alpha scale rows %s, monthly SD %.6g\n", univ, big(sum(scale_rows)), SD_A))
  rm(ap, scale_rows); gc(verbose = FALSE)
  d <- merge(d, spst, by = "spell_id", all.x = TRUE)
  d <- merge(d, grid[, .(permno, spell_start_yq = yq, purch4 = r4f)], by = c("permno", "spell_start_yq"), all.x = TRUE)
  d <- merge(d, sq[, .(permno, yq = yq - 1L, fwd1 = qret)], by = c("permno", "yq"), all.x = TRUE)
  d[, ivar_f := pmin(pmax(ivar, 1e-4), 0.25)]
  d[, seasoned_first := yq >= first_ever + 4L]
  d[, seasoned_purch := yq >= spell_start_yq + 4L]
  d <- merge(d, pool[, .(permno, first_ever = yq, bkt_first = bucket)], by = c("permno", "first_ever"), all.x = TRUE)
  d <- merge(d, pool[, .(permno, spell_start_yq = yq, bkt_purch = bucket)], by = c("permno", "spell_start_yq"), all.x = TRUE)
  iF <- d[, which(is.finite(first4) & seasoned_first & !is.na(bkt_first))]
  d[iF, donor_first := draw_donor(data.table(bucket = bkt_first, own = permno), strict = TRUE)]
  iP <- d[, which(is.finite(purch4) & seasoned_purch & !is.na(bkt_purch))]
  d[iP, donor_purch := draw_donor(data.table(bucket = bkt_purch, own = permno), strict = TRUE)]  # keeps the RNG sequence
  d[, matched_first := seasoned_first & is.finite(first4) & is.finite(donor_first) & is.finite(fwd1)]
  assess_tilt(d, "first4", "donor_first", "matched_first", bfirst, SD_A)
}
FA <- fund_first("A", B_A); gc(verbose = FALSE)
FH <- fund_first("HELD", B_H); gc(verbose = FALSE)

## ---- (3) spell-entry anchor, positive positions: the original a9_cost.R --------
set.seed(510)
ap <- read_panel("alpha_panel", c("fundno", "yq", "permno", "alpha", "ivar", "n_holdings", "spell_id", "held"))
ap <- ap[held == TRUE & n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(alpha) & is.finite(ivar)]
qs <- quantile(ap$alpha, c(.005, .995), na.rm = TRUE)
SD_O <- ap[, sd(pmin(pmax(alpha, qs[1]), qs[2]))]
d <- add_first_impression(ap, grid[, .(permno, yq, r4f, r8f, r4b)]); rm(ap); gc(verbose = FALSE)
d <- merge(d, spst, by = "spell_id", all.x = TRUE)
d <- merge(d, grid[, .(permno, spell_start_yq = yq, purch4 = r4f)], by = c("permno", "spell_start_yq"), all.x = TRUE)
d <- merge(d, sq[, .(permno, yq = yq - 1L, fwd1 = qret)], by = c("permno", "yq"), all.x = TRUE)
d[, ivar_f := pmin(pmax(ivar, 1e-4), 0.25)]
d[, seasoned_first := yq >= first_ever + 4L]
d[, seasoned_purch := yq >= spell_start_yq + 4L]
d <- merge(d, pool[, .(permno, first_ever = yq, bkt_first = bucket)], by = c("permno", "first_ever"), all.x = TRUE)
d <- merge(d, pool[, .(permno, spell_start_yq = yq, bkt_purch = bucket)], by = c("permno", "spell_start_yq"), all.x = TRUE)
iF <- d[, which(is.finite(first4) & seasoned_first & !is.na(bkt_first))]
d[iF, donor_first := draw_donor(data.table(bucket = bkt_first, own = permno), strict = FALSE)]
iP <- d[, which(is.finite(purch4) & seasoned_purch & !is.na(bkt_purch))]
d[iP, donor_purch := draw_donor(data.table(bucket = bkt_purch, own = permno), strict = FALSE)]
invisible(assess_tilt(d, "first4", "donor_first", "seasoned_first", 0.010, SD_O))   # original column, keeps the RNG sequence
PU <- assess_tilt(d, "purch4", "donor_purch", "seasoned_purch", 0.015, SD_O)
rm(d); gc(verbose = FALSE)

## ---- tab:cost_domain: s4_tilt_by_coverage.R ---------------------------------------
set.seed(510)
ap <- read_panel("alpha_panel", c("fundno", "yq", "permno", "alpha", "ivar", "n_holdings", "held"))
ap <- ap[held == TRUE & n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(alpha) & is.finite(ivar)]
qs <- quantile(ap$alpha, c(.005, .995), na.rm = TRUE); SD_S <- ap[, sd(pmin(pmax(alpha, qs[1]), qs[2]))]
d <- add_first_impression(ap, grid[, .(permno, yq, r4f, r8f, r4b)]); rm(ap); gc(verbose = FALSE)
d <- merge(d, sq[, .(permno, yq = yq - 1L, fwd1 = qret)], by = c("permno", "yq"), all.x = TRUE)
d[, ivar_f := pmin(pmax(ivar, 1e-4), 0.25)]; d[, seasoned_first := yq >= first_ever + 4L]
d <- merge(d, pool[, .(permno, first_ever = yq, bkt_first = bucket)], by = c("permno", "first_ever"), all.x = TRUE)
iF <- d[, which(is.finite(first4) & seasoned_first & !is.na(bkt_first))]
d[iF, donor_first := draw_donor(data.table(bucket = bkt_first, own = permno), strict = FALSE)]
cov <- read_panel("ibes_coverage", c("permno", "yq", "numest"))
d <- merge(d, cov, by = c("permno", "yq"), all.x = TRUE); d[is.na(numest), numest := 0]
d <- merge(d, sq[, .(permno, yq, logme)], by = c("permno", "yq"), all.x = TRUE)
terc <- function(x) { q <- quantile(x, c(1/3, 2/3), na.rm = TRUE); fifelse(x <= q[1], 1L, fifelse(x <= q[2], 2L, 3L)) }
d[, `:=`(cov_t = terc(numest), sz_t = terc(logme)), by = yq]
S <- d[seasoned_first == TRUE]; rm(d); gc(verbose = FALSE)
S[, all_ := TRUE]
dom <- function(x) { r <- assess_tilt(x, "first4", "donor_first", "all_", 0.010, SD_S); r }
DOM <- list("All positions" = dom(S), "Low analyst coverage" = dom(S[cov_t == 1]),
            "Middle coverage" = dom(S[cov_t == 2]), "High coverage" = dom(S[cov_t == 3]),
            "Small stocks" = dom(S[sz_t == 1]), "Large stocks" = dom(S[sz_t == 3]),
            "Low coverage and small" = dom(S[cov_t == 1 & sz_t == 1]))

## ---- tables ---------------------------------------------------------------------------
sgn <- function(x) { s <- fmt_num(x, 1); if (startsWith(s, "-") || s == "0.0") s else paste0("+", s) }
vcell <- function(v, t) paste0(sgn(v), stars(t))
ci_cell <- function(ci) sprintf("[%s, %s]", sgn(ci[1]), sgn(ci[2]))
C3 <- list(FA, FH, PU)
r2 <- function(lab, k, tk) c(row_of(lab, sapply(C3, function(r) vcell(r[[k]], r[[tk]]))),
                             row_of("", sapply(C3, function(r) t_cell(r[[tk]], 1))))
lines <- c("\\begin{tabular}{lccc}", "\\toprule",
  " & \\multicolumn{2}{c}{Fund first-impression anchor} & Spell-entry anchor \\\\",
  "\\cmidrule(lr){2-3}", " & Baseline & Positive positions & Positive positions \\\\", "\\midrule",
  row_of("Implied gross tilt (\\% of weight)", sapply(C3, function(r) fmt_num(r$gross / 100, 1))),
  r2("Raw return (bp/yr)", "raw", "t_raw"),
  r2("Four-factor alpha (bp/yr)", "a4", "t_a4"),
  r2("$+$ window-factor alpha (bp/yr)", "aw", "t_aw"),
  r2("Matched donor-anchor tilt (bp/yr)", "don", "t_don"),
  r2("Actual minus matched donor (bp/yr)", "dif", "t_dif"),
  row_of("Bootstrap 95\\% CI of the difference", sapply(C3, function(r) ci_cell(r$ci))),
  row_of("Funds per quarter", sapply(C3, function(r) big(r$nf))),
  row_of("Quarters", sapply(C3, function(r) as.character(r$nq))),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:cost", lines, "ta9_cost.tex")

body <- unlist(lapply(names(DOM), function(nm) { r <- DOM[[nm]]; c(
  row_of(nm, c(fmt_num(r$gross / 100, 1), vcell(r$raw, r$t_raw), vcell(r$a4, r$t_a4),
               vcell(r$dif, r$t_dif), ci_cell(r$ci))),
  row_of("", c("", t_cell(r$t_raw, 1), t_cell(r$t_a4, 1), t_cell(r$t_dif, 1), ""))) }))
lines <- c("\\begin{tabular}{lccccc}", "\\toprule",
  "& Gross tilt (\\% of weight) & Raw return (bp/yr) & Four-factor alpha (bp/yr) & Actual minus matched donor (bp/yr) & Bootstrap 95\\% CI \\\\",
  "\\midrule", body,
  sprintf("Funds per quarter / quarters, all positions & \\multicolumn{5}{c}{%s / %d} \\\\",
          big(DOM[[1]]$nf), DOM[[1]]$nq),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:cost_domain", lines, "ta9_cost_domain.tex")
