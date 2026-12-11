# =============================================================================
#  ia_D_entry_disag.R -- INTERNET APPENDIX tab:entry_disag (universe A).
#
#  Belief dispersion and first-impression dispersion among managers whose entry
#  dates they did not choose (arrival-dated or inflow-dated) vs discretionary
#  entrants on identical stock-quarters and manager counts.
#
#  Output: output/tables/ta_entry_disag.tex.
#  Needs:  08_build_disag_extensions.R (for completed_fund_managers_A and
#          table_common_sample_A) and 03_build_fund_flows.R (for fund_flows).
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")
stopifnot(UNIVERSE == "A")
CL <- ~ permno + yq

# ---- Step 1: classify each manager-stock career-first exposure ---------------
et_path <- iad_file("entry_type_A")
if (!file.exists(et_path) || nzchar(Sys.getenv("FORCE_BUILD"))) {
  say("classifying manager-stock entry types (universe A)")
  mfq <- read_mgr("manager_fund_quarter", c("fundno", "yq", "manager", "mgr_start_yq"))
  mfq[, fundno := as.integer(fundno)]
  hold <- read_panel("alpha_panel", c("fundno", "yq", "permno", "n_holdings", "held"))
  hold <- hold[held & n_holdings %between% c(MIN_HOLD, MAX_HOLD), .(fundno = as.integer(fundno), yq, permno)]
  setkey(hold, fundno, permno, yq)
  mh <- merge(hold, unique(mfq[, .(fundno, yq, manager)]), by = c("fundno", "yq"), allow.cartesian = TRUE)
  mh[, q0 := min(yq), by = .(manager, permno)]
  F0 <- mh[yq == q0, .(manager, permno, fundno, q0)]
  rm(mh); gc()
  F0[, prev_held := !is.na(hold[.(F0$fundno, F0$permno, F0$q0 - 1L), which = TRUE, mult = "first"])]
  rep_q <- unique(hold[, .(fundno, yq)]); setkey(rep_q, fundno, yq)
  F0[, prev_rep := !is.na(rep_q[.(F0$fundno, F0$q0 - 1L), which = TRUE, mult = "first"])]
  arr <- mfq[, .(a_ms = suppressWarnings(min(mgr_start_yq, na.rm = TRUE)), a_obs = min(yq)), by = .(fundno, manager)]
  arr[!is.finite(a_ms), a_ms := NA]
  arr[, a := fifelse(is.na(a_ms), a_obs, as.integer(a_ms))]
  F0 <- merge(F0, arr[, .(fundno, manager, a, a_obs)], by = c("fundno", "manager"), all.x = TRUE)
  F0[, inh := prev_held & (a_obs == q0) & (a >= q0 - 1L)]
  fl <- read_deriv("fund_flows")[, .(fundno = as.integer(fundno), q0 = yq, flow)]
  F0 <- merge(F0, fl, by = c("fundno", "q0"), all.x = TRUE)
  ET <- F0[, .(n_f = .N, n_inh = sum(inh), n_pur = sum(!prev_held & prev_rep),
               flow = suppressWarnings(max(flow[!prev_held], na.rm = TRUE)), q0 = first(q0)),
           by = .(manager, permno)]
  ET[!is.finite(flow), flow := NA_real_]
  ET[, type := fifelse(n_inh == n_f, "inherited", fifelse(n_pur == n_f, "purchase", "other"))]
  ET[type == "purchase" & is.finite(flow),
     fl_t := { q <- quantile(flow, c(1/3, 2/3)); fifelse(flow <= q[1], 1L, fifelse(flow <= q[2], 2L, 3L)) }, by = q0]
  iad_write(ET[, .(manager, permno, q0, type, flow, fl_t)], "entry_type_A")
  rm(mfq, hold, rep_q, arr, fl, F0); gc()
} else {
  ET <- iad_read("entry_type_A")
}

# ---- Step 2: matched stock-quarter regressions across NDRAW draws ------------
cm <- iad_read("completed_fund_managers_A",
               c("manager", "permno", "yq", "alpha_static", "ret_mgr"))
D  <- iad_read("table_common_sample_A")
z  <- cm[, .(a = mean(alpha_static), r0 = first(ret_mgr)), by = .(manager, permno, yq)]
z  <- merge(z, D[, .(permno, yq)], by = c("permno", "yq"))
z  <- merge(z, ET, by = c("manager", "permno"), all.x = TRUE)
z[, grp := fifelse(type == "inherited", "ARR",
           fifelse(type == "purchase" & fl_t == 3L, "FLOW",
           fifelse(type == "purchase" & fl_t %in% 1:2, "DISC", NA_character_)))]

ctl <- read_panel("factor_betas", c("permno", "yq", "ivar", "b_mktrf"))
ctl <- merge(D[, .(permno, yq, logme, rvol_trail)], ctl, by = c("permno", "yq"), all.x = TRUE)
ctl[, `:=`(c_size = zscore(logme),
           c_vol  = zscore(log(pmin(pmax(rvol_trail, 0.02), 3))),
           c_ivar = zscore(log(pmin(pmax(ivar, 1e-4), 0.25))),
           c_beta = zscore(pmax(pmin(b_mktrf, 4), -4))), by = yq]
CTRL <- "c_size + c_vol + c_ivar + c_beta"

NDRAW <- as.integer(Sys.getenv("NDRAW", "1000"))
set.seed(20261104)

fitS <- function(S) {
  S[, `:=`(zb = zscore(bd), zf = zscore(fd)), by = yq]
  m1 <- feols(zb ~ zf | permno + yq, S, cluster = CL, lean = TRUE)
  m2 <- feols(as.formula(paste("zb ~ zf +", CTRL, "| permno + yq")), S, cluster = CL, lean = TRUE)
  c(b1 = coef(m1)[["zf"]], t1 = tval(m1, "zf"), r1 = fitstat(m1, "wr2")$wr2,
    b2 = coef(m2)[["zf"]], t2 = tval(m2, "zf"), N = m1$nobs)
}

cmp <- function(gA) {
  d <- z[grp %in% c(gA, "DISC")]
  d[, side := fifelse(grp %in% gA, 1L, 2L)]
  cnt <- d[, .(nA = sum(side == 1L), nB = sum(side == 2L)), by = .(permno, yq)][nA >= 3 & nB >= 3]
  cnt <- merge(cnt, ctl, by = c("permno", "yq"))[is.finite(c_size) & is.finite(c_vol) & is.finite(c_ivar) & is.finite(c_beta)]
  cnt[, m := pmin(nA, nB)]
  d <- merge(d, cnt[, .(permno, yq, m)], by = c("permno", "yq"))
  setorder(d, permno, yq, side)
  d[, gid := .GRP, by = .(permno, yq, side)]
  gs <- d[, .(st = .I[1]), by = gid]
  d[, st := gs$st[gid]]
  out <- matrix(NA_real_, NDRAW, 12)
  t0 <- Sys.time()
  for (i in seq_len(NDRAW)) {
    o <- order(d$gid, runif(nrow(d)))
    rk <- seq_along(o) - d$st[o] + 1L
    s <- d[o[rk <= d$m[o]]]
    S <- s[, .(bd = sd(a), fd = sd(r0), n = .N), by = .(permno, yq, side)]
    S <- merge(S, cnt[, c("permno", "yq", "c_size", "c_vol", "c_ivar", "c_beta")], by = c("permno", "yq"))
    out[i, ] <- c(fitS(S[side == 1L]), fitS(S[side == 2L]))
    if (i %% 100 == 0) say("  %s draw %d (%.0fs)", paste(gA, collapse = "+"), i, as.numeric(Sys.time() - t0, units = "secs"))
  }
  colnames(out) <- c(paste0(c("b1","t1","r1","b2","t2","N"), "_A"),
                     paste0(c("b1","t1","r1","b2","t2","N"), "_B"))
  list(draws = out, mean_m = cnt[, mean(m)], N = nrow(cnt))
}

R <- list(imp = cmp(c("ARR", "FLOW")), arr = cmp("ARR"), flow = cmp("FLOW"))

summ <- function(r, side) {
  x <- r$draws; g <- function(v) x[, paste0(v, "_", side)]
  list(b1 = mean(g("b1")), t1 = mean(g("t1")), r1 = mean(g("r1")),
       b2 = mean(g("b2")), t2 = mean(g("t2")),
       q1 = quantile(g("b1"), c(.025, .975)), q2 = quantile(g("b2"), c(.025, .975)),
       N = r$N, m = r$mean_m)
}
cols <- list(summ(R$imp, "A"), summ(R$imp, "B"),
             summ(R$arr, "A"), summ(R$arr, "B"),
             summ(R$flow, "A"), summ(R$flow, "B"))
labs <- c("Arrival or inflow", "Discretionary", "Arrival", "Discretionary", "Inflow", "Discretionary")

tr <- function(l, x) paste0(paste(c(l, x), collapse = " & "), EOL)
cellm <- function(b, t) c(fmt_num(b) %+% stars(t), sprintf("(%s)", fmt_num(t, 2)))
row2 <- function(l, bk, tk) {
  x <- lapply(cols, function(cc) cellm(cc[[bk]], cc[[tk]]))
  c(tr(l, sapply(x, `[`, 1)), tr("", sapply(x, `[`, 2)))
}
rng <- function(qk) {
  tr("\\quad 2.5th to 97.5th percentile across draws",
     sapply(cols, function(cc) sprintf("[%s, %s]", fmt_num(cc[[qk]][1]), fmt_num(cc[[qk]][2]))))
}

tex <- c("\\begin{tabular}{lcccccc}", "\\toprule",
  tr("", sprintf("(%d)", 1:6)),
  tr("Entry dates of the managers", labs), "\\midrule",
  "\\multicolumn{7}{l}{\\textbf{Panel A: Stock and quarter fixed effects}} \\\\",
  row2("First-impression dispersion", "b1", "t1"), rng("q1"),
  tr("Within $R^2$", sapply(cols, function(cc) sprintf("%.3f", cc$r1))),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{7}{l}{\\textbf{Panel B: Adding size, volatility, idiosyncratic variance, and market beta}} \\\\",
  row2("First-impression dispersion", "b2", "t2"), rng("q2"),
  "\\midrule",
  tr("Managers per group and stock-quarter (mean)", sapply(cols, function(cc) sprintf("%.1f", cc$m))),
  tr("Stock-quarters", sapply(cols, function(cc) big(cc$N))),
  "\\bottomrule", "\\end{tabular}")

write_fragment("tab:entry_disag", tex, "ta_entry_disag.tex")
