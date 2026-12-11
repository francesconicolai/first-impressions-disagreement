# =============================================================================
#  ia_B_where.R -- INTERNET APPENDIX tab:where_terciles: the first-impression
#  loading by analyst coverage, size, and Amihud illiquidity at entry.
#
#  estimate_tests.R. The Table 4 column 1 specification (primacy_sample, stock x
#  quarter FE, two-way stock and quarter clustering) by tercile, formed within the
#  entry quarter, of the number of IBES analysts (zero if uncovered), market
#  capitalization, and illiquidity in the quarter of the fund's first purchase;
#  the first purchase is dated before the holdings screen (prep()). Columns: held +
#  zeros, positive positions, zero positions. Belief on the held scale.
#  Output: output/tables/t16_where.tex.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); setFixest_nthreads(2)
t0 <- Sys.time()
say <- function(...) { cat(sprintf("[%5.1f min] ", as.numeric(Sys.time() - t0, units = "mins")), sprintf(...), "\n", sep = ""); flush.console() }
r4 <- build_r4f()
prep <- function(ap) {
  ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar)]
  ap <- add_first_impression(ap, r4); ap <- ap[is.finite(first_ever)]
  ap <- merge(ap, read_panel("stock_qret", c("permno","yq","logme")), by = c("permno","yq")); ap <- ap[!is.na(logme)]
  ref <- ap[held == TRUE & yq >= first_ever + 4L & is.finite(first4) & is.finite(rec4), alpha]
  qs <- quantile(ref, c(.005, .995), na.rm = TRUE); refw <- pmin(pmax(ref, qs[1]), qs[2]); mu <- mean(refw); s <- sd(refw)
  ap[, alpha := pmin(pmax(alpha, qs[1]), qs[2])]; ap[, z_alpha := (alpha - mu) / s]; ap[] }
raw <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
raw[, fundno := as.integer(fundno)]
base <- prep(raw); rm(raw); gc()
cov <- read_panel("ibes_coverage", c("permno","yq","numest")); liq <- read_panel("liquidity", c("permno","yq","illiq"))
sz <- read_panel("stock_qret", c("permno","yq","logme"))
P <- primacy_sample(base); rm(base); gc()
ent <- unique(P[, .(permno, first_ever)])
ent <- merge(ent, cov[, .(permno, first_ever = yq, numest)], by = c("permno","first_ever"), all.x = TRUE); ent[is.na(numest), numest := 0]
ent <- merge(ent, liq[, .(permno, first_ever = yq, illiq)], by = c("permno","first_ever"), all.x = TRUE)
ent <- merge(ent, sz[, .(permno, first_ever = yq, logme_e = logme)], by = c("permno","first_ever"), all.x = TRUE)
P <- merge(P, ent, by = c("permno","first_ever"), all.x = TRUE)
terc <- function(x) { q <- quantile(x, c(1/3, 2/3), na.rm = TRUE); fifelse(x <= q[1], 1L, fifelse(x <= q[2], 2L, 3L)) }
P[, cov_t := terc(numest), by = first_ever]; P[, sz_t := terc(logme_e), by = first_ever]; P[, il_t := terc(illiq), by = first_ever]
RES <- list()
for (v in c("cov_t","sz_t","il_t")) for (g in 1:3) for (h in c("all","held","zeros")) {
  d <- P[get(v) == g]; if (h == "held") d <- d[held == TRUE]; if (h == "zeros") d <- d[held == FALSE]
  m <- feols(z_alpha ~ zf | permno^yq, d, cluster = ~ permno + yq)
  RES[[length(RES) + 1]] <- data.table(v = v, g = g, h = h, b = coef(m)[["zf"]], t = tval(m, "zf"), N = m$nobs)
  say("tercile %s %d %s: %.4f (t %.2f, N %s)", v, g, h, coef(m), tval(m, "zf"), big(m$nobs)) }
R <- rbindlist(RES)
trow <- function(v_, g_, lab) { r <- R[R$v == v_ & R$g == g_]; r <- r[match(c("all","held","zeros"), r$h)]
  c(sprintf("\\quad %s & %s \\\\", lab, paste(coef_cell(r$b, r$t), collapse = " & ")), sprintf(" & %s \\\\", paste(t_cell(r$t), collapse = " & "))) }
panel <- function(v, head, labs) c(sprintf("\\multicolumn{4}{l}{\\textbf{%s}}\\\\", head), unlist(lapply(1:3, function(g) trow(v, g, labs[g]))))
write_fragment("tab:where_terciles", c("\\begin{tabular}{lccc}", "\\toprule", " & (1) & (2) & (3) \\\\",
  "Positions & Held + zeros & Held & Zeros only \\\\", "\\midrule",
  panel("cov_t", "Panel A: Analyst coverage at entry", c("Low","Middle","High")), "\\midrule[\\heavyrulewidth]",
  panel("sz_t", "Panel B: Market capitalisation at entry", c("Small","Middle","Large")), "\\midrule[\\heavyrulewidth]",
  panel("il_t", "Panel C: Amihud illiquidity at entry", c("Low","Middle","High")), "\\midrule",
  "Fixed effects & Stock $\\times$ quarter & Stock $\\times$ quarter & Stock $\\times$ quarter \\\\", "\\bottomrule", "\\end{tabular}"), "t16_where.tex")
