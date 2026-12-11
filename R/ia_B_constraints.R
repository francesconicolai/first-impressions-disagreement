# =============================================================================
#  ia_B_constraints.R -- Internet Appendix tab:constraints: position limits and
#  constraints.
#
#  Panels A-E re-estimate Table 4, column 1 (perceived alpha on the first-
#  impression return, stock x quarter fixed effects, two-way stock and quarter
#  clustering) on the battery sample of load_universe (first purchase dated before
#  the CRSP size screen: +1,478 rows over Table 4):
#   A. drop held positions at or above a fund-weight cap (5%, 25%);
#   B. drop held positions at or above 5% of shares outstanding (held only);
#   C. drop each fund-quarter's largest position (held only);
#   D. by tercile of the fund-quarter's largest held weight, and by whether any
#      position reaches 5% (held + zeros);
#   E. with fund x quarter fixed effects added; by active-share tercile.
#  Panel F: the two books of the same solo manager in the same stock-quarter;
#  each book's perceived alpha on its active share, largest weight, or log number
#  of holdings and that proxy's interaction with the manager first impression,
#  with manager-stock-quarter cell fixed effects.
#  part C (Panel F), in the manuscript layout.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
stopifnot(UNIVERSE == "A")
CL <- ~ permno + yq

## ---- Panels A-E ---------------------------------------------------------------------
ap <- load_universe(extra = "w"); ap[, fundno := as.integer(fundno)]
setorder(ap, fundno, yq, -w); ap[, wrank := seq_len(.N), by = .(fundno, yq)]; ap[held == FALSE, wrank := NA_integer_]
FQ <- ap[held == TRUE, .(maxw = max(w), any5 = as.integer(max(w) >= 0.05)), by = .(fundno, yq)]
hp <- read_panel("holdings_panel", c("fundno","yq","permno","shares","shrout")); hp[, fundno := as.integer(fundno)]
hp[, own := fifelse(is.finite(shares) & is.finite(shrout) & shrout > 0, shares / (1000 * shrout), NA_real_)]
ap <- merge(ap, hp[, .(fundno, yq, permno, own)], by = c("fundno","yq","permno"), all.x = TRUE); rm(hp); gc()
ap <- merge(ap, FQ, by = c("fundno","yq"), all.x = TRUE)
mw <- read_panel("stock_qret", c("permno","yq","mktwt")); mw[is.na(mktwt), mktwt := 0]
h <- merge(ap[held == TRUE, .(fundno, yq, permno, w)], mw, by = c("permno","yq"), all.x = TRUE); h[is.na(mktwt), mktwt := 0]
AS <- h[, .(active_share = 0.5 * (sum(abs(w - mktwt)) + 1 - sum(mktwt))), by = .(fundno, yq)]; rm(h); gc()
ap <- merge(ap, AS, by = c("fundno","yq"), all.x = TRUE)
P <- primacy_sample(ap); rm(ap); gc(); H <- P[held == TRUE]
fit <- function(d, fe = "permno^yq") { m <- feols(as.formula(sprintf("z_alpha ~ zf | %s", fe)), d, cluster = CL)
  c(b = unname(coef(m)["zf"]), t = unname(tval(m, "zf")), n = m$nobs) }
noneU <- fit(P); noneH <- fit(H)
capU <- lapply(c(0.05, 0.25), function(c) fit(P[!(held == TRUE & w >= c)])); capH <- lapply(c(0.05, 0.25), function(c) fit(H[w < c]))
own5 <- fit(H[!(is.finite(own) & own >= 0.05)])
rk1  <- fit(H[wrank > 1L])
P[, mw_t := { q <- quantile(maxw, c(1/3, 2/3), na.rm = TRUE); fifelse(maxw <= q[1], 1L, fifelse(maxw <= q[2], 2L, 3L)) }, by = yq]
tight <- lapply(1:3, function(g) fit(P[mw_t == g])); qb <- quantile(P$maxw, c(1/3, 2/3), na.rm = TRUE)
no5 <- fit(P[any5 == 0L]); some5 <- fit(P[any5 == 1L])
twU <- fit(P, "permno^yq + fundno^yq"); twH <- fit(H, "permno^yq + fundno^yq")
P[, as_t := { q <- quantile(active_share, c(1/3, 2/3), na.rm = TRUE); fifelse(active_share <= q[1], 1L, fifelse(active_share <= q[2], 2L, 3L)) }, by = yq]
ast <- lapply(1:3, function(g) fit(P[as_t == g]))
rm(P, H); gc()

## ---- Panel F: two books of the same manager -----------------------------------------
r4 <- build_r4f()[, .(permno, yq, r4f)]
ap <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","w","n_holdings","held"))[held == TRUE & n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
ap[, fundno := as.integer(fundno)]; ap <- merge(ap, mw, by = c("permno","yq"), all.x = TRUE); ap[is.na(mktwt), mktwt := 0]
FQ2 <- ap[, .(active_share = 0.5 * (sum(abs(w - mktwt)) + 1 - sum(mktwt)), maxw = max(w), any5 = as.integer(max(w) >= 0.05), nh = .N), by = .(fundno, yq)]
rm(ap); gc()
mb <- read_deriv("manager_belief_panel", c("manager","fundno","yq","permno","alpha_static","ret_mgr","mgr_first_ever","held"))[held == TRUE]
mb[, fundno := as.integer(fundno)]
cell <- mb[, .N, by = .(manager, permno, yq)][N >= 2]; two <- mb[cell[, .(manager, permno, yq)], on = .(manager, permno, yq)]
rm(mb); gc()
two <- merge(two, FQ2, by = c("fundno","yq"), all.x = TRUE)
tw <- two[yq >= mgr_first_ever + 4 & is.finite(ret_mgr) & is.finite(active_share)]; rm(two); gc()
tw[, `:=`(zalpha = zscore(alpha_static), zf = zscore(ret_mgr), zas = zscore(active_share), zmw = zscore(maxw), znh = zscore(log(nh))), by = yq]
tw[, cell := .GRP, by = .(manager, permno, yq)]
inter <- function(x) { m <- feols(as.formula(sprintf("zalpha ~ %s + %s:zf | cell", x, x)), tw, cluster = CL)
  v <- sprintf("%s:zf", x); c(b = unname(coef(m)[v]), t = unname(tval(m, v)), cells = uniqueN(tw$cell)) }
PF <- list(as = inter("zas"), mw = inter("zmw"), nh = inter("znh"))
for (n in names(PF)) cat(sprintf("Panel F %s x first impression %+.4f (t %.2f), %s cells\n", n, PF[[n]]["b"], PF[[n]]["t"], big(PF[[n]]["cells"])))

## ---- fragment -----------------------------------------------------------------------
cb <- function(r) coef_cell(r[["b"]], r[["t"]]); ct <- function(r, dt = 1) t_cell(r[["t"]], dt)
two_col <- function(lab, u, h) c(sprintf("%s & %s & %s \\\\", lab, if (is.null(u)) "" else cb(u), if (is.null(h)) "" else cb(h)),
                                 sprintf(" & %s & %s \\\\", if (is.null(u)) "" else ct(u), if (is.null(h)) "" else ct(h)))
title <- function(s) sprintf("\\multicolumn{3}{l}{\\textbf{%s}} \\\\", s)
heavy <- "\\midrule[\\heavyrulewidth]"
pf_row <- function(lab, r) c(sprintf("%s & & %s \\\\", lab, cb(r)), sprintf(" & & %s \\\\", ct(r, 2)))
write_fragment("tab:constraints", c(
  "\\begin{tabular}{lcc}", "\\toprule", "& Held + zeros & Held only \\\\", "\\midrule",
  title("Panel A: Fund-weight caps (drop held positions at or above the cap)"),
  two_col("None", noneU, noneH),
  two_col("5\\% (Investment Company Act issuer limit)", capU[[1]], capH[[1]]),
  two_col("25\\% (RIC single-issuer limit)", capU[[2]], capH[[2]]),
  heavy, title("Panel B: Ownership caps (share of shares outstanding), held only"),
  two_col("Drop ownership $\\geq 5\\%$", NULL, own5),
  heavy, title("Panel C: Within-fund rank trims, held only"),
  two_col("Drop each fund-quarter's largest position", NULL, rk1),
  heavy, title("Panel D: Fund-quarter tightness (largest held weight), held + zeros"),
  two_col(sprintf("Loosest tercile (largest weight $< %.1f\\%%$)", 100 * qb[1]), tight[[1]], NULL),
  two_col("Middle tercile", tight[[2]], NULL),
  two_col(sprintf("Tightest tercile (largest weight $> %.1f\\%%$)", 100 * qb[2]), tight[[3]], NULL),
  two_col("Fund-quarters with no position $\\geq 5\\%$", no5, NULL),
  two_col("Fund-quarters with some position $\\geq 5\\%$", some5, NULL),
  heavy, title("Panel E: Fixed effects and active share"),
  two_col("Stock $\\times$ quarter + fund $\\times$ quarter fixed effects", twU, twH),
  two_col("Active-share tercile: closet indexers", ast[[1]], NULL),
  two_col("Active-share tercile: middle", ast[[2]], NULL),
  two_col("Active-share tercile: most active", ast[[3]], NULL),
  heavy, title("Panel F: Two books of the same manager, proxy $\\times$ first-impression return, held only"),
  pf_row("Active share", PF$as), pf_row("Largest weight", PF$mw), pf_row("Log number of holdings", PF$nh),
  "\\midrule",
  sprintf("Observations (no screen) & %s & %s \\\\", big(noneU[["n"]]), big(noneH[["n"]])),
  "\\bottomrule", "\\end{tabular}"), "ta_constraints.tex")
