# =============================================================================
#  ia_A_belief_robust.R -- INTERNET APPENDIX tab:rb_belief: robustness of the belief
#  measure (baseline universe A: held positions plus eligible zeros).
#
#  estimate_primacy.R, estimate_disagreement.R and risk_aversion.R (universe A).
#   Panel A: beliefs re-inverted under CAPM, FF3, FF4 (baseline), FF5, FF6.
#   Panel B: Garleanu-Pedersen aim-portfolio beliefs at six trading speeds
#            (fund-quarters with a prior report; all six variants finite).
#   Panel C: actual manager identities; baseline, within-manager standardized
#            belief, and manager fixed effects.
#  First-impression loading: the Table 3 regression (fund-first four-quarter
#  return, standardized within quarter, stock x quarter FE, stock and quarter
#  clusters) on each variant, winsorized at 0.5/99.5 and scaled by the held rows
#  of the sample; estimated from exact stock-quarter sufficient statistics with
#  fixest's two-way clustered covariance (checked against fixest on one block).
#  Origin-of-disagreement loading: tab:disagorigin column 1 on the same completed
#  managers and stock-quarter keys (concurrent funds averaged once per manager).
#
#  Requires: derived/v5_iab_rb/ (ia_A_belief_robust_inputs.R).
#  Output: output/tables/ta_belief_robustness.tex (tab:rb_belief)
# =============================================================================
Sys.setenv(MF_UNIVERSE = "A")
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_b_helpers.R")
setDTthreads(2); arrow::set_cpu_count(2)
suppressPackageStartupMessages(library(dplyr))
RB <- file.path(DERIV_DIR, "v5_iab_rb"); VD <- file.path(RB, "variants")
rd <- function(f, cols = NULL) as.data.table(if (is.null(cols)) arrow::read_parquet(f) else arrow::read_parquet(f, col_select = cols))
say <- function(...) { cat(format(Sys.time()), paste0(..., collapse = ""), "\n"); flush.console() }
zs <- function(x) (x - mean(x)) / sd(x)
files <- list.files(VD, pattern = "\\.parquet$", full.names = TRUE); stopifnot(length(files) == 23L)
ds <- arrow::open_dataset(VD)
panels <- list(A = paste0("a_", c("capm","ff3","ff4","ff5","ff6")),
               B = paste0("a_gp", c("010","015","018","025","050","100")))
RES <- list()

## ---- Panels A-B: first-impression loading -------------------------------------
scale <- rbindlist(lapply(names(panels), function(pan) rbindlist(lapply(panels[[pan]], function(v) {
  q <- ds %>% filter(primacy_ok, held)
  if (pan == "B") q <- q %>% filter(prior_ok, is.finite(a_gp010), is.finite(a_gp015), is.finite(a_gp018),
                                    is.finite(a_gp025), is.finite(a_gp050), is.finite(a_gp100))
  x <- as.data.table(q %>% select(all_of(v)) %>% collect())[[v]]; stopifnot(all(is.finite(x)))
  qs <- quantile(x, c(.005, .995)); xc <- pmin(qs[2], pmax(qs[1], x))
  data.table(panel = pan, variable = v, low = qs[1], high = qs[2], sigma = sd(xc)) }))))
fitstats <- function(cells, v) {
  n <- sum(cells$n); xx <- sum(cells$xx); b <- sum(cells[[v]]) / xx
  scores <- cells[, .(permno, yq, s = get(v) - b * xx)]
  g <- min(uniqueN(scores$permno), uniqueN(scores$yq))
  meat <- sum(scores[, .(s = sum(s)), by = permno]$s^2) + sum(scores[, .(s = sum(s)), by = yq]$s^2) - sum(scores$s^2)
  se <- sqrt(meat * g / (g - 1L) * (n - 1L) / (n - 2L)) / xx
  data.table(b = b, t = b / se, N = n)
}
# check the sufficient-statistics estimator against fixest on the first block
d <- rd(files[1])[primacy_ok == TRUE]; d[, x := (first4 - mean(first4)) / sd(first4), by = yq]
d[, dx := x - mean(x), by = .(permno, yq)]
chk <- fitstats(d[, .(n = .N, xx = sum(dx^2), y = sum(dx * a_ff4)), by = .(permno, yq)], "y")
m <- feols(a_ff4 ~ x | permno^yq, d, cluster = ~ permno + yq)
stopifnot(abs(chk$b - coef(m)[[1]]) < 1e-12, abs(chk$b / chk$t - se(m)[[1]]) < 1e-12); rm(d, m); gc(verbose = FALSE)
for (pan in names(panels)) {
  vars <- panels[[pan]]; parts <- list()
  for (f in files) {
    d <- rd(f, c("permno","yq","held","first4","prior_ok","primacy_ok", vars))
    d <- d[primacy_ok == TRUE & (pan == "A" | prior_ok == TRUE)]
    if (pan == "B") d <- d[Reduce(`&`, lapply(d[, ..vars], is.finite))]
    if (!nrow(d)) next
    d[, dxraw := first4 - mean(first4), by = .(permno, yq)]
    d[, dx := dxraw / sd(first4), by = yq]
    for (v in vars) { ss <- scale[panel == pan & variable == v]; d[, (v) := pmin(ss$high, pmax(ss$low, get(v))) / ss$sigma] }
    parts[[length(parts) + 1L]] <- d[, c(list(n = .N, xx = sum(dx^2)), lapply(.SD, function(y) sum(dx * y))),
                                     by = .(permno, yq), .SDcols = vars]
    rm(d); gc(verbose = FALSE)
  }
  cells <- rbindlist(parts); stopifnot(!anyDuplicated(cells, by = c("permno","yq")))
  for (v in vars) RES[[length(RES) + 1L]] <- fitstats(cells, v)[, `:=`(panel = pan, model = v, test = "primacy")]
  say("primacy panel ", pan, " N = ", sum(cells$n)); rm(parts, cells); gc(verbose = FALSE)
}

## ---- completed managers (the tab:disagorigin population) -----------------------
keys <- completed_origin()[, .(permno, yq)]
cm <- read_deriv("manager_belief_panel", c("manager","fundno","permno","yq","held","alpha_static","alpha_idio",
                                           "alpha_fac","ret_mgr","ret_mgr1","ret_rec","mgr_first_ever"))
cm <- cm[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) &
         is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
cm[, c("alpha_idio","alpha_fac") := NULL]; cm[, fundno := as.integer(fundno)]

## ---- Panels A-B: origin-of-disagreement loading --------------------------------
parts <- list(A = list(), B = list())
for (f in files) {
  v <- rd(f, c("fundno","permno","yq","prior_ok", unlist(panels)))
  lo <- min(v$yq); hi <- max(v$yq)
  m <- cm[yq >= lo & yq <= hi]; if (!nrow(m)) next
  n0 <- nrow(m); m <- merge(m, v, by = c("fundno","permno","yq")); stopifnot(nrow(m) == n0)
  for (pan in names(panels)) {
    vars <- panels[[pan]]; z <- if (pan == "B") m[prior_ok == TRUE] else m
    if (pan == "B") z <- z[Reduce(`&`, lapply(z[, ..vars], is.finite))]
    z <- z[, c(lapply(.SD, mean), list(r0 = first(ret_mgr), held = any(held))), by = .(manager, permno, yq), .SDcols = vars]
    parts[[pan]][[length(parts[[pan]]) + 1L]] <-
      z[, c(lapply(.SD, sd), list(history = sd(r0), nm = .N)), by = .(permno, yq), .SDcols = vars][nm >= 3]
  }
  rm(v, m, z); gc(verbose = FALSE)
}
for (pan in names(panels)) {
  vars <- panels[[pan]]; q <- merge(rbindlist(parts[[pan]]), keys, by = c("permno","yq"))
  stopifnot(!anyDuplicated(q, by = c("permno","yq")))
  for (v in c(vars, "history")) q[, (v) := zs(get(v)), by = yq]
  q <- q[Reduce(`&`, lapply(q[, c(vars, "history"), with = FALSE], is.finite))]
  for (v in vars) { fit <- feols(as.formula(paste(v, "~ history | yq")), q, cluster = ~ permno + yq)
    RES[[length(RES) + 1L]] <- data.table(b = coef(fit)[["history"]], t = tval(fit, "history"), N = nobs(fit),
                                          panel = pan, model = v, test = "disagreement") }
  say("disagreement panel ", pan, " N = ", nrow(q))
}
rm(parts, q); gc(verbose = FALSE)

## ---- Panel C: manager-specific risk aversion ---------------------------------
anchors <- rd(file.path(RB, "fund_anchors.parquet"))
d <- merge(cm[, .(manager, fundno, permno, yq, held, alpha_static, ret_rec)], anchors, by = c("fundno","permno"))
d <- d[is.finite(first4) & is.finite(ret_rec) & yq >= first_ever + 4L]
lim <- quantile(d[held == TRUE, alpha_static], c(.005, .995)); d[, a := pmin(lim[2], pmax(lim[1], alpha_static))]
d[, mgr_sd := sd(a), by = manager]; d <- d[is.finite(mgr_sd) & mgr_sd > 0]
mu <- mean(d[held == TRUE, a]); ss <- sd(d[held == TRUE, a])
d[, `:=`(za = (a - mu) / ss, zma = (a - mean(a)) / mgr_sd), by = manager]
d[, x := zs(first4), by = yq]; d <- d[is.finite(x)]
PC <- list(base = feols(za ~ x | permno^yq, d, cluster = ~ permno + yq),
           within_manager = feols(zma ~ x | permno^yq, d, cluster = ~ permno + yq),
           manager_fe = feols(za ~ x | permno^yq + manager, d, cluster = ~ permno + yq, fixef.tol = 1e-9))
for (nm in names(PC)) RES[[length(RES) + 1L]] <- data.table(b = coef(PC[[nm]])[["x"]], t = tval(PC[[nm]], "x"),
  N = nobs(PC[[nm]]), panel = "C", model = nm, test = "primacy")
rm(d, PC); gc(verbose = FALSE)
mm <- cm[, .(a = mean(alpha_static), r0 = first(ret_mgr)), by = .(manager, permno, yq)]
mm[, ms := sd(a), by = manager]; mm <- mm[is.finite(ms) & ms > 0]
mm[, zma := (a - mean(a)) / ms, by = manager]
q <- mm[, .(baseline = sd(a), within_manager = sd(zma), history = sd(r0), nm = .N), by = .(permno, yq)][nm >= 3]
q <- merge(q, keys, by = c("permno","yq"))
q[, `:=`(baseline = zs(baseline), within_manager = zs(within_manager), history = zs(history)), by = yq]
q <- q[is.finite(baseline) & is.finite(within_manager) & is.finite(history)]
for (nm in c("baseline","within_manager")) { fit <- feols(as.formula(paste(nm, "~ history | yq")), q, cluster = ~ permno + yq)
  RES[[length(RES) + 1L]] <- data.table(b = coef(fit)[["history"]], t = tval(fit, "history"), N = nobs(fit),
    panel = "C", model = if (nm == "baseline") "base" else nm, test = "disagreement") }
R <- rbindlist(RES); print(R)

## ---- table ---------------------------------------------------------------------
cellp <- function(pan, mod, tst) { r <- R[panel == pan & model == mod & test == tst]
  if (!nrow(r)) return(c("", "")); stopifnot(nrow(r) == 1L); c(coef_cell(r$b, r$t, 3), t_cell(r$t, 1)) }
rowp <- function(lab, pan, mod) { p <- cellp(pan, mod, "primacy"); o <- cellp(pan, mod, "disagreement")
  c(sprintf("%s & %s & %s \\\\", lab, p[1], o[1]), sprintf(" & %s & %s \\\\", p[2], o[2])) }
nobs_row <- function(pan, pm, dm) sprintf("Observations & %s & %s \\\\",
  big(R[panel == pan & model == pm & test == "primacy", N]), big(R[panel == pan & model == dm & test == "disagreement", N]))
labA <- c(a_capm = "CAPM", a_ff3 = "FF3", a_ff4 = "FF4 (baseline)", a_ff5 = "FF5", a_ff6 = "FF6")
labB <- setNames(sprintf("$\\lambda=%s$", c("0.10","0.15","0.18","0.25","0.50","1.00")), panels$B)
lines <- c("\\begin{tabular}{lcc}", "\\toprule",
  " & First-impression loading & Origin-of-disagreement loading \\\\", "\\midrule",
  "\\multicolumn{3}{l}{\\textbf{Panel A: Alternative factor models}}\\\\",
  unlist(lapply(names(labA), function(v) rowp(paste0("\\quad ", labA[[v]]), "A", v))),
  nobs_row("A", "a_ff4", "a_ff4"), "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel B: Alternative trading speeds}}\\\\",
  unlist(lapply(names(labB), function(v) rowp(paste0("\\quad ", labB[[v]]), "B", v))),
  nobs_row("B", "a_gp018", "a_gp018"), "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{3}{l}{\\textbf{Panel C: Manager-specific risk aversion}}\\\\",
  rowp("\\quad Baseline ($\\gamma$ common)", "C", "base"),
  rowp("\\quad Within-manager standardised", "C", "within_manager"),
  rowp("\\quad Manager fixed effects", "C", "manager_fe"),
  nobs_row("C", "base", "base"),
  "\\bottomrule", "\\end{tabular}")
write_fragment("tab:rb_belief", lines, "ta_belief_robustness.tex")
