# =============================================================================
#  ia_D_origin.R -- INTERNET APPENDIX tab:originvar and tab:origin_robust
#  (universe A, origin common sample).
#
#  tab:originvar: univariate, incremental, and Shapley within-quarter R^2 of the
#  three sources of belief dispersion (first-impression, first-purchase earnings-
#  yield, and analyst-forecast dispersion) on the 285,132 stock-quarters of the
#  model with stock and quarter fixed effects.
#  four controls under stock and quarter FE) on the 285,070 stock-quarters with
#  size, volatility, idiosyncratic variance, and market beta.
#  Two-way (stock, quarter) clustering; stars from the clustered p-value.
#  Outputs: output/tables/ta_origin_variance.tex, ta_origin_robust.tex.
#  Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")
d0 <- iad_read("table_common_sample_A")

## ---- tab:originvar -------------------------------------------------------------------------
d <- copy(d0)
SRC <- c(F = "z_first_ret_disp", E = "z_first_eps_disp", A = "z_analyst_disp")
key <- function(s) if (!length(s)) "0" else paste(sort(s), collapse = "")
combos <- unlist(lapply(0:3, function(k) combn(names(SRC), k, simplify = FALSE)), recursive = FALSE)
R <- setNames(lapply(combos, function(s) if (!length(s)) 0 else fitstat(dfit("z_belief_disp", paste(SRC[s], collapse = "+"), d), "wr2")$wr2),
              vapply(combos, key, ""))
full <- R[["AEF"]]
imp <- rbindlist(lapply(names(SRC), function(i) { others <- setdiff(names(SRC), i); sh <- 0
  for (k in 0:2) for (S in combn(others, k, simplify = FALSE)) sh <- sh + factorial(k) * factorial(2 - k) / 6 * (R[[key(c(S, i))]] - R[[key(S)]])
  data.table(source = i, standalone = R[[i]], incremental = full - R[[key(others)]], shapley = sh, share = sh / full) }))
stopifnot(abs(sum(imp$shapley) - full) < 1e-10)
ws <- setNames(sapply(SRC, function(v) unname(fitstat(dfit("z_belief_disp", v, d, "permno + yq"), "wr2")$wr2)), names(SRC))
wfull <- unname(fitstat(dfit("z_belief_disp", paste(SRC, collapse = " + "), d, "permno + yq"), "wr2")$wr2)
print(imp); print(ws); print(wfull)
# within-stock R^2: four decimals; values below 0.002 print five decimals (0.00135)
f3s <- function(x) fmt_num(x, if (x < 0.002) 5 else 4)
lab <- c(F = "First-impression dispersion", E = "First-purchase earnings-yield dispersion", A = "Analyst-forecast dispersion")
rows <- sapply(seq_len(nrow(imp)), function(j) { r <- imp[j]
  paste0(lab[[r$source]], " & ", paste(fmt_num(c(r$standalone, r$incremental, r$shapley)), collapse = " & "),
         " & ", fmt_num(100 * r$share, 1), "\\% & ", f3s(ws[[r$source]]), EOL) })
write_fragment("tab:originvar", c("\\begin{tabular}{lccccc}", "\\toprule",
  paste0(" & & & & & Within stock:", EOL),
  paste0(" & Univariate & Incremental & Shapley & Share of explained & univariate", EOL),
  paste0(" & within $R^2$ & within $R^2$ & within $R^2$ & variation & within $R^2$", EOL), "\\midrule", rows, "\\midrule",
  paste0("Full model & \\multicolumn{3}{c}{", fmt_num(full), "} & 100.0\\% & ", f3s(wfull), EOL),
  paste0("Observations & \\multicolumn{5}{c}{", big(nrow(d)), "}", EOL), "\\bottomrule", "\\end{tabular}"), "ta_origin_variance.tex")

## ---- tab:origin_robust -------------------------------------------------------------------------
d <- copy(d0)
fb <- read_panel("factor_betas", c("permno","yq","b_mktrf","ivar")); stopifnot(!anyDuplicated(fb, by = c("permno","yq")))
d <- merge(d, fb, by = c("permno","yq"), all.x = TRUE)
keep <- c("z_belief_disp","z_first_ret_disp","z_analyst_disp","z_disp_idio","z_disp_fac","logme","rvol_trail","b_mktrf","ivar")
d <- d[Reduce(`&`, lapply(d[, ..keep], is.finite))]; stopifnot(all(d$ivar > 0))
for (v in c("belief_disp","first_ret_disp","analyst_disp","disp_idio","disp_fac")) d[, (paste0("z_", v)) := zs(get(v)), by = yq]
d[, `:=`(yr = yq %/% 4L, zsz = zs(logme), zivol = zs(log(pmin(pmax(ivar, 1e-4), .25))), zbeta = zs(b_mktrf)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, .02), 3))]
say("origin_robust common sample: %s of %s stock-quarters", big(nrow(d)), big(nrow(d0)))
spec <- data.table(row = c("Baseline: quarter fixed effects", "$+$ Size and current volatility", "$+$ Idiosyncratic volatility", "$+$ Market beta",
                           "Stock and quarter fixed effects", "Stock $\\times$ year and quarter fixed effects", "All four controls, stock and quarter fixed effects"),
  controls = c("", "zsz + lrvol_trail", "zsz + lrvol_trail + zivol", "zsz + lrvol_trail + zivol + zbeta", "", "", "zsz + lrvol_trail + zivol + zbeta"),
  fe = c("yq", "yq", "yq", "yq", "permno + yq", "permno^yr + yq", "permno + yq"))
two <- function(lab, a, b = NULL) c(paste0("\\quad ", lab, " & ", pcell(a$b, a$p), " & ", if (is.null(b)) "" else pcell(b$b, b$p), " & ", big(a$N), EOL),
                                    paste0(" & ", t_cell(a$t), " & ", if (is.null(b)) "" else t_cell(b$t), " &", EOL))
ra <- character()
for (j in seq_len(nrow(spec))) { s <- spec[j]; extra <- if (nchar(s$controls)) paste0(" + ", s$controls) else ""
  mf <- dfit("z_belief_disp", paste0("z_first_ret_disp", extra), d, s$fe); ma <- dfit("z_belief_disp", paste0("z_analyst_disp", extra), d, s$fe)
  if (j == 7L) { m0 <- dfit("z_belief_disp", s$controls, d, s$fe)
    say("all four controls, stock + quarter FE: within R^2 gain first impression %.5f, analyst %.6f",
        fitstat(mf, "wr2")$wr2 - fitstat(m0, "wr2")$wr2, fitstat(ma, "wr2")$wr2 - fitstat(m0, "wr2")$wr2) }
  ra <- c(ra, two(s$row, dext(mf, "z_first_ret_disp"), dext(ma, "z_analyst_disp"))) }
d[, ivt := as.integer(cut(ivar, quantile(ivar, 0:3/3), include.lowest = TRUE)), by = yq]; stopifnot(all(d$ivt %in% 1:3))
rb <- unlist(lapply(1:3, function(j) two(c("Low idiosyncratic volatility", "Middle idiosyncratic volatility", "High idiosyncratic volatility")[j],
                                         dext(dfit("z_belief_disp", "z_first_ret_disp", d[ivt == j]), "z_first_ret_disp"))))
rc <- unlist(lapply(c("z_disp_idio","z_disp_fac"), function(y) two(if (y == "z_disp_idio") "Idiosyncratic component" else "Factor component",
                                                                   dext(dfit(y, "z_first_ret_disp", d), "z_first_ret_disp"))))
write_fragment("tab:origin_robust", c("\\begin{tabular}{lccc}", "\\toprule",
  paste0(" & (1) & (2) &", EOL), paste0("Dispersion measure & First-impression & Analyst-forecast & Observations", EOL), "\\midrule",
  paste0("\\multicolumn{4}{l}{\\textbf{Panel A: Alternative controls and fixed effects}}", EOL), ra, "\\midrule[\\heavyrulewidth]",
  paste0("\\multicolumn{4}{l}{\\textbf{Panel B: Idiosyncratic-volatility terciles, quarter fixed effects}}", EOL), rb, "\\midrule[\\heavyrulewidth]",
  paste0("\\multicolumn{4}{l}{\\textbf{Panel C: Components of belief dispersion, quarter fixed effects}}", EOL), rc,
  "\\bottomrule", "\\end{tabular}"), "ta_origin_robust.tex")
