# =============================================================================
#  ia_B_post2008.R -- APPENDIX (tab:post2008): the first-impression loading before
#  and after 2008, on the static and the inertia-free (Garleanu-Pedersen) beliefs.
#
#  The first-impression return requires observing the fund's actual first
#  purchase, so we keep positions we see initiated -- the fund's first holding of
#  the stock falls after the fund enters the sample -- and drop those already open
#  at entry. The subperiod comparison keeps the original contemporaneous timing,
#  including incomplete first-impression windows. Baseline universe (held
#  positions plus eligible zeros).
#   Static: alpha_panel_A, perceived alpha winsorized and standardized on the held
#     rows of the sample; controls absorbed by stock x quarter fixed effects.
#   Inertia-free: the stored-speed GP panel with eligible zeros and genuine prior
#     fund reports (derived/gp_alpha_A_999 from 07_build_gp_speed_panels.R), with the
#  fragment follows the manuscript layout.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
stopifnot(UNIVERSE == "A")

sq <- read_panel("stock_qret", c("permno","yq","qret","logme"))
r4 <- build_r4f()

## ---- static belief -----------------------------------------------------------
d <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
d <- merge(d, sq, by = c("permno","yq"))
d <- d[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(qret) & !is.na(logme) & !is.na(alpha) & !is.na(ivar)]
d <- add_first_impression(d, r4)
d <- d[!is.na(first4) & !is.na(rec4)]
d[, fund_start := min_held(yq, held), by = fundno]       # keep observed initiations only
d <- d[first_ever > fund_start]
std_alpha(d)
d[, z_first4 := zscore(first4), by = yq]; d[, z_rec := zscore(rec4), by = yq]
d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
era <- function(x, pre, f) feols(f, x[if (pre) yq < POST else yq >= POST], cluster = ~ permno + yq)
fS <- z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq
m <- list(s_pre = era(d, TRUE, fS), s_post = era(d, FALSE, fS))
rm(d); gc()

## ---- inertia-free belief (GP with eligible zeros) -----------------------------
ext <- file.path(DERIV_DIR, "gp_alpha_A_999")
if (!dir.exists(ext)) stop("run 07_build_gp_speed_panels.R first (derived/gp_alpha_A_999)")
sqr <- merge(sq, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
# first purchase on the static held history (10--499, CRSP size), after the
# current-return screen; the fund's entry quarter from the rows with a first impression
h <- read_panel("alpha_panel", c("fundno","permno","yq","n_holdings","held"))[held == TRUE & n_holdings %between% c(MIN_HOLD, MAX_HOLD)]
h[, fundno := as.integer(fundno)]
h <- merge(h[, .(fundno, permno, yq)], sqr[is.finite(logme), .(permno, yq, rec4, qret)], by = c("permno","yq"))
a3 <- h[is.finite(qret), .(first_ever = min(yq)), by = .(fundno, permno)]
a3 <- merge(a3, r4[, .(permno, first_ever = yq, first4 = r4f)], by = c("permno","first_ever"), all.x = TRUE)
hh <- merge(h[is.finite(qret) & is.finite(rec4)], a3[is.finite(first4)], by = c("fundno","permno"))
st <- hh[, .(fund_start = min(yq)), by = fundno]; rm(h, hh); gc()
anchors <- merge(a3, st, by = "fundno")[is.finite(first4) & first_ever > fund_start]
keep <- sqr[is.finite(qret) & is.finite(logme) & is.finite(rec4), .(permno, yq)]
g <- rbindlist(lapply(list.files(ext, "\\.parquet$", full.names = TRUE), function(f) {
  x <- setDT(arrow::read_parquet(f, col_select = c("fundno","permno","yq","held","alpha","n_holdings")))
  x <- x[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & is.finite(alpha)]
  x <- merge(x, anchors[, .(fundno, permno, first_ever, first4)], by = c("fundno","permno"))
  merge(x, keep, by = c("permno","yq"))[, .(permno, yq, held, alpha, first4)] }))
std_alpha(g)
g[, z_first4 := zscore(first4), by = yq]
fG <- z_alpha ~ z_first4 | permno^yq
m$g_pre <- era(g, TRUE, fG); m$g_post <- era(g, FALSE, fG)
rm(g); gc()

for (nm in names(m)) cat(sprintf("  %-7s %+.4f (t %.2f) N=%s\n", nm, coef(m[[nm]])["z_first4"], tval(m[[nm]], "z_first4"), big(m[[nm]]$nobs)))
write_fragment("tab:post2008", c(
  "\\begin{tabular}{lcccc}", "\\toprule",
  " & \\multicolumn{2}{c}{Static belief} & \\multicolumn{2}{c}{Inertia-free belief} \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  " & Pre-2008 & Post-2008 & Pre-2008 & Post-2008 \\\\", "\\midrule",
  paste0("First-impression return & ", paste(sapply(m, function(x) coef_cell(coef(x)["z_first4"], tval(x, "z_first4"))), collapse = " & "), " \\\\"),
  paste0(" & ", paste(sapply(m, function(x) t_cell(tval(x, "z_first4"))), collapse = " & "), " \\\\"),
  "\\midrule",
  paste0("Fixed effects & ", paste(rep("Stock $\\times$ quarter", 4), collapse = " & "), " \\\\"),
  paste0("Observations & ", paste(sapply(m, function(x) big(x$nobs)), collapse = " & "), " \\\\"),
  "\\bottomrule", "\\end{tabular}"), "ta3_post2008.tex")
