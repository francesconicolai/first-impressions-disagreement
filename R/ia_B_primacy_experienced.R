# =============================================================================
#  ia_B_primacy_experienced.R -- the first impression is experienced, dated, and
#  durable (tab:primexp and fig:persistence).
#
#   TABLE ta8_primacy_experienced.tex (tab:primexp), baseline universe (held
#   positions plus eligible zeros), predetermined four-quarter window, stock x
#   quarter fixed effects:
#     (1) baseline (Table 4, column 1);
#     (2) fund-stock positions held continuously through the first-impression
#         window (the first spell reaches first_ever + 3); a zero row qualifies
#         when its first spell did, so the later belief date need not be held;
#     (3) PLACEBO: first-purchase dates permuted across funds within each stock
#         (fixed points allowed), draw 1 of 10,000 (seed s for draw s). Completion
#         eligibility and the positive-position alpha scaling are recomputed for
#         every draw; draws 2..N use the native sufficient-statistics kernel
#         ia_B_primacy_permutation.cpp (identical coefficient to fixest).
#   FIGURE fa_primacy_persistence.pdf: the loading by years since first purchase,
#     from a natural-spline interaction and from discrete horizon bins.
#  IAC_PLACEBO_DRAWS (default 10000) sets the number of placebo draws; 1 runs only
#  the tabulated draw. Draws are written to output/primacy_placebo_draws.csv.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
suppressPackageStartupMessages(library(splines))
NPLAC <- as.integer(Sys.getenv("IAC_PLACEBO_DRAWS", "10000"))   # draw s uses set.seed(s): the first 1,000 are the earlier run

r4 <- build_r4f()
ap <- read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held"))
sq <- read_panel("stock_qret",  c("permno","yq","logme"))
ap <- merge(ap, sq, by = c("permno","yq"))
ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
ap <- add_first_impression(ap, r4)
ap <- ap[!is.na(first4) & !is.na(rec4)]

# continuous holding: the first spell (spell_id at first_ever) must reach first_ever+3
av2 <- read_panel("active_panel", c("fundno","permno","yq","spell_id"))
fe_map <- unique(ap[, .(fundno, permno, first_ever)])
fe_map <- merge(fe_map, av2, by.x = c("fundno","permno","first_ever"), by.y = c("fundno","permno","yq"), all.x = TRUE)
span <- av2[, .(smax = max(yq)), by = .(fundno, permno, spell_id)]; rm(av2); gc()
fe_map <- merge(fe_map, span, by = c("fundno","permno","spell_id"), all.x = TRUE)
fe_map[, cont4 := !is.na(smax) & smax >= first_ever + 3L]
ap <- merge(ap, fe_map[, .(fundno, permno, cont4)], by = c("fundno","permno"), all.x = TRUE); rm(fe_map, span); gc()

prep <- function(d) {
  std_alpha(d); d[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  d[, z_first4 := zscore(first4), by = yq]; d[, z_rec := zscore(rec4), by = yq]; d }
FML <- z_alpha ~ z_first4 + z_rec + logme + logivar | permno^yq
ap4 <- prep(ap[yq >= first_ever + 4L])
mfull <- feols(FML, ap4, cluster = ~ permno + yq)
mcont <- feols(FML, ap4[cont4 == TRUE], cluster = ~ permno + yq)
b0 <- unname(coef(mfull)["z_first4"])

## ---- (3) placebo purchase dates, permuted within stock ------------------------------
ap[, pair_id := .GRP, by = .(fundno, permno)]
fe_u <- unique(ap[, .(pair_id, fundno, permno, first_ever)])
stopifnot(identical(fe_u$pair_id, seq_len(nrow(fe_u))))
stocks <- sort(unique(r4$permno)); nr <- length(stocks); qr0 <- min(r4$yq)
lookup <- rep(NA_real_, nr * (max(r4$yq) - qr0 + 1L))
lookup[match(r4$permno, stocks) + (r4$yq - qr0) * nr] <- r4$r4f
sidx <- match(fe_u$permno, stocks)
draw_dates <- function(s) { set.seed(s); fe_u[, pfe := first_ever[sample.int(.N)], by = permno]
  pf <- fe_u[, .(pair_id, pfe)]; pf[, pf4 := lookup[sidx + (pfe - qr0) * nr]]; pf }
pf <- draw_dates(1L)
d1 <- ap[yq >= pf$pfe[pair_id] + 4L & is.finite(pf$pf4[pair_id]), .(fundno, permno, yq, alpha, ivar, logme, rec4, held, pair_id)]
d1[, first4 := pf$pf4[pair_id]]; d1 <- prep(d1)
mplac1 <- feols(FML, d1, cluster = ~ permno + yq); rm(d1); gc()
plac_b <- c(unname(coef(mplac1)["z_first4"]), rep(NA_real_, max(NPLAC - 1L, 0L)))
if (NPLAC > 1L) {
  cpp <- file.path(PKG_ROOT, "R", "ia_B_primacy_permutation.cpp")
  dll <- file.path(PKG_ROOT, "output", "cache", paste0("v5_iac_primacy_permutation", .Platform$dynlib.ext))
  if (!file.exists(dll)) {
    dir.create(dirname(dll), showWarnings = FALSE, recursive = TRUE)
    gxx <- Sys.getenv("IAC_GXX", "C:/rtools44/x86_64-w64-mingw32.static.posix/bin/g++.exe")
    Sys.setenv(PATH = paste(dirname(gxx), Sys.getenv("PATH"), sep = ";"))
    args <- c("-std=gnu++17", "-O3", "-shared", "-static-libgcc", "-static-libstdc++",
              paste0('-I"', normalizePath(R.home("include"), winslash = "/"), '"'),
              paste0('-I"', system.file("include", package = "Rcpp"), '"'), shQuote(cpp),
              paste0('-L"', normalizePath(file.path(R.home(), "bin/x64"), winslash = "/"), '"'), "-lR", "-o", shQuote(dll))
    stopifnot(system2(gxx, args) == 0L)
  }
  kernel <- getNativeSymbolInfo("cpp_primacy", dyn.load(dll))$address
  ap[, cell_id := .GRP, by = .(permno, yq)]
  cell_q <- unique(ap[, .(cell_id, yq)])[order(cell_id), yq]
  held_ix <- which(ap$held); held_order <- held_ix[order(ap$alpha[held_ix])]
  qmin <- min(ap$yq); nq <- max(ap$yq) - qmin + 1L
  kfit <- function(pf) .Call(kernel, ap$pair_id, ap$cell_id, ap$yq, ap$alpha, ap$held, held_order,
                             pf$pfe, pf$pf4, cell_q, as.integer(qmin), as.integer(nq))
  k1 <- kfit(pf); stopifnot(abs(k1["b"] - plac_b[1]) < 1e-8, k1["n"] == mplac1$nobs)
  for (s in 2:NPLAC) { plac_b[s] <- kfit(draw_dates(s))["b"]
    if (s %% 100L == 0L) { cat(sprintf("placebo draw %d/%d\n", s, NPLAC)); flush.console() } }
}
fwrite(data.table(draw = seq_along(plac_b), b = plac_b), file.path(PKG_ROOT, "output", "primacy_placebo_draws.csv"))
cat(sprintf("baseline %+.4f | continuous %+.4f (%.1f%% of rows) | placebo draw 1 %+.5f (t %.2f) N=%s\n",
    b0, coef(mcont)["z_first4"], 100 * mean(ap4$cont4 == TRUE, na.rm = TRUE), plac_b[1], tval(mplac1, "z_first4"), big(mplac1$nobs)))
if (NPLAC > 1L) cat(sprintf("placebo over %d draws: mean %+.5f sd %.5f max %+.5f | draws at or above the baseline %d | one-sided p = %.4f\n",
    NPLAC, mean(plac_b), sd(plac_b), max(plac_b), sum(plac_b >= b0), (1 + sum(plac_b >= b0)) / (NPLAC + 1)))

m <- list(mfull, mcont, mplac1)
write_fragment("tab:primexp", c(
  "\\begin{tabular}{lccc}", "\\toprule", " & (1) & (2) & (3) \\\\",
  "Specification & Baseline & \\shortstack{Held full first-\\\\impression window} & \\shortstack{Placebo\\\\purchase date} \\\\",
  "\\midrule",
  paste0("First-impression return & ", paste(sapply(m, function(x) coef_cell(coef(x)["z_first4"], tval(x, "z_first4"))), collapse = " & "), " \\\\"),
  paste0(" & ", paste(sapply(m, function(x) t_cell(tval(x, "z_first4"))), collapse = " & "), " \\\\"),
  "\\midrule",
  paste0("Fixed effects & ", paste(rep("Stock $\\times$ quarter", 3), collapse = " & "), " \\\\"),
  paste0("Observations & ", paste(sapply(m, function(x) big(x$nobs)), collapse = " & "), " \\\\"),
  "\\bottomrule", "\\end{tabular}"), "ta8_primacy_experienced.tex")

## ---- persistence: first-impression loading over the belief horizon ----------------
ap4[, hy := (yq - first_ever) / 4]
Bsp <- ns(ap4$hy, df = 4)
for (j in 1:4) ap4[, (paste0("B", j)) := Bsp[, j]]
mh <- feols(z_alpha ~ z_first4 + B1 + B2 + B3 + B4 + z_first4:B1 + z_first4:B2 + z_first4:B3 + z_first4:B4 +
            z_rec + logme + logivar | permno^yq, ap4, cluster = ~ permno + yq)
idx <- c("z_first4", sprintf("z_first4:B%d", 1:4))
bb  <- coef(mh)[idx]; Vv <- vcov(mh)[idx, idx]
gx  <- seq(1, 15, 0.2); Xg <- cbind(1, predict(Bsp, gx))
me  <- as.numeric(Xg %*% bb); se <- sqrt(rowSums((Xg %*% Vv) * Xg))
figp <- data.table(x = gx, b = me, lo = me - 1.96 * se, hi = me + 1.96 * se)
cat(sprintf("persistence (smooth): 1y %+.4f | 2.4y %+.4f | 3y %+.4f | 6y %+.4f | 10y %+.4f | 15y %+.4f | max %+.4f at %.1fy\n",
    figp$b[figp$x == 1], figp$b[abs(figp$x - 2.4) < 1e-6], figp$b[figp$x == 3], figp$b[figp$x == 6], figp$b[figp$x == 10],
    figp$b[abs(figp$x - 15) < 1e-6], max(figp$b), figp$x[which.max(figp$b)]))
BK <- c(4, 8, 12, 16, 24, 32, 44, 64, Inf)
ap4[, hbi := findInterval(yq - first_ever, BK)]
ap4[, hb  := factor(hbi, levels = 1:(length(BK) - 1), labels = paste0("h", 1:(length(BK) - 1)))]
mb <- feols(z_alpha ~ hb + i(hb, z_first4) + z_rec + logme + logivar | permno^yq, ap4, cluster = ~ permno + yq)
ctb <- coeftable(mb); nmb <- rownames(ctb)
midb <- ap4[!is.na(hb), .(midy = mean(hy)), by = hb][order(hb)]
figb <- rbindlist(lapply(1:(length(BK) - 1), function(k) {
  rr <- nmb[(grepl(paste0("h", k, ":"), nmb, fixed = TRUE) | grepl(paste0("h", k, "::"), nmb, fixed = TRUE)) & grepl("z_first4", nmb)]
  if (length(rr) != 1) return(NULL)
  data.table(k = k, b = ctb[rr, "Estimate"], se = ctb[rr, "Std. Error"]) }))
figb <- merge(figb, midb[, .(k = as.integer(sub("h", "", hb)), midy)], by = "k")
figb[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
figb <- figb[midy <= 15]
fwrite(figp, file.path(FIG_DIR, "fa_primacy_persistence_smooth.csv")); fwrite(figb, file.path(FIG_DIR, "fa_primacy_persistence_bins.csv"))
p <- ggplot() +
  ref_line(0) +
  ci_band(data = figp, mapping = aes(x, ymin = lo, ymax = hi)) +
  geom_line(data = figp, aes(x, b), colour = PAL[["navy"]], linewidth = LW_SERIES) +
  estimates(data = figb, mapping = aes(midy, b, ymin = lo, ymax = hi), colour = PAL[["red"]]) +
  scale_x_continuous(breaks = seq(2, 14, 2)) +
  labs(x = "Years since first purchase", y = "First-impression loading (per SD)")
save_fig(p, "fa_primacy_persistence", w = 7, h = 4.2)
cat("-> ta8_primacy_experienced.tex, fa_primacy_persistence.{pdf,png}\n")
