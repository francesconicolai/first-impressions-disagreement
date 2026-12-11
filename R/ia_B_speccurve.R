# =============================================================================
#  ia_B_speccurve.R -- Specification curve for the first-impression loading
#  (fig:speccurve, output/figures/fa2b_primacy_speccurve.pdf).
#
#  336 cells = 2 beliefs x 7 holdings screens (those of tab:a2c_holdings) x
#  2 windows (4 or 8 quarters, predetermined) x 3 winsorizations (0.5/99.5, 1/99,
#  none) x 4 clusterings (stock+quarter, stock, quarter, fund), all with stock x
#  quarter fixed effects (the log size, log idiosyncratic variance and trailing
#  return controls are stock-quarter level and absorbed), baseline universe (held
#  positions plus eligible zeros), alpha winsorized and scaled on positive
#  positions.
#   Static belief: alpha_panel_A; the screen is applied before the fund's first
#   Inertia-free belief: the stored-speed GP panel with eligible zeros (zero aim
#     weights) and genuine prior fund reports (derived/gp_alpha_A_999 from
#     07_build_gp_speed_panels.R); first-purchase dates come from the complete static held
#     history under the same screen (
#  The grid is saved to output/figures/fa2b_speccurve_grid.csv.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
stopifnot(UNIVERSE == "A")
set.seed(42)
r4 <- build_r4f()
sq <- read_panel("stock_qret", c("permno","yq","logme"))
SCREEN <- list("10-499"=c(10,499), "50-499"=c(50,499), "100-499"=c(100,499),
               "200-499"=c(200,499), "10-599"=c(10,599), "10-699"=c(10,699), "10-999"=c(10,999))
WINS   <- list("0.5/99.5"=c(.005,.995), "none"=c(0,1), "1/99"=c(.01,.99))
WINDOW <- c("first4","first8")
CLUS   <- list("stock+quarter"=~permno+yq, "stock"=~permno, "quarter"=~yq, "fund"=~fundno)
res <- list()
# per-(belief, screen) checkpoints, so an interrupted run resumes where it stopped
CK <- file.path(PKG_ROOT, "output", "cache", "speccurve"); dir.create(CK, showWarnings = FALSE, recursive = TRUE)
ck_file <- function(bel, sc) file.path(CK, sprintf("%s_%s.csv", bel, sc))
if (nzchar(Sys.getenv("FORCE_BUILD"))) unlink(list.files(CK, full.names = TRUE))
cells <- function(m, bel, sc, wn, win) rbindlist(lapply(names(CLUS), function(cn) {
  ct <- coeftable(m, cluster = CLUS[[cn]])
  data.table(belief = bel, screen = sc, winsor = wn, window = win, controls = "+size,ivar", cluster = cn,
             b = ct["zfirst","Estimate"], se = ct["zfirst","Std. Error"], t = ct["zfirst","t value"], n = m$nobs) }))

## ---- static cells ------------------------------------------------------------------
raw <- NULL
for (sc in names(SCREEN)) {
  if (file.exists(ck_file("static", sc))) { res[[length(res) + 1L]] <- fread(ck_file("static", sc)); next }
  if (is.null(raw)) raw <- merge(read_panel("alpha_panel", c("fundno","yq","permno","alpha","ivar","n_holdings","held")), sq, by = c("permno","yq"))
  r0 <- length(res)
  d0 <- raw[n_holdings %between% SCREEN[[sc]] & !is.na(alpha) & !is.na(ivar) & !is.na(logme)]
  d0 <- add_first_impression(d0, r4)
  d0 <- d0[!is.na(first4) & !is.na(rec4)]
  d0[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]
  d0[, c("ivar","n_holdings") := NULL]
  for (win in WINDOW) {
    Kw <- if (win == "first4") 4L else 8L
    ds <- d0[yq >= first_ever + Kw]
    if (win == "first8") ds <- ds[!is.na(first8)]
    ds[, zr := zscore(rec4), by = yq]
    ds[, zfirst := zscore(if (win == "first4") first4 else first8), by = yq]
    for (wn in names(WINS)) {
      qs <- quantile(ds$alpha[ds$held], WINS[[wn]], na.rm = TRUE); ac <- pmin(pmax(ds$alpha, qs[1]), qs[2])
      ds[, z_alpha := (ac - mean(ac[held])) / sd(ac[held])]
      m <- feols(z_alpha ~ zfirst + zr + logme + logivar | permno^yq, ds, cluster = ~ permno + yq, mem.clean = TRUE)
      res[[length(res) + 1L]] <- cells(m, "static", sc, wn, win); rm(m); gc()
    }
    rm(ds); gc()
  }
  fwrite(rbindlist(res[(r0 + 1L):length(res)]), ck_file("static", sc))
  cat(sprintf("static screen %s done\n", sc)); rm(d0); gc()
}
rm(raw); gc()

## ---- inertia-free cells --------------------------------------------------------------
ext <- file.path(DERIV_DIR, "gp_alpha_A_999")
if (!dir.exists(ext)) stop("run 07_build_gp_speed_panels.R first (derived/gp_alpha_A_999)")
sqr <- merge(sq, r4[, .(permno, yq, rec4 = r4b)], by = c("permno","yq"), all.x = TRUE)
held_hist <- read_panel("alpha_panel", c("fundno","permno","yq","n_holdings","held"))[held == TRUE]
held_hist[, fundno := as.integer(fundno)]
held_hist <- merge(held_hist[, .(fundno, permno, yq, n_holdings)], sqr[is.finite(logme), .(permno, yq)], by = c("permno","yq"))
gfiles <- list.files(ext, "\\.parquet$", full.names = TRUE)
for (sc in names(SCREEN)) {
  if (file.exists(ck_file("GP", sc))) { res[[length(res) + 1L]] <- fread(ck_file("GP", sc)); next }
  r0 <- length(res)
  lim <- SCREEN[[sc]]
  a <- held_hist[n_holdings >= lim[1] & n_holdings <= lim[2], .(first_ever = min(yq)), by = .(fundno, permno)]
  a <- merge(a, r4[, .(permno, first_ever = yq, first4 = r4f, first8 = r8f)], by = c("permno","first_ever"), all.x = TRUE)
  g <- rbindlist(lapply(gfiles, function(f) {
    x <- setDT(arrow::read_parquet(f, col_select = c("fundno","permno","yq","held","alpha","n_holdings")))[n_holdings >= lim[1] & n_holdings <= lim[2]]
    x <- merge(x, a, by = c("fundno","permno")); x <- merge(x, sqr[, .(permno, yq, rec4, logme)], by = c("permno","yq"))
    x[is.finite(alpha) & is.finite(logme) & is.finite(first4) & is.finite(rec4),
      .(fundno, permno, yq, held, alpha, first4, first8, ok4 = yq >= first_ever + 4L, ok8 = is.finite(first8) & yq >= first_ever + 8L)] }))
  rm(a); gc()
  for (win in WINDOW) {
    ds <- if (win == "first4") g[ok4 == TRUE] else g[ok8 == TRUE]
    ds[, zfirst := zscore(get(win)), by = yq]; ds <- ds[is.finite(zfirst)]
    x <- (if (win == "first4") g[ok4 == TRUE & held == TRUE] else g[ok8 == TRUE & held == TRUE])$alpha
    for (wn in names(WINS)) {
      l <- if (wn == "none") range(x) else quantile(x, WINS[[wn]])
      sg <- sd(pmin(l[2], pmax(l[1], x)))
      ds[, y := pmin(l[2], pmax(l[1], alpha)) / sg]
      m <- feols(y ~ zfirst | permno^yq, ds, cluster = ~ permno + yq, mem.clean = TRUE)
      res[[length(res) + 1L]] <- cells(m, "GP", sc, wn, win); rm(m); gc()
    }
    rm(ds, x); gc()
  }
  fwrite(rbindlist(res[(r0 + 1L):length(res)]), ck_file("GP", sc))
  cat(sprintf("GP screen %s done\n", sc)); rm(g); gc()
}

R <- rbindlist(res)
stopifnot(nrow(R) == 336L)
R[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se, sig = abs(t) > 1.96)]
setorder(R, b); R[, rank := .I]
fwrite(R, file.path(FIG_DIR, "fa2b_speccurve_grid.csv"))
base <- R[belief == "static" & screen == "10-499" & winsor == "0.5/99.5" & window == "first4" & cluster == "stock+quarter"]
cat(sprintf("SPEC CURVE: %d specs | %d positive | %d significant at 5%% | min %+.4f median %+.4f max %+.4f | baseline %+.4f\n",
    nrow(R), sum(R$b > 0), sum(R$sig), min(R$b), median(R$b), max(R$b), base$b))
p <- ggplot(R, aes(rank, b, colour = belief)) +
  ref_line(0) +
  geom_linerange(aes(ymin = lo, ymax = hi), alpha = 0.35, linewidth = LW_WHISK) +
  geom_point(size = PT_RANGE) +
  geom_point(data = base, aes(rank, b), colour = PAL[["red"]], size = 2.4, shape = 18) +
  scale_colour_manual(values = c(static = unname(PAL["navy"]), GP = unname(PAL["grey"])), name = "Belief") +
  labs(x = "Specification (sorted by estimate)", y = "First-impression loading (per SD)")
save_fig(p, "fa2b_primacy_speccurve", w = 8, h = 4.8)
cat("-> fa2b_primacy_speccurve.{pdf,png}\n")
