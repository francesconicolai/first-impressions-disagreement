# =============================================================================
#  main_07_mgrtypes.R -- Table tab:mgrtypes: managers differ in how they anchor.
#
#  Sample: the completed solo-manager panel of tab:disagorigin (manager belief
#  panel, Option A; finite static alpha and components, completed entry-year and
#  first-full-year windows, belief date >= mgr_first_ever + 5), concurrent funds
#  averaged once per manager. Belief = perceived alpha / its cross-manager SD in
#  the quarter; first impression = the manager's career-first four-quarter
#  return, standardized within quarter.
#  Panel A: theta_m = slope of the belief on the first impression after removing
#  stock-quarter means (cells >= 2 managers), estimated separately on odd- and
#  even-permno stocks (>= 40 rows and 10 stocks per half); quintiles of the
#  one-half loading, re-estimated on the other half (both directions pooled);
#  the signed row multiplies the first impression by the sign of the other-half
#  loading. Column 2 also removes manager-by-quarter means (two-way demeaning).
#  Clustering by manager and stock.
#  Panel B: anchor dispersion = SD across a stock-quarter's managers (>= 3 with a
#  cross-fitted theta) of theta_m(other half) x z(r_M); regressions on the
#  tab:disagorigin common sample (main_08_disagorigin.R) with quarter or stock
#  and quarter FE, stock and quarter clustering; share rows = raw-unit slope of
#  anchor dispersion (heterogeneous or common theta) on first-impression
#  dispersion over the raw slope of belief dispersion.
#
#  Output: output/tables/t_mgrtypes.tex, output/figures/f_mgrtypes.{pdf,png},
#          output/figures/fa_primacy_recency.{pdf,png},
#          output/v5_main/mgrtypes_{panelA,panelB}.csv
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)
OUTD <- file.path(PKG_ROOT, "output", paste0("v5_main", OUT_SUFFIX)); dir.create(OUTD, showWarnings = FALSE)
cs <- file.path(DERIV_DIR, paste0("disagorigin_common_sample", UNIV_SUFFIX, ".parquet"))
if (!file.exists(cs)) stop("run main_08_disagorigin.R first")

cm <- read_deriv("manager_belief_panel", c("manager","permno","yq","alpha_static","alpha_idio","alpha_fac","ret_mgr","ret_mgr1","ret_rec","mgr_first_ever"))
cm <- cm[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) &
         is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
z <- cm[, .(a = mean(alpha_static), r0 = first(ret_mgr), rec = first(ret_rec)), by = .(manager, permno, yq)]; rm(cm); gc()
z[, `:=`(as = a / sd(a), zf = zscore(r0)), by = yq]
z[, n_cell := .N, by = .(permno, yq)]
CL <- ~ manager + permno

## ---- Panel A -------------------------------------------------------------------
w <- z[n_cell >= 2]; w[, half := permno %% 2L]
thetas <- function(w, hcol = "half") w[, { vx <- sum(fd^2); if (.N >= 40 && uniqueN(permno) >= 10 && vx > 0) list(theta = sum(ad * fd) / vx) }, by = c("manager", hcol)]
time_corr <- function(w) {
  w[, yq_med := median(yq), by = manager]
  w[, half_t := as.integer(yq > yq_med)]
  et <- thetas(w, "half_t")
  bt <- dcast(et, manager ~ half_t, value.var = "theta"); setnames(bt, c("manager","t0","t1"))
  bt <- bt[is.finite(t0) & is.finite(t1)]
  cor(bt$t0, bt$t1)
}
heldout <- function(w, est) {
  bb <- dcast(est, manager ~ half, value.var = "theta"); setnames(bb, c("manager","t0","t1")); bb <- bb[is.finite(t0) & is.finite(t1)]
  x <- merge(w, est[, .(manager, half = 1L - half, th_x = theta)], by = c("manager","half"))
  qb <- quantile(est$theta, 0:5 / 5); x[, qx := cut(th_x, qb, include.lowest = TRUE, labels = FALSE)]
  mq <- lapply(1:5, function(k) feols(ad ~ fd, x[qx == k], cluster = CL))
  x15 <- x[qx %in% c(1, 5)]; x15[, fd5 := fd * (qx == 5)]
  md <- feols(ad ~ fd + fd5, x15, cluster = CL)
  x[, fd_s := fd * sign(th_x)]
  list(q = mq, d = md, s = feols(ad ~ fd_s, x, cluster = CL), c = feols(ad ~ fd, x, cluster = CL),
       corr = cor(bb$t0, bb$t1), tcorr = time_corr(w),
       neg = mean(bb$t0 < 0 & bb$t1 < 0), pos = mean(bb$t0 > 0 & bb$t1 > 0), nm = nrow(bb),
       th_all = c(bb$t0, bb$t1))
}
w[, `:=`(ad = as - mean(as), fd = zf - mean(zf)), by = .(permno, yq)]
est1 <- thetas(w); A1 <- heldout(w, est1)
w[, mq := paste(manager, yq)]
w2 <- w[, n_mq := .N, by = mq][n_mq >= 2]
dm <- fixest::demean(as.matrix(w2[, .(as, zf)]), list(w2$permno * 10000L + w2$yq, w2$mq))
w2[, `:=`(ad = dm[, 1], fd = dm[, 2])]
A2 <- heldout(w2, thetas(w2)); rm(w, w2, dm); gc()
two <- function(label, m1, m2, v) { r1 <- cf_cells(list(m1, m2), v); r2 <- t_cells(list(m1, m2), v)
  c(trow(label, r1), trow("", r2)) }
qlab <- c("Quintile 1 (most negative $\\theta_m$ on the other half)", "Quintile 2", "Quintile 3", "Quintile 4",
          "Quintile 5 (most positive $\\theta_m$ on the other half)")
panelA <- c(
  "\\multicolumn{3}{l}{\\textbf{Panel A: First-impression loading on held-out stocks, by manager type}} \\\\",
  num_head(2), trow("", c("Stock $\\times$ quarter", "$+$ Manager $\\times$ quarter")), "\\midrule",
  unlist(lapply(1:5, function(k) two(qlab[k], A1$q[[k]], A2$q[[k]], "fd"))),
  two("Quintile 5 $-$ quintile 1", A1$d, A2$d, "fd5"),
  "\\addlinespace",
  two("First impression signed by the other-half type", A1$s, A2$s, "fd_s"),
  two("Pooled loading, same observations", A1$c, A2$c, "fd"),
  "\\addlinespace",
  trow("Split-half correlation of $\\theta_m$ (odd vs.\\ even stocks)", sprintf("%.3f", c(A1$corr, A2$corr))),
  trow("Split-half correlation of $\\theta_m$ (early vs.\\ late career)", sprintf("%.3f", c(A1$tcorr, A2$tcorr))),
  trow("Share of managers negative on both halves", sprintf("%.3f", c(A1$neg, A2$neg))),
  trow("Share of managers positive on both halves", sprintf("%.3f", c(A1$pos, A2$pos))),
  trow("Managers with $\\theta_m$ on both halves", big(c(A1$nm, A2$nm))),
  trow("Observations", big(c(nobs(A1$c), nobs(A2$c)))))
fwrite(rbindlist(lapply(list(A1, A2), function(A) data.table(
  row = c(paste0("Q", 1:5), "Q5-Q1", "signed", "pooled"),
  b = c(sapply(A$q, function(m) coef(m)["fd"]), coef(A$d)["fd5"], coef(A$s)["fd_s"], coef(A$c)["fd"]),
  t = c(sapply(A$q, function(m) tval(m, "fd")), tval(A$d, "fd5"), tval(A$s, "fd_s"), tval(A$c, "fd")))), idcol = "column"),
  file.path(OUTD, "mgrtypes_panelA.csv"))

## ---- Panel B -------------------------------------------------------------------
w <- z[n_cell >= 2]
w[, `:=`(ad = as - mean(as), fd = zf - mean(zf)), by = .(permno, yq)]
w[, half := permno %% 2L]
est <- w[, { vx <- sum(fd^2); if (.N >= 40 && uniqueN(permno) >= 10 && vx > 0) list(theta = sum(ad * fd) / vx) else list(theta = NA_real_) },
         by = .(manager, half)][is.finite(theta)]
rm(w); gc()
z[, half := permno %% 2L]
z <- merge(z, est[, .(manager, half = 1L - half, th_x = theta)], by = c("manager","half"), all.x = TRUE)
thbar <- mean(est$theta)
z[, p := th_x * zf]
D <- as.data.table(arrow::read_parquet(cs, col_select = c("permno","yq","z_belief_disp","z_first_ret_disp")))
q <- z[, .(bd = sd(as), fdisp = sd(zf),
           th_sd = if (sum(is.finite(th_x)) >= 3) sd(th_x, na.rm = TRUE) else NA_real_,
           AD = if (sum(is.finite(p)) >= 3) sd(p, na.rm = TRUE) else NA_real_,
           AD_common = thbar * sd(zf), nm = .N), by = .(permno, yq)][nm >= 3]
q <- merge(q, D, by = c("permno","yq"))
q[, `:=`(z_AD = zscore(AD), z_th_sd = zscore(th_sd)), by = yq]
qa <- q[is.finite(z_AD) & is.finite(z_th_sd)]
PB <- lapply(c("yq", "permno + yq"), function(fe) {
  f <- function(y, x) feols(as.formula(sprintf("%s ~ %s | %s", y, x, fe)), qa, cluster = ~ permno + yq)
  list(m1 = f("z_belief_disp", "z_first_ret_disp"),
       m2 = f("z_belief_disp", "z_th_sd"),
       m3 = f("z_belief_disp", "z_AD"),
       m4 = f("z_belief_disp", "z_first_ret_disp + z_AD"),
       m5 = f("bd", "fdisp"), m6 = f("AD", "fdisp"), m7 = f("AD_common", "fdisp")) })
g <- function(k) lapply(PB, `[[`, k)
wr2 <- function(k) trow("\\quad Within $R^2$", vapply(g(k), function(m) sprintf("%.3f", fitstat(m, "wr2")$wr2), ""))
share <- function(k) vapply(PB, function(P) sprintf("%.1f\\%%", 100 * coef(P[[k]])["fdisp"] / coef(P$m5)["fdisp"]), "")
panelB <- c(
  "\\multicolumn{3}{l}{\\textbf{Panel B: Belief dispersion, first-impression dispersion, and anchor dispersion}} \\\\",
  trow("", c("Quarter FE", "Stock and quarter FE")), "\\midrule",
  coef_rows("First-impression dispersion alone", g("m1"), "z_first_ret_disp"), wr2("m1"),
  coef_rows("Sensitivity dispersion alone", g("m2"), "z_th_sd"), wr2("m2"),
  coef_rows("Anchor dispersion alone", g("m3"), "z_AD"), wr2("m3"),
  coef_rows("Joint: first-impression dispersion", g("m4"), "z_first_ret_disp"),
  coef_rows("Joint: anchor dispersion", g("m4"), "z_AD"), wr2("m4"),
  "\\addlinespace",
  trow("Share of the raw slope reproduced by anchor dispersion", share("m6")),
  trow("Share reproduced with a common loading", share("m7")),
  trow("Stock-quarter observations", big(vapply(g("m1"), nobs, numeric(1)))))
fwrite(rbindlist(lapply(seq_along(PB), function(j) rbindlist(lapply(names(PB[[j]]), function(k) {
  ct <- coeftable(PB[[j]][[k]]); data.table(fe = j, model = k, term = rownames(ct), b = ct[, 1], t = ct[, 3],
                                          N = nobs(PB[[j]][[k]]), wr2 = fitstat(PB[[j]][[k]], "wr2")$wr2) })))),
  file.path(OUTD, "mgrtypes_panelB.csv"))

lines <- c("\\begin{tabular}{lcc}", "\\toprule", panelA, "\\midrule[\\heavyrulewidth]", panelB, "\\bottomrule", "\\end{tabular}")
write_fragment("tab:mgrtypes", lines, "t_mgrtypes.tex")

## ---- Figure: f_mgrtypes (two-panel heterogeneity exhibit) ----------------------
suppressPackageStartupMessages(library(patchwork))
th_df <- data.table(theta = A1$th_all)
mu_th <- mean(th_df$theta); sd_th <- sd(th_df$theta)
pA <- ggplot(th_df[theta >= -0.55 & theta <= 0.55], aes(x = theta)) +
  geom_histogram(aes(y = after_stat(density)), bins = 44, fill = PAL[["navy"]], alpha = 0.22, colour = NA) +
  geom_density(colour = PAL[["navy"]], linewidth = LW_SERIES) +
  geom_vline(xintercept = 0, colour = REF_COL, linewidth = LW_REF, linetype = "dashed") +
  geom_vline(xintercept = mu_th, colour = PAL[["red"]], linewidth = 0.7) +
  scale_x_continuous(limits = c(-0.55, 0.55), breaks = seq(-0.4, 0.4, by = 0.2)) +
  labs(title = "A. Distribution of manager sensitivities",
       x = expression("Estimated sensitivity " * theta[m]), y = "Density") +
  theme_paper(base_size = 10.5) +
  theme(plot.title = element_text(size = 10.5, face = "bold", margin = margin(b = 6)))

qdf <- rbindlist(list(
  data.table(q = 1:5, spec = "Stock x quarter FE",
             b  = sapply(A1$q, function(m) coef(m)["fd"]),
             se = sapply(A1$q, function(m) se(m)["fd"])),
  data.table(q = 1:5, spec = "+ Manager x quarter FE",
             b  = sapply(A2$q, function(m) coef(m)["fd"]),
             se = sapply(A2$q, function(m) se(m)["fd"]))
))
qdf[, spec := factor(spec, levels = c("Stock x quarter FE", "+ Manager x quarter FE"))]
qdf[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se)]
pB <- ggplot(qdf, aes(x = q, y = b, colour = spec, fill = spec, linetype = spec)) +
  ref_line(0) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = CI_ALPHA, colour = NA) +
  geom_line(linewidth = LW_SERIES) +
  geom_point(size = PT_SERIES) +
  scale_colour_manual(values = c("Stock x quarter FE" = PAL[["navy"]], "+ Manager x quarter FE" = PAL[["red"]])) +
  scale_fill_manual(values   = c("Stock x quarter FE" = PAL[["navy"]], "+ Manager x quarter FE" = PAL[["red"]])) +
  scale_linetype_manual(values = c("Stock x quarter FE" = "solid", "+ Manager x quarter FE" = "dashed")) +
  scale_x_continuous(breaks = 1:5, labels = paste0("Q", 1:5)) +
  labs(title = "B. Held-out loading by sensitivity quintile",
       x = expression("Other-half " * theta[m] * " quintile"),
       y = "Held-out first-impression loading") +
  theme_paper(base_size = 10.5) +
  theme(plot.title = element_text(size = 10.5, face = "bold", margin = margin(b = 6)),
        legend.position = c(0.03, 0.95), legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", colour = NA))

fig <- pA + pB + plot_layout(widths = c(1, 1.05))
save_fig(fig, "f_mgrtypes", w = 7.4, h = 3.5)
cat("-> f_mgrtypes.{pdf,png}\n")

## ---- Appendix Figure: fa_primacy_recency (primacy vs recency dispersion) -------
zr_dt <- z[is.finite(rec)]
zr_dt[, zr := zscore(rec), by = yq]
dm_r <- fixest::demean(as.matrix(zr_dt[, .(as, zr)]), list(zr_dt$permno, zr_dt$yq))
zr_dt[, `:=`(ad_sq = dm_r[, 1], rd_sq = dm_r[, 2])]
er <- zr_dt[, { vx <- sum(rd_sq^2); if (.N >= 40 && uniqueN(permno) >= 10 && vx > 0) list(phi = sum(ad_sq * rd_sq) / vx) }, by = .(manager, half)]
br <- dcast(er, manager ~ half, value.var = "phi"); setnames(br, c("manager","r0","r1")); br <- br[is.finite(r0) & is.finite(r1)]
# Early vs late career recency correlation (Quarter FE)
zr_dt[, `:=`(ad_q = as - mean(as), rd_q = zr - mean(zr)), by = yq]
zr_dt[, yq_med := median(yq), by = manager]; zr_dt[, half_t := as.integer(yq > yq_med)]
ert <- zr_dt[, { vx <- sum(rd_q^2); if (.N >= 40 && uniqueN(permno) >= 10 && vx > 0) list(phi = sum(ad_q * rd_q) / vx) }, by = .(manager, half_t)]
brt <- dcast(ert, manager ~ half_t, value.var = "phi"); setnames(brt, c("manager","r0","r1")); brt <- brt[is.finite(r0) & is.finite(r1)]
bp_m <- dcast(est, manager ~ half, value.var = "theta"); setnames(bp_m, c("manager","p0","p1")); bp_m <- bp_m[is.finite(p0) & is.finite(p1)]
both_pr <- merge(bp_m[, .(manager, th = 0.5 * (p0 + p1))], br[, .(manager, ph = 0.5 * (r0 + r1))], by = "manager")
cat(sprintf("Primacy vs Recency: corr(theta_m, phi_m) = %.3f (N=%d) | recency early/late corr = %.3f\n",
            cor(both_pr$th, both_pr$ph), nrow(both_pr), cor(brt$r0, brt$r1)))
zr_dt <- merge(zr_dt, er[, .(manager, half = 1L - half, phi_x = phi)], by = c("manager","half"), all.x = TRUE)
zr_dt[, `:=`(p_prim = th_x * zf, p_rec = phi_x * zr)]
qr <- zr_dt[, if (sum(is.finite(p_prim)) >= 3 && sum(is.finite(p_rec)) >= 3) list(
  ad_prim = sd(p_prim, na.rm = TRUE), ad_rec = sd(p_rec, na.rm = TRUE), nm = .N
), by = .(permno, yq)][nm >= 3]
qr <- merge(qr, D[, .(permno, yq, z_belief_disp)], by = c("permno","yq"))
qr[, `:=`(z_prim = zscore(ad_prim), z_rec = zscore(ad_rec)), by = yq]
qr <- qr[is.finite(z_prim) & is.finite(z_rec)]
m_pr <- feols(z_belief_disp ~ z_prim | permno + yq, qr, cluster = ~ permno + yq)
m_rc <- feols(z_belief_disp ~ z_rec  | permno + yq, qr, cluster = ~ permno + yq)
cat(sprintf("Implied disp (within stock): primacy b=%.3f wR2=%.4f mean=%.3f | recency b=%.3f wR2=%.4f mean=%.3f\n",
            coef(m_pr)[1], fitstat(m_pr,"wr2")$wr2, mean(qr$ad_prim),
            coef(m_rc)[1], fitstat(m_rc,"wr2")$wr2, mean(qr$ad_rec)))
dfA_pr <- rbindlist(list(
  data.table(val = c(bp_m$p0, bp_m$p1), series = "Primacy"),
  data.table(val = c(br$r0, br$r1),     series = "Recency")
))
dfA_pr[, series := factor(series, levels = c("Primacy", "Recency"))]
pPR_A <- ggplot(dfA_pr[val >= -0.55 & val <= 0.55], aes(x = val, colour = series, fill = series, linetype = series)) +
  geom_vline(xintercept = 0, colour = REF_COL, linewidth = LW_REF, linetype = "dotted") +
  geom_density(alpha = 0.14, linewidth = LW_SERIES) +
  scale_colour_manual(values = c("Primacy" = PAL[["navy"]], "Recency" = PAL[["red"]])) +
  scale_fill_manual(values   = c("Primacy" = PAL[["navy"]], "Recency" = PAL[["red"]])) +
  scale_linetype_manual(values = c("Primacy" = "solid", "Recency" = "dashed")) +
  scale_x_continuous(limits = c(-0.55, 0.55), breaks = seq(-0.4, 0.4, by = 0.2)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "A. Manager sensitivities", x = "Estimated manager sensitivity", y = "Density") +
  theme_paper(base_size = 10.5) +
  theme(plot.title = element_text(size = 10.5, face = "bold", margin = margin(b = 6)))
dfB_pr <- rbindlist(list(
  data.table(val = qr$ad_prim, series = "Primacy"),
  data.table(val = qr$ad_rec,  series = "Recency")
))
dfB_pr[, series := factor(series, levels = c("Primacy", "Recency"))]
pPR_B <- ggplot(dfB_pr[val <= 0.45], aes(x = val, colour = series, fill = series, linetype = series)) +
  geom_density(alpha = 0.14, linewidth = LW_SERIES) +
  geom_vline(xintercept = mean(qr$ad_prim), colour = PAL[["navy"]], linewidth = 0.55, linetype = "solid") +
  geom_vline(xintercept = mean(qr$ad_rec),  colour = PAL[["red"]],  linewidth = 0.55, linetype = "dashed") +
  scale_colour_manual(values = c("Primacy" = PAL[["navy"]], "Recency" = PAL[["red"]])) +
  scale_fill_manual(values   = c("Primacy" = PAL[["navy"]], "Recency" = PAL[["red"]])) +
  scale_linetype_manual(values = c("Primacy" = "solid", "Recency" = "dashed")) +
  scale_x_continuous(limits = c(0, 0.45), breaks = seq(0, 0.4, by = 0.1)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "B. Implied cross-manager dispersion", x = "Cross-manager SD (stock-quarter)", y = "Density") +
  theme_paper(base_size = 10.5) +
  theme(plot.title = element_text(size = 10.5, face = "bold", margin = margin(b = 6)))
fig_pr <- (pPR_A + pPR_B) +
  plot_layout(widths = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "center", legend.title = element_blank())
save_fig(fig_pr, "fa_primacy_recency", w = 7.4, h = 3.6)
cat("-> fa_primacy_recency.{pdf,png}\n")
