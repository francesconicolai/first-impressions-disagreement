# =============================================================================
#  ia_B_factor_decomposition.R -- Internet Appendix: factor decomposition of the
#  first-impression return. The four-quarter entry-window return is split into
#  the four-factor fitted component (the stock's predetermined betas, estimated
#  through the quarter before entry, times the factor returns over the window) and
#  the residual; then the fitted part into market and style (SMB, HML, UMD). The
#  Table 3 column-2 regression on the components, stock x quarter FE, two-way
#  clustered; the selected universe, held only, and zero-weight rows only.
#  Emits ta34_factordecomp.tex (label tab:factordecomp).
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2)
ff <- setDT(arrow::read_parquet(FF_FILE)); ff[, yq := as.integer(year) * 4L + (as.integer(month) - 1L) %/% 3L]
fq <- ff[, .(mktrf = sum(log1p(mktrf)), smb = sum(log1p(smb)), hml = sum(log1p(hml)), umd = sum(log1p(umd))), by = yq]; setorder(fq, yq)
f4 <- fq[, .(yq, mkt4 = frollsum(mktrf, 4, align = "left"), smb4 = frollsum(smb, 4, align = "left"), hml4 = frollsum(hml, 4, align = "left"), umd4 = frollsum(umd, 4, align = "left"))]
fb <- read_panel("factor_betas", c("permno","yq","b_mktrf","b_smb","b_hml","b_umd")); for (b in c("b_mktrf","b_smb","b_hml","b_umd")) fb[, (b) := pmin(pmax(get(b), -4), 4)]
ap <- load_universe(); P <- primacy_sample(ap); rm(ap); gc()
ent <- unique(P[, .(permno, first_ever)])
ent <- merge(ent, fb[, .(permno, first_ever = yq + 1L, b_mktrf, b_smb, b_hml, b_umd)], by = c("permno","first_ever"), all.x = TRUE)
ent <- merge(ent, f4[, .(first_ever = yq, mkt4, smb4, hml4, umd4)], by = "first_ever", all.x = TRUE)
ent[, r_mkt := b_mktrf * mkt4]; ent[, r_style := b_smb * smb4 + b_hml * hml4 + b_umd * umd4]; ent[, r_fit := r_mkt + r_style]
P <- merge(P, ent[, .(permno, first_ever, r_fit, r_mkt, r_style)], by = c("permno","first_ever"), all.x = TRUE)[is.finite(r_fit)]
P[, r_res := first4 - r_fit]
cat(sprintf("corr(total, fitted) %.2f | corr(total, residual) %.2f | fitted variance share %.2f\n", P[, cor(first4, r_fit)], P[, cor(first4, r_res)], P[, var(r_fit) / var(first4)]))
P[, `:=`(zfit = zscore(r_fit), zres = zscore(r_res), zmkt = zscore(r_mkt), zsty = zscore(r_style)), by = yq]
run <- function(d) { m0 <- feols(z_alpha ~ zf | permno^yq, d, cluster = ~ permno + yq); m1 <- feols(z_alpha ~ zfit + zres | permno^yq, d, cluster = ~ permno + yq)
  m2 <- feols(z_alpha ~ zmkt + zsty + zres | permno^yq, d, cluster = ~ permno + yq)
  list(tot = c(coef(m0)["zf"], tval(m0,"zf")), fit = c(coef(m1)["zfit"], tval(m1,"zfit")), res = c(coef(m1)["zres"], tval(m1,"zres")),
       mkt = c(coef(m2)["zmkt"], tval(m2,"zmkt")), sty = c(coef(m2)["zsty"], tval(m2,"zsty")), res2 = c(coef(m2)["zres"], tval(m2,"zres")), n = m1$nobs) }
R <- list(U = run(P), H = run(P[held == TRUE]), Z = if (UNIVERSE == "HELD") NULL else run(P[held == FALSE]))
for (n in names(R)) if (!is.null(R[[n]])) cat(sprintf("%s: total %+.4f | fitted %+.4f (t %.1f) residual %+.4f (t %.1f) | market %+.4f style %+.4f residual %+.4f N=%s\n", n, R[[n]]$tot[1], R[[n]]$fit[1], R[[n]]$fit[2], R[[n]]$res[1], R[[n]]$res[2], R[[n]]$mkt[1], R[[n]]$sty[1], R[[n]]$res2[1], big(R[[n]]$n)))
RR <- R[!sapply(R, is.null)]
# the manuscript's regression block: coefficient row, then the t-statistic row (one decimal)
cc <- function(lab, k) c(sprintf("%s & %s \\\\", lab, paste(sapply(RR, function(r) coef_cell(r[[k]][1], r[[k]][2])), collapse = " & ")),
                        sprintf(" & %s \\\\", paste(sapply(RR, function(r) t_cell(r[[k]][2], 1)), collapse = " & ")))
hdr <- if (UNIVERSE == "HELD") "& Held & Held \\\\" else "& Held + zeros & Held only & Zeros only \\\\"
tex <- c(sprintf("\\begin{tabular}{l%s}", strrep("c", length(RR))), "\\toprule", hdr, "\\midrule",
  cc("Total first-impression return", "tot"), "\\midrule",
  cc("Four-factor fitted component", "fit"), cc("Residual (stock-specific)", "res"), "\\midrule",
  cc("Market component", "mkt"), cc("Style component (SMB, HML, UMD)", "sty"), cc("Residual (stock-specific)", "res2"), "\\midrule",
  sprintf("Observations & %s \\\\", paste(sapply(RR, function(r) big(r$n)), collapse = " & ")),
  "\\bottomrule", "\\end{tabular}")
writeLines(c("% label: tab:factordecomp", tex), file.path(TAB_DIR, "ta34_factordecomp.tex"))
cat("-> ta34_factordecomp.tex\n")
