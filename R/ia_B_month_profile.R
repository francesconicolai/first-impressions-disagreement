# =============================================================================
#  ia_B_month_profile.R -- Internet Appendix: the months around the entry month.
#  Month-dated entries (CRSP monthly reporters, entry quarters 2010Q3-2023Q2; the
#  construction of main_04_timing.R, Panel C): the loading of perceived alpha
#  on the returns over six windows relative to the entry month (-3 to -1 through
#  13 to 15; MONTHS_LONG_PRE=1 adds -12 to -7 and -6 to -4, not reported in the
#  paper), entered jointly, with belief dates at least six quarters after the
#  entry quarter; the baseline
#  universe, positive positions, and zero-weight rows; and the paper's four-quarter
#  window split at the entry month. Stock x quarter FE, two-way (stock, quarter)
#  clustering, the primacy scale of Table 4.
#  Needs build/crspmf_report_months, crspmf_pair_entries, crsp_monthly_logret
#  (build/s06_crspmf_monthdated.py, after s05_crspmf_monthdated_pull.py).
#  Emits ta43_months.tex (label tab:months) and fa_month_profile.pdf (fig:months).
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
CL <- ~ permno + yq
ap <- load_universe(r4 = build_r4f()); P <- primacy_sample(ap)
pm <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "crsp_mf/crsp_portno_map.parquet")))[, .(crsp_fundno = as.integer(crsp_fundno), crsp_portno = as.integer(crsp_portno))]
l1 <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "mflinks/mflink1.parquet")))[, .(crsp_fundno = as.integer(crsp_fundno), wficn = as.integer(wficn))]
l2 <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "mflinks/mflink2.parquet"), col_select = c("wficn","fundno","fdate")))
l2[, `:=`(wficn = as.integer(wficn), fundno = as.integer(fundno), fdate = as.Date(fdate))]
l2 <- l2[fdate >= as.Date("2009-01-01"), .N, by = .(wficn, fundno)][order(-N)][, .SD[1], by = wficn]
pw <- merge(unique(pm), l1, by = "crsp_fundno")[, .N, by = .(crsp_portno, wficn)][order(-N)][, .SD[1], by = crsp_portno]
pf <- merge(pw, l2[, .(wficn, fundno)], by = "wficn")[, .(crsp_portno, fundno)]
rep <- read_panel("crspmf_report_months"); rep[, crsp_portno := as.integer(crsp_portno)]; rep[, yr := ym %/% 12]
covm <- rep[, .(n_m = uniqueN(ym)), by = .(crsp_portno, yr)]; first_rep <- rep[, .(ym_start = min(ym)), by = crsp_portno]
ent <- read_panel("crspmf_pair_entries")[, .(crsp_portno = as.integer(crsp_portno), permno = as.integer(permno), ym_first, ym_last)]
ent <- merge(merge(ent, pf, by = "crsp_portno"), first_rep, by = "crsp_portno")
fe <- unique(P[, .(fundno = as.integer(fundno), permno, first_ever)])[first_ever >= 2010L*4L+2L & first_ever <= 2023L*4L+1L]
ent <- merge(ent, fe, by = c("fundno","permno"))
ent[, q0_ym_start := (first_ever %/% 4L) * 12L + (first_ever %% 4L) * 3L]; ent[, q0_ym_end := q0_ym_start + 2L]
ent <- merge(ent, covm[, .(crsp_portno, yr, n_m_entry = n_m)], by = "crsp_portno", allow.cartesian = TRUE)[yr == q0_ym_start %/% 12L]
ent <- ent[n_m_entry >= 10L & ym_start <= q0_ym_start - 3L]
ent <- ent[ym_first >= q0_ym_start & ym_first <= q0_ym_end]; ent[, m0 := ym_first]; ent[, id := .I]
mr <- read_panel("crsp_monthly_logret")[, .(permno = as.integer(permno), ym = as.integer(ym), lr)]
win <- function(a, b) { q <- ent[, .(id, permno, a = a, b = b)][a <= b]
  r <- mr[q, on = .(permno, ym >= a, ym <= b), .(s = sum(lr), n = .N), by = .EACHI][, .(id = q$id, s, n)]
  r[n < (q$b - q$a + 1L), s := NA_real_]; out <- rep(NA_real_, nrow(ent)); out[r$id] <- r$s; out[ent$id[a > b]] <- 0; out }
ent[, `:=`(r_pre12 = win(m0 - 12L, m0 - 7L), r_pre6 = win(m0 - 6L, m0 - 4L), r_pre3 = win(m0 - 3L, m0 - 1L),
           r_w1 = win(m0, m0 + 2L), r_w2 = win(m0 + 3L, m0 + 5L), r_w3 = win(m0 + 6L, m0 + 8L), r_w4 = win(m0 + 9L, m0 + 11L), r_p15 = win(m0 + 12L, m0 + 14L),
           r_pre = win(q0_ym_start, m0 - 1L), r_post = win(m0, q0_ym_start + 11L))]
LONG <- Sys.getenv("MONTHS_LONG_PRE", "0") == "1"   # 1 adds -12 to -7 and -6 to -4 (not reported in the paper)
vv <- c(if (LONG) c("r_pre12","r_pre6"), "r_pre3","r_w1","r_w2","r_w3","r_w4","r_p15")
labs_w <- c(if (LONG) c("-12 to -7","-6 to -4"), "-3 to -1","1 to 3","4 to 6","7 to 9","10 to 12","13 to 15")
hdr_w <- c(if (LONG) c("$-12$ to $-7$","$-6$ to $-4$"), "$-3$ to $-1$","1 to 3","4 to 6","7 to 9","10 to 12","13 to 15")
k <- length(vv); h <- k / 2; npre <- if (LONG) 3L else 1L
M <- merge(ap[, .(fundno = as.integer(fundno), yq, permno, first_ever, z_alpha, held)], ent[, c("fundno","permno","first_ever", vv, "r_pre", "r_post"), with = FALSE],
           by = c("fundno","permno","first_ever"))[yq >= first_ever + 6L & is.finite(z_alpha)]
for (v in c(vv, "r_pre", "r_post")) M[, (paste0("z_", v)) := zscore(get(v)), by = yq]
Mm <- M[Reduce(`&`, lapply(paste0("z_", vv), function(v) is.finite(M[[v]])))]
fm <- as.formula(paste("z_alpha ~", paste0("z_", vv, collapse = " + "), "| permno^yq"))
mA <- feols(fm, Mm, cluster = CL); mH <- feols(fm, Mm[held == TRUE], cluster = CL)
mZ <- if (UNIVERSE == "HELD") NULL else feols(fm, Mm[held == FALSE], cluster = CL)
mS <- feols(z_alpha ~ z_r_pre + z_r_post | permno^yq, M[is.finite(z_r_pre) & is.finite(z_r_post)], cluster = CL)
n_pairs <- uniqueN(Mm[, .(fundno, permno)]); n_funds <- uniqueN(Mm$fundno)
cat(sprintf("a43: months sample %s rows, %s pairs, %s funds | split: before %+.4f (t %.2f), from entry on %+.4f (t %.2f), N %s\n",
            big(mA$nobs), big(n_pairs), big(n_funds), coef(mS)["z_r_pre"], tval(mS, "z_r_pre"), coef(mS)["z_r_post"], tval(mS, "z_r_post"), big(mS$nobs)))
cat(sprintf("a43: %s\n", paste(sprintf("%s %+.4f (t %.2f)", vv, coef(mA)[paste0("z_", vv)], tval(mA, paste0("z_", vv))), collapse = " | ")))
## fragment
cc <- function(m, v) { t <- tval(m, v); c(paste0(fmt_num(coef(m)[v]), stars(t)), sprintf("(%s)", fmt_num(t, 1))) }
row2 <- function(m, lab) { if (is.null(m)) return(NULL); x <- lapply(paste0("z_", vv), function(v) cc(m, v))
  c(sprintf("%s & %s & %s \\\\", lab, paste(sapply(x, `[`, 1), collapse = " & "), big(m$nobs)),
    sprintf(" & %s & \\\\", paste(sapply(x, `[`, 2), collapse = " & "))) }
sp <- cc(mS, "z_r_pre"); so <- cc(mS, "z_r_post")
tex <- c(sprintf("\\begin{tabular}{l%s}", strrep("c", k + 1)), "\\toprule",
  sprintf(" & %s & \\\\", paste(sprintf("(%d)", 1:k), collapse = " & ")),
  sprintf("Months relative to the entry month & %s & Observations \\\\", paste(hdr_w, collapse = " & ")), "\\midrule",
  row2(mA, if (UNIVERSE == "HELD") "Held positions" else "Held + zeros"), if (UNIVERSE != "HELD") row2(mH, "Held positions"), row2(mZ, "Zero positions"),
  "\\midrule",
  sprintf("Paper window split at the entry month & \\multicolumn{%d}{c}{Before the entry month} & \\multicolumn{%d}{c}{From the entry month on} & \\\\", h, h),
  sprintf("%s & \\multicolumn{%d}{c}{%s} & \\multicolumn{%d}{c}{%s} & %s \\\\", if (UNIVERSE == "HELD") "Held positions" else "Held + zeros", h, sp[1], h, so[1], big(mS$nobs)),
  sprintf(" & \\multicolumn{%d}{c}{%s} & \\multicolumn{%d}{c}{%s} & \\\\", h, sp[2], h, so[2]),
  "\\midrule", sprintf("Fixed effects & \\multicolumn{%d}{c}{Stock $\\times$ quarter} & \\\\", k), "\\bottomrule", "\\end{tabular}")
writeLines(c("% label: tab:months", sprintf("%% pairs %s, funds %s", big(n_pairs), big(n_funds)), tex), file.path(TAB_DIR, "ta43_months.tex"))
## figure
prof <- as.data.table(coeftable(mA), keep.rownames = "term"); setnames(prof, c("term","b","se","t","p"))
prof[, window := factor(term, levels = paste0("z_", vv), labels = labs_w)]
prof[, `:=`(lo = b - 1.96 * se, hi = b + 1.96 * se, x = as.integer(window))]
pg <- ggplot(prof, aes(x, b)) + ref_line() + geom_vline(xintercept = npre + 0.5, colour = REF_COL, linewidth = LW_REF, linetype = "dashed") + estimates(aes(ymin = lo, ymax = hi)) +
  scale_x_continuous(breaks = prof$x, labels = levels(prof$window)) + labs(x = "Months relative to the entry month", y = "Loading of perceived alpha (SD per SD)")
save_fig(pg, if (LONG) "fa_month_profile_long" else "fa_month_profile", w = if (LONG) 7.2 else 6.4, h = 4)
cat("-> ta43_months.tex, fa_month_profile\n")
