# =============================================================================
#  main_04_timing.R -- Table tab:timing: the anchor is set at entry dates
#  the manager did not choose.
#   A. Inherited positions dated by the manager's arrival (solo arrivals; the fund
#      held the stock the quarter before): the return after arrival, alone, against
#      the return after the fund's own purchase, against the return before arrival,
#      and on held positions only.
#   B. Entries timed by fund flows: the first-impression loading by tercile of the
#      fund's net flow in the entry quarter (derived/fund_flows), and the
#      interaction with an entry-quarter inflow of at least ten per cent.
#   C. Month-dated entries: CRSP portfolios reporting monthly (entries 2010Q3-2023Q2); the
#      entry month is the first CRSP report with a positive holding; the paper's
#      quarterly window, the twelve months after the entry month, and the paper
#      window split at the entry month. Writes derived/monthdated_sample.parquet.
#  Stock x quarter FE throughout; the selected universe. Emits t14_timing.tex.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
r4 <- build_r4f(); CL <- ~ permno + yq
ap <- load_universe(r4 = r4)
P  <- primacy_sample(ap)

## ---- A. inherited positions, arrival-dated -------------------------------------
mfq <- read_mgr("manager_fund_quarter", c("fundno","yq","manager","mgr_start_yq")); mfq[, fundno := as.integer(fundno)]
solo <- mfq[, .(nm = uniqueN(manager)), by = .(fundno, yq)][mfq, on = .(fundno, yq)][nm == 1L]
arr <- unique(solo[is.finite(mgr_start_yq), .(fundno, manager, a = mgr_start_yq)])
held_pre <- merge(ap[held == TRUE, .(fundno = as.integer(fundno), yq, permno)], arr[, .(fundno, manager, a, yq = a - 1L)], by = c("fundno","yq"))
inh <- unique(held_pre[, .(fundno, manager, permno, a)])
E <- ap[, .(fundno = as.integer(fundno), yq, permno, z_alpha, held, first_ever)][unique(inh[, .(fundno, permno)]), on = .(fundno, permno)]
E <- merge(E, solo[, .(fundno, yq, manager)], by = c("fundno","yq")); E <- merge(E, inh, by = c("fundno","manager","permno"))
E <- E[yq >= a + 4L]
E <- merge(E, r4[, .(permno, a = yq, r_arr = r4f)], by = c("permno","a"), all.x = TRUE)
E <- merge(E, r4[, .(permno, first_ever = yq, r_fund = r4f)], by = c("permno","first_ever"), all.x = TRUE)
E <- merge(E, r4[, .(permno, a = yq + 4L, r_pre = r4f)], by = c("permno","a"), all.x = TRUE)
E[, `:=`(zarr = zscore(r_arr), zfund = zscore(r_fund), zpre = zscore(r_pre)), by = yq]
E1 <- E[is.finite(zarr) & is.finite(zfund) & is.finite(z_alpha)]
a1 <- feols(z_alpha ~ zarr | permno^yq, E1, cluster = CL)
a2 <- feols(z_alpha ~ zarr + zfund | permno^yq, E1, cluster = CL)
a3 <- feols(z_alpha ~ zarr + zpre | permno^yq, E1[is.finite(zpre)], cluster = CL)
a4 <- feols(z_alpha ~ zarr | permno^yq, E1[held == TRUE], cluster = CL)
cat(sprintf("A: arrival %+.4f (t %.1f) | race arrival %+.4f fund %+.4f | before %+.4f (t %.1f) | held %+.4f  N=%s / %s\n",
            coef(a1)["zarr"], tval(a1,"zarr"), coef(a2)["zarr"], coef(a2)["zfund"], coef(a3)["zpre"], tval(a3,"zpre"), coef(a4)["zarr"], big(a1$nobs), big(a4$nobs)))

## ---- B. entries timed by flows -------------------------------------------------
fl <- read_deriv("fund_flows")[, .(fundno, first_ever = yq, flow_entry = flow)]
P[, fundno := as.integer(fundno)]; PB <- merge(P, fl, by = c("fundno","first_ever"))
PB[, fl_t := { q <- quantile(flow_entry, c(1/3, 2/3), na.rm = TRUE); fifelse(flow_entry <= q[1], "Outflow", fifelse(flow_entry <= q[2], "Middle", "Inflow")) }, by = first_ever]
bm <- lapply(c("Outflow","Middle","Inflow"), function(g) feols(z_alpha ~ zf | permno^yq, PB[fl_t == g], cluster = CL)); names(bm) <- c("Outflow","Middle","Inflow")
PB[, big_in := as.integer(flow_entry >= 0.10)]
b4 <- feols(z_alpha ~ zf * big_in | permno^yq, PB, cluster = CL)
cat(sprintf("B: outflow %+.4f | middle %+.4f | inflow %+.4f | big_in %+.4f (t %.1f) | interaction %+.4f (t %.1f)\n",
            coef(bm$Outflow)["zf"], coef(bm$Middle)["zf"], coef(bm$Inflow)["zf"],
            coef(b4)["big_in"], tval(b4,"big_in"), coef(b4)["zf:big_in"], tval(b4,"zf:big_in")))

## ---- C. month-dated entries -----------------------------------------------------
pm <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "crsp_mf/crsp_portno_map.parquet")))[, .(crsp_fundno = as.integer(crsp_fundno), crsp_portno = as.integer(crsp_portno))]
l1 <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "mflinks/mflink1.parquet")))[, .(crsp_fundno = as.integer(crsp_fundno), wficn = as.integer(wficn))]
l2 <- setDT(arrow::read_parquet(file.path(DATA_ROOT, "mflinks/mflink2.parquet"), col_select = c("wficn","fundno","fdate")))
l2[, `:=`(wficn = as.integer(wficn), fundno = as.integer(fundno), fdate = as.Date(fdate))]
l2 <- l2[fdate >= as.Date("2009-01-01"), .N, by = .(wficn, fundno)][order(-N)][, .SD[1], by = wficn]
pw <- merge(unique(pm), l1, by = "crsp_fundno")[, .N, by = .(crsp_portno, wficn)][order(-N)][, .SD[1], by = crsp_portno]
pf <- merge(pw, l2[, .(wficn, fundno)], by = "wficn")[, .(crsp_portno, fundno)]
rep <- read_panel("crspmf_report_months"); rep[, crsp_portno := as.integer(crsp_portno)]; rep[, yr := ym %/% 12]
cov <- rep[, .(n_m = uniqueN(ym)), by = .(crsp_portno, yr)]; first_rep <- rep[, .(ym_start = min(ym)), by = crsp_portno]
ent <- read_panel("crspmf_pair_entries")[, .(crsp_portno = as.integer(crsp_portno), permno = as.integer(permno), ym_first, ym_last)]
ent <- merge(ent, pf, by = "crsp_portno"); ent <- merge(ent, first_rep, by = "crsp_portno")
fe <- unique(P[, .(fundno, permno, first_ever)])[first_ever >= 2010L*4L+2L & first_ever <= 2023L*4L+1L]
ent <- merge(ent, fe, by = c("fundno","permno"))
ent[, q0_ym_start := (first_ever %/% 4L) * 12L + (first_ever %% 4L) * 3L]; ent[, q0_ym_end := q0_ym_start + 2L]
ent <- merge(ent, cov[, .(crsp_portno, yr, n_m_entry = n_m)], by = "crsp_portno", allow.cartesian = TRUE)[yr == q0_ym_start %/% 12L]
ent <- ent[n_m_entry >= 10L & ym_start <= q0_ym_start - 3L]
n_cand <- nrow(ent); sh_in <- ent[, mean(ym_first >= q0_ym_start & ym_first <= q0_ym_end)]; sh_near <- ent[, mean(ym_first >= q0_ym_start - 1L & ym_first <= q0_ym_end + 1L)]
ent <- ent[ym_first >= q0_ym_start & ym_first <= q0_ym_end]; ent[, m0 := ym_first]; ent[, id := .I]
pos <- 100 * prop.table(table(factor(ent$m0 - ent$q0_ym_start, levels = 0:2)))
mr <- read_panel("crsp_monthly_logret")[, .(permno = as.integer(permno), ym = as.integer(ym), lr)]
win <- function(a, b) { q <- ent[, .(id, permno, a = a, b = b)][a <= b]
  r <- mr[q, on = .(permno, ym >= a, ym <= b), .(s = sum(lr), n = .N), by = .EACHI][, .(id = q$id, s, n)]
  r[n < (q$b - q$a + 1L), s := NA_real_]; out <- rep(NA_real_, nrow(ent)); out[r$id] <- r$s; out[ent$id[a > b]] <- 0; out }
ent[, r_month12 := win(m0 + 1L, m0 + 12L)]; ent[, r_pre := win(q0_ym_start, m0 - 1L)]; ent[, r_post := win(m0, q0_ym_start + 11L)]
arrow::write_parquet(ent[, .(fundno, permno, first_ever, m0, r_month12, r_pre, r_post)], file.path(DERIV_DIR, "monthdated_sample.parquet"))
D <- merge(ap[, .(fundno = as.integer(fundno), yq, permno, first_ever, first4, z_alpha, held)], ent[, .(fundno, permno, first_ever, r_month12, r_pre, r_post)], by = c("fundno","permno","first_ever"))
D <- D[yq >= first_ever + 5L & is.finite(z_alpha)]
D[, `:=`(zf = zscore(first4), zm = zscore(r_month12), zpre = zscore(r_pre), zpost = zscore(r_post)), by = yq]
c1 <- feols(z_alpha ~ zf | permno^yq, D[is.finite(zf)], cluster = CL)
c2 <- feols(z_alpha ~ zm | permno^yq, D[is.finite(zm)], cluster = CL)
c3 <- feols(z_alpha ~ zpre + zpost | permno^yq, D[is.finite(zpre) & is.finite(zpost)], cluster = CL)
cat(sprintf("C: candidates %s, inside q0 %.1f%% (near %.1f%%), pairs %s funds %s | paper %+.4f | month-dated %+.4f | before %+.4f after %+.4f\n",
            big(n_cand), 100 * sh_in, 100 * sh_near, big(uniqueN(D[, .(fundno, permno)])), big(uniqueN(D$fundno)),
            coef(c1)["zf"], coef(c2)["zm"], coef(c3)["zpre"], coef(c3)["zpost"]))
saveRDS(list(n_cand = n_cand, sh_in = sh_in, sh_near = sh_near, pos = pos, n_pairs = uniqueN(D[, .(fundno, permno)]), n_funds = uniqueN(D$fundno)),
        file.path(dirname(TAB_DIR), "monthdated_stats.rds"))

## ---- LaTeX fragment --------------------------------------------------------------
EOL <- " \\\\"
tr <- function(label, cells) paste0(paste(c(label, cells), collapse = " & "), EOL)
cf <- function(m, v) c(fmt_num(coef(m)[v]) %+% stars(tval(m, v)), sprintf("(%s)", fmt_num(tval(m, v), 2)))
cc <- function(ms, v) { x <- lapply(ms, function(m) if (is.null(m)) c("", "") else cf(m, v))
  list(sapply(x, `[`, 1), sapply(x, `[`, 2)) }
blk <- function(label, ms, v) { x <- cc(ms, v); c(tr(label, x[[1]]), tr("", x[[2]])) }
SXQ <- "Stock $\\times$ quarter"; SMP <- if (UNIVERSE == "HELD") "Held" else "Held + zeros"
tex <- c("\\begin{tabular}{lcccc}", "\\toprule",
  "\\multicolumn{5}{l}{\\textbf{Panel A: Inherited positions, experience dated by the manager's arrival}} \\\\",
  tr("", sprintf("(%d)", 1:4)), tr("Sample", c(SMP, SMP, SMP, "Held")), "\\midrule",
  blk("Return after arrival", list(a1, a2, a3, a4), "zarr"),
  blk("Return after the fund's purchase", list(NULL, a2, NULL, NULL), "zfund"),
  blk("Return before arrival", list(NULL, NULL, a3, NULL), "zpre"),
  "\\midrule", tr("Fixed effects", rep(SXQ, 4)),
  tr("Observations", big(c(a1$nobs, a2$nobs, a3$nobs, a4$nobs))),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{5}{l}{\\textbf{Panel B: Entries timed by fund flows}} \\\\",
  tr("", sprintf("(%d)", 1:4)),
  tr("Entry-quarter flow", c("Outflow tercile", "Middle tercile", "Inflow tercile", "All terciles")), "\\midrule",
  blk("First-impression return", list(bm$Outflow, bm$Middle, bm$Inflow, b4), "zf"),
  blk("Inflow $\\geq 10\\%$", list(NULL, NULL, NULL, b4), "big_in"),
  blk("First-impression return $\\times$ inflow $\\geq 10\\%$", list(NULL, NULL, NULL, b4), "zf:big_in"),
  "\\midrule", tr("Fixed effects", rep(SXQ, 4)),
  tr("Observations", big(c(bm$Outflow$nobs, bm$Middle$nobs, bm$Inflow$nobs, b4$nobs))),
  "\\midrule[\\heavyrulewidth]",
  "\\multicolumn{5}{l}{\\textbf{Panel C: Month-dated entries}} \\\\",
  tr("", c("(1)", "(2)", "(3)", "")), "\\midrule",
  blk("Baseline window ($q_0$ to $q_0+3$)", list(c1, NULL, NULL, NULL), "zf"),
  blk("Twelve months after the entry month", list(NULL, c2, NULL, NULL), "zm"),
  blk("Baseline-window months before entry", list(NULL, NULL, c3, NULL), "zpre"),
  blk("Baseline-window months from entry on", list(NULL, NULL, c3, NULL), "zpost"),
  "\\midrule", tr("Fixed effects", c(rep(SXQ, 3), "")),
  tr("Observations", c(big(c(c1$nobs, c2$nobs, c3$nobs)), "")),
  "\\bottomrule", "\\end{tabular}")
cat(sprintf("Panel C sample: %s fund-stock pairs, %s funds (stated in the table note)\n",
            big(uniqueN(D[, .(fundno, permno)])), big(uniqueN(D$fundno))))
writeLines(c("% label: tab:timing", tex), file.path(TAB_DIR, "t14_timing.tex"))
cat("-> t14_timing.tex\n")
