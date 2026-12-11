# =============================================================================
#  ia_B_arrival.R -- INTERNET APPENDIX tab:arrival_domain: inherited positions
#  dated by the manager's arrival, by domain and prior ownership.
#
#  scripts/s3_arrival_months_v4.R (universe A, the Table 4 primacy scale of
#  load_universe). Solo arrivals; the fund held the stock the quarter before the
#  manager arrived; belief dates at least four quarters after arrival. The return
#  over the four quarters after arrival, alone and jointly with the four quarters
#  before arrival; coverage and size terciles within the arrival quarter. Stock x
#  quarter FE; two-way (stock, quarter) clustering.
#  Output: output/tables/ta_arrival_domain.tex.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); setFixest_nthreads(2)
t0 <- Sys.time(); CL <- ~ permno + yq
say <- function(...) cat(sprintf("[%5.1f min] ", as.numeric(Sys.time() - t0, units = "mins")), sprintf(...), "\n", sep = "")
RES <- list()
rec <- function(tag, sample, m, vars) for (v in vars) if (v %in% names(coef(m)))
  RES[[length(RES) + 1]] <<- data.table(tag = tag, sample = sample, var = v, b = unname(coef(m)[v]), t = unname(tval(m, v)), N = m$nobs)
cf <- function(m, v) sprintf("%+.4f (t %.1f)", coef(m)[v], tval(m, v))
terc <- function(x) { q <- quantile(x, c(1/3, 2/3), na.rm = TRUE); fifelse(x <= q[1], 1L, fifelse(x <= q[2], 2L, 3L)) }

r4 <- build_r4f()
ap <- load_universe(r4 = r4)
say("universe loaded: %s rows", big(nrow(ap)))

## ---- A. inherited positions, arrival-dated ---------------------------------------------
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
cov <- read_panel("ibes_coverage", c("permno","yq","numest")); E <- merge(E, cov[, .(permno, a = yq, numest)], by = c("permno","a"), all.x = TRUE); E[is.na(numest), numest := 0]
sz  <- read_panel("stock_qret", c("permno","yq","logme")); E <- merge(E, sz[, .(permno, a = yq, logme_a = logme)], by = c("permno","a"), all.x = TRUE)
mb  <- read_deriv("manager_belief_panel", c("manager","permno","mgr_first_ever")); mb <- unique(mb[, .(manager, permno, mgr_first_ever)])[, .(mgr_first_ever = min(mgr_first_ever)), by = .(manager, permno)]
E <- merge(E, mb, by = c("manager","permno"), all.x = TRUE); E[, no_prior := is.na(mgr_first_ever) | mgr_first_ever >= a]
E[, `:=`(cov_t = terc(numest), sz_t = terc(logme_a)), by = a]
E[, `:=`(zarr = zscore(r_arr), zfund = zscore(r_fund), zpre = zscore(r_pre)), by = yq]
E1 <- E[is.finite(zarr) & is.finite(zfund) & is.finite(z_alpha)]
say("arrival-dated sample: %s rows, %s manager-fund-stock triples, %s arrivals; no earlier observed ownership %.1f%% of rows; coverage terciles %s/%s/%s",
    big(nrow(E1)), big(uniqueN(E1[, .(fundno, manager, permno)])), big(uniqueN(E1[, .(fundno, manager)])), 100 * mean(E1$no_prior),
    big(sum(E1$cov_t == 1)), big(sum(E1$cov_t == 2)), big(sum(E1$cov_t == 3)))
one <- function(d, lab) {
  m1 <- feols(z_alpha ~ zarr | permno^yq, d, cluster = CL); m2 <- feols(z_alpha ~ zarr + zpre | permno^yq, d[is.finite(zpre)], cluster = CL)
  rec("arrival", lab, m1, "zarr"); rec("arrival+pre", lab, m2, c("zarr","zpre"))
  say("ARRIVAL [%s]: after arrival %s N=%s | jointly: after %s, before %s N=%s", lab, cf(m1,"zarr"), big(m1$nobs), cf(m2,"zarr"), cf(m2,"zpre"), big(m2$nobs)) }
one(E1, "all")
one(E1[held == TRUE], "held"); one(E1[held == FALSE], "zeros")
one(E1[no_prior == TRUE], "no earlier ownership")
for (k in 1:3) one(E1[cov_t == k], c("low coverage","middle coverage","high coverage")[k])
for (k in 1:3) one(E1[sz_t == k], c("small","middle size","large")[k])
for (k in 1:3) one(E1[no_prior == TRUE & cov_t == k], c("no earlier ownership, low coverage","no earlier ownership, middle coverage","no earlier ownership, high coverage")[k])
## ---- fragment -----------------------------------------------------------------------------
R <- rbindlist(RES)
g <- function(tg, sm, vv, what) { r <- R[tag == tg & sample == sm & var == vv]; if (what == "b") coef_cell(r$b[1], r$t[1]) else t_cell(r$t[1], 1) }
rowA <- function(sm, lab) c(sprintf("%s & %s & %s & %s & %s \\\\", lab, g("arrival", sm, "zarr", "b"), g("arrival+pre", sm, "zarr", "b"),
                                    g("arrival+pre", sm, "zpre", "b"), big(R[tag == "arrival" & sample == sm]$N[1])),
                            sprintf(" & %s & %s & %s & \\\\", g("arrival", sm, "zarr", "t"), g("arrival+pre", sm, "zarr", "t"), g("arrival+pre", sm, "zpre", "t")))
write_fragment("tab:arrival_domain", c("\\begin{tabular}{lcccc}", "\\toprule",
  "& After arrival, alone & After arrival & Before arrival & Observations \\\\", "\\cmidrule(lr){3-4}", "& & \\multicolumn{2}{c}{jointly} & \\\\", "\\midrule",
  "\\multicolumn{5}{l}{\\textbf{Panel A: All inherited positions}} \\\\",
  rowA("all", "All"), rowA("held", "Held positions"), rowA("zeros", "Zero positions"), rowA("no earlier ownership", "No earlier observed ownership of the stock"),
  "\\midrule[\\heavyrulewidth]", "\\multicolumn{5}{l}{\\textbf{Panel B: By analyst coverage at arrival}} \\\\",
  rowA("low coverage", "Low coverage"), rowA("middle coverage", "Middle coverage"), rowA("high coverage", "High coverage"),
  "\\midrule[\\heavyrulewidth]", "\\multicolumn{5}{l}{\\textbf{Panel C: By market capitalisation at arrival}} \\\\",
  rowA("small", "Small"), rowA("middle size", "Middle"), rowA("large", "Large"),
  "\\midrule[\\heavyrulewidth]", "\\multicolumn{5}{l}{\\textbf{Panel D: No earlier observed ownership, by analyst coverage at arrival}} \\\\",
  rowA("no earlier ownership, low coverage", "Low coverage"), rowA("no earlier ownership, middle coverage", "Middle coverage"),
  rowA("no earlier ownership, high coverage", "High coverage"), "\\bottomrule", "\\end{tabular}"), "ta_arrival_domain.tex")
say("done")
