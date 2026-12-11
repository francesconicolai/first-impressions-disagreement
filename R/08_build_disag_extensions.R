# =============================================================================
#  08_build_disag_extensions.R -- panels behind the Internet Appendix disagreement
#  the origin common sample, dispersion statistics of the eligible and of all
#  experienced managers, investment-horizon positions, breadth changes, and
#  offsetting churn with full exits.
#
#  Ports, without change of definition:
#     (completed_stock_quarters, table_common_sample: 355,027 and 285,132
#      stock-quarters in universe A);
#  Histories: entry-year return r0 (purchase quarter and the next three) and
#  first-full-year return r1; both windows end before the belief quarter
#  (yq >= mgr_first_ever + 5). Concurrent funds are averaged once per manager.
#  Both universes are built because the all-experienced-manager registry is the
#  union of the A and HELD registries and horizon types use positive positions.
#  Output: parquet panels in <DERIV_DIR>/v5_iad/.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")
iad_cpp()

MB_COLS <- c("manager","fundno","permno","yq","held","alpha_static","alpha_idio","alpha_fac","logivar",
             "ret_mgr","ret_mgr1","fe_mgr","ret_rec","mgr_first_ever","spell_first_ever")
regs <- list(); popkeys <- list()
for (U in c("A", "HELD")) {
  say("%s: reading the manager belief panel", U)
  m <- iad_read_mb(U, MB_COLS)
  # every registry history is observed career-first ownership; it becomes usable
  # only once both complete windows predate the belief quarter
  reg <- unique(m[is.finite(ret_mgr) & is.finite(ret_mgr1) & is.finite(mgr_first_ever),
                  .(manager, permno, anchor = mgr_first_ever, r0 = ret_mgr, r1 = ret_mgr1)])
  stopifnot(!anyDuplicated(reg, by = c("manager","permno"))); regs[[U]] <- reg; rm(reg)
  if (U == "HELD") {
    pos <- m[held & is.finite(spell_first_ever), .(pos_start = min(spell_first_ever)), by = .(manager, permno, yq)]
    pos[, pos_age := pmax(yq - pos_start, 0L)]
    iad_write(pos, "held_horizon_positions"); rm(pos)
  }
  m <- m[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) & is.finite(ret_mgr) &
         is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
  stopifnot(max(abs(m$alpha_static - m$alpha_idio - m$alpha_fac)) < 1e-10)
  if (U == "A") iad_write(m[, .(manager, fundno, permno, yq, held, alpha_static, ret_mgr)], "completed_fund_managers_A")

  attrs <- unique(m[, .(manager, permno, yq, r0 = ret_mgr, r1 = ret_mgr1, eps = fe_mgr, anchor = mgr_first_ever, rec = ret_rec)])
  stopifnot(!anyDuplicated(attrs, by = c("manager","permno","yq")))
  mm <- m[, .(a = mean(alpha_static), i = mean(alpha_idio), f = mean(alpha_fac), held = max(held), nf = .N), by = .(manager, permno, yq)]
  mm <- merge(mm, attrs, by = c("manager","permno","yq")); rm(attrs)
  sc <- mm[, .(alpha_mean = mean(a), alpha_sd = sd(a)), by = yq]
  mm <- merge(mm, sc, by = "yq"); mm[, za := (a - alpha_mean) / alpha_sd]
  mm[, n_cell := .N, by = .(permno, yq)]; setorder(mm, permno, yq, manager)
  iad_write(mm, paste0("completed_managers_", U))

  g <- m[, .(a = mean(alpha_static), i = mean(alpha_idio), f = mean(alpha_fac), held = any(held),
             r0 = first(ret_mgr), r1 = first(ret_mgr1), eps = first(fe_mgr), rec = first(ret_rec)), by = .(manager, permno, yq)]
  rm(m); gc()
  scales <- g[, .(alpha_sd = sd(a), idio_sd = sd(i), factor_sd = sd(f)), by = yq]
  d <- g[, .(belief_disp = sd(a), disp_idio = sd(i), disp_fac = sd(f),
             first_ret_disp = sd(r0), first_ret_disp_y1 = sd(r1), first_eps_disp = sd(eps, na.rm = TRUE),
             n_eps = sum(is.finite(eps)), recent_ret = first(rec), n_mgr = .N, n_mgr_held = sum(held),
             raw_sd = sd(a), raw_v_factor = var(f), raw_v_idio = var(i), raw_twice_cov = 2 * cov(f, i)), by = .(permno, yq)][n_mgr >= 3L]
  d[, `:=`(first_ret_disp_ssn = first_ret_disp, n_mgr_ssn = n_mgr, n_mgr_y1 = n_mgr)]
  rm(g); gc()
  stock <- setDT(arrow::read_parquet(file.path(DERIV_DIR, paste0("disagreement_panel", if (U == "HELD") "" else "_A", ".parquet")),
    col_select = c("permno","yq","analyst_disp","logme","rvol_fwd","rvol_trail","lturn_next","ldvol_next","qdvol_next","turnover","qdvol")))
  d <- merge(d, stock, by = c("permno","yq"), all.x = TRUE); rm(stock)
  stopifnot(!anyDuplicated(d, by = c("permno","yq")))
  # quarterly manager-alpha normalization (cancels under the within-quarter z-scores)
  d <- merge(d, scales, by = "yq")
  d[, `:=`(belief_disp = belief_disp / alpha_sd, disp_idio = disp_idio / idio_sd, disp_fac = disp_fac / factor_sd)]
  iad_write(d, paste0("completed_stock_quarters_", U))
  say("%s: completed managers %s; completed stock-quarters %s", U, big(nrow(mm)), big(nrow(d)))

  ## origin common sample: every variable of the origin table finite; degenerate quarters removed
  needed <- c("belief_disp","disp_idio","disp_fac","first_ret_disp","first_ret_disp_y1","first_eps_disp","analyst_disp","recent_ret")
  d <- d[Reduce(`&`, lapply(d[, ..needed], is.finite))]
  zv <- setdiff(needed, "recent_ret")
  for (v in zv) d[, (paste0("z_", v)) := zs(get(v)), by = yq]
  d[, labs_recent := zs(abs(recent_ret)), by = yq]
  good <- Reduce(`&`, lapply(d[, c(paste0("z_", zv), "labs_recent"), with = FALSE], is.finite))
  d <- d[good]; setorder(d, permno, yq)
  iad_write(d, paste0("table_common_sample_", U))
  say("%s: origin common sample %s stock-quarters", U, big(nrow(d)))

  ## dispersion statistics of the eligible managers (build_spreads.R)
  e <- mm[n_cell >= 3, .(manager, permno, yq, r0, r1)]; setorder(e, permno, yq, manager)
  n <- e[, .N, by = .(permno, yq)]; v <- iad_spreads(e$r0, e$r1, as.integer(n$N))
  n[, `:=`(sd = v[, 1], var = v[, 2], mad = v[, 3], iqr = v[, 4], gini = v[, 5], sd1 = v[, 6])]
  chk <- e[n[seq_len(min(100, .N)), .(permno, yq)], on = .(permno, yq)][, .(sd_r = sd(r0), mad_r = mean(abs(r0 - median(r0))), iqr_r = IQR(r0)), by = .(permno, yq)]
  chk <- merge(chk, n, by = c("permno","yq")); stopifnot(max(abs(chk$sd - chk$sd_r), abs(chk$mad - chk$mad_r), abs(chk$iqr - chk$iqr_r)) < 1e-12)
  iad_write(n, paste0("eligible_spreads_", U)); popkeys[[U]] <- unique(n[, .(permno, yq)])
  rm(mm, d, e, n, v, chk); gc()
}

## ---- all experienced managers: union registry, active in the quarter, both windows complete
reg <- unique(rbindlist(regs), by = c("manager","permno","anchor","r0","r1")); stopifnot(!anyDuplicated(reg, by = c("manager","permno")))
rm(regs); setkey(reg, manager)
pk <- unique(rbindlist(popkeys)); active <- unique(read_mgr("manager_fund_quarter", c("manager","yq")))
res <- list(); qrs <- sort(unique(pk$yq))
for (j in seq_along(qrs)) {
  q <- qrs[j]
  cand <- reg[active[yq == q, .(manager)], on = "manager", nomatch = 0L, allow.cartesian = TRUE][anchor + 5 <= q & permno %in% pk[yq == q, permno]]
  if (nrow(cand)) { setorderv(cand, c("permno","manager")); z <- cand[, .N, by = permno]
    v <- iad_spreads(cand$r0, cand$r1, as.integer(z$N))
    z[, `:=`(sd = v[, 1], var = v[, 2], mad = v[, 3], iqr = v[, 4], gini = v[, 5], sd1 = v[, 6], yq = q)]; res[[j]] <- z[N >= 3] }
}
broad <- rbindlist(res); setorder(broad, permno, yq); iad_write(broad, "broad_spreads")
say("all-experienced-manager spreads: %s stock-quarters", big(nrow(broad))); rm(reg, res, broad, active, pk); gc()

## ---- investment-horizon types: positive positions, managers with >= 8 observations
p <- iad_read("held_horizon_positions")
hz <- p[, .(horizon = mean(pos_age), n = .N), by = manager][n >= 8L]
p <- p[manager %in% hz$manager]; p[, half := as.integer(yq >= median(yq)), by = manager]
ph <- p[, .(h1 = mean(pos_age[half == 0L]), h2 = mean(pos_age[half == 1L]), n = .N), by = manager][n >= 12 & is.finite(h1) & is.finite(h2)]
hz[, hgrp := as.integer(cut(frank(horizon, ties.method = "first"), quantile(frank(horizon, ties.method = "first"), c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = FALSE))]
hz[, persistence := cor(ph$h1, ph$h2)]; hz[, persistence_managers := nrow(ph)]
iad_write(hz, "manager_horizon_types"); rm(p, ph, hz); gc()

## ---- ownership-breadth changes from positive holdings
al <- setDT(arrow::read_parquet(file.path(BUILD_DIR, "alpha_panel.parquet"), col_select = c("fundno","permno","yq")))
tot <- al[, .(totf = uniqueN(fundno)), by = yq]
brd <- merge(al[, .(nf = uniqueN(fundno)), by = .(permno, yq)], tot, by = "yq"); rm(al, tot); gc()
brd[, breadth := nf / totf]; setorder(brd, permno, yq); brd[, dbreadth := breadth - shift(breadth), by = permno]
brd[, lowbrd := dbreadth <= quantile(dbreadth, .30, na.rm = TRUE), by = yq]
iad_write(brd, "held_breadth"); rm(brd); gc()

## ---- full exits as active trades (build_exits.R) -----------------------------------------
YQ_MAX <- 2024L * 4L + 3L
h <- read_panel("holdings_panel", c("fundno","yq","permno","w","n_holdings","bridge_prev","shares","shrout"))
h <- h[yq <= YQ_MAX]; h[, fundno := as.integer(fundno)]
sq <- read_panel("stock_qret", c("permno","yq","qret"))
setorder(sq, permno, yq); sq[, cgr := cumprod(1 + fifelse(is.na(qret), 0, pmin(pmax(qret, -0.8), 3.0))), by = permno]
cal <- unique(h[, .(fundno, yq)]); setorder(cal, fundno, yq)
cal[, `:=`(next_yq = shift(yq, -1L), next2_yq = shift(yq, -2L)), by = fundno]
h <- merge(h, cal, by = c("fundno","yq"), all.x = TRUE)
h <- merge(h, sq[, .(permno, yq, cgr0 = cgr)], by = c("permno","yq"), all.x = TRUE)
h <- merge(h, sq[, .(permno, next_yq = yq, cgr1 = cgr)], by = c("permno","next_yq"), all.x = TRUE)
h[, w_fwd := w * (cgr1 / cgr0)]; h[, Gself := sum(w_fwd, na.rm = TRUE), by = .(fundno, yq)]
h[, w_pass_next := w_fwd / Gself]; h[, so_prev := shrout * 1000]
cand <- h[!is.na(next_yq) & is.finite(w_pass_next) & w_pass_next > 0,
          .(fundno, permno, yq = next_yq, next2_yq, w_pass_next, dS = -(shares / so_prev))]
held_now <- unique(h[, .(fundno, permno, yq)])
ex <- cand[!held_now, on = .(fundno, permno, yq)]; rm(cand, held_now)
bridged <- unique(h[bridge_prev == TRUE, .(fundno, permno, next2_yq = yq)])
ex <- ex[!bridged, on = .(fundno, permno, next2_yq)]
ex <- ex[sq[!is.na(qret), .(permno, yq)], on = .(permno, yq), nomatch = 0L]
fq <- unique(h[, .(fundno, yq, n_holdings)]); rm(h, bridged); gc()
ex <- merge(ex, fq, by = c("fundno","yq")); ex <- ex[n_holdings %between% c(10L, 499L)]
ex[, active_w := -w_pass_next]; ex[!is.finite(dS), dS := NA_real_]
say("exits: %s full sales to zero in screened fund-quarters", big(nrow(ex)))
iad_write(ex[, .(fundno, yq, permno, active_w, n_holdings, dS)], "exits"); rm(fq, sq, cal); gc()

ap <- read_panel("active_panel", c("fundno","yq","permno","active_w","n_holdings"))[n_holdings >= 10 & n_holdings <= 499]
ap[, fundno := as.integer(fundno)]
ap <- rbind(ap, ex[, .(fundno, yq, permno, active_w, n_holdings)]); rm(ex); gc()
mf <- read_mgr("manager_fund_quarter", c("fundno","yq","manager")); mf[, fundno := as.integer(fundno)]
nf <- mf[, .(nmgrf = uniqueN(manager)), by = .(fundno, yq)][nmgrf == 1L]
solo <- merge(mf, nf[, .(fundno, yq)], by = c("fundno","yq")); rm(mf, nf)
am <- merge(ap, solo, by = c("fundno","yq")); rm(ap, solo); gc()
g <- am[, .(net = sum(active_w), gross = sum(abs(active_w)), nmgr = uniqueN(manager)), by = .(permno, yq)][nmgr >= 3]
g[, offset := gross - abs(net)]; rm(am); gc()
iad_write(g, "offsetting_with_controls_exits")
say("offsetting churn with exits: %s stock-quarters | done", big(nrow(g)))
