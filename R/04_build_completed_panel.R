# =============================================================================
#  04_build_completed_panel.R -- DERIVED PANEL: completed-history stock-quarters.
#
#  tab:noninfo, tab:announcements, tab:offsetting, tab:mgrtypes Panel B, the
#  summary Panel D, figures f05/f06/f09) use one manager population per
#  stock-quarter: managers with finite static alpha and both components, and
#  both completed return windows (entry year ret_mgr and first full year
#  ret_mgr1, belief date >= mgr_first_ever + 5). Concurrent funds are averaged
#  once per manager; belief, component and history dispersions use exactly the
#  same managers; at least three managers per stock-quarter. Belief and component
#  dispersions are divided by the quarter's cross-manager SD of the manager
#  means (the JFE normalization; within-quarter z-scores are invariant to it).
#  Stock-level characteristics come from the derived disagreement panel.
#
#
#  Output (per universe): derived/completed_stock_quarters{_A|_B|}.parquet  (broad
#  completed aggregate) and derived/disagreement_completed{_A|_B|}.parquet (the
#  aggregate with all stock-level attributes attached; read by the main
#  consequence scripts in place of disagreement_panel).
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
setDTthreads(2); setFixest_nthreads(2)
cat(sprintf("completed panel (%s)\n", UNIV_LABEL))

cols <- c("manager","permno","yq","held","alpha_static","alpha_idio","alpha_fac",
          "ret_mgr","ret_mgr1","fe_mgr","ret_rec","mgr_first_ever")
m <- read_deriv("manager_belief_panel", cols)
input_rows <- nrow(m)
m <- m[is.finite(alpha_static) & is.finite(alpha_idio) & is.finite(alpha_fac) &
       is.finite(ret_mgr) & is.finite(ret_mgr1) & yq >= mgr_first_ever + 5L]
completed_rows <- nrow(m)
stopifnot(max(abs(m$alpha_static - m$alpha_idio - m$alpha_fac)) < 1e-10)
m <- m[, .(a = mean(alpha_static), i = mean(alpha_idio), f = mean(alpha_fac), held = any(held),
           r0 = first(ret_mgr), r1 = first(ret_mgr1), eps = first(fe_mgr), rec = first(ret_rec)),
       by = .(manager, permno, yq)]
stopifnot(!anyDuplicated(m, by = c("manager","permno","yq")))
scales <- m[, .(alpha_sd = sd(a), idio_sd = sd(i), factor_sd = sd(f)), by = yq]
d <- m[, .(belief_disp = sd(a), disp_idio = sd(i), disp_fac = sd(f),
           first_ret_disp = sd(r0), first_ret_disp_y1 = sd(r1), first_eps_disp = sd(eps, na.rm = TRUE),
           n_eps = sum(is.finite(eps)), recent_ret = first(rec), n_mgr = .N, n_mgr_held = sum(held),
           raw_sd = sd(a), raw_v_factor = var(f), raw_v_idio = var(i), raw_twice_cov = 2 * cov(f, i)),
       by = .(permno, yq)][n_mgr >= 3L]
d[, `:=`(first_ret_disp_ssn = first_ret_disp, n_mgr_ssn = n_mgr, n_mgr_y1 = n_mgr)]
cat(sprintf("  fund rows %s -> completed %s -> manager rows %s -> stock-quarters %s\n",
            big(input_rows), big(completed_rows), big(nrow(m)), big(nrow(d))))
rm(m); gc()

stock <- read_deriv("disagreement_panel", c("permno","yq","analyst_disp","logme","rvol_fwd","rvol_trail",
                                            "lturn_next","ldvol_next","qdvol_next","turnover","qdvol"))
d <- merge(d, stock, by = c("permno","yq"), all.x = TRUE)
stopifnot(!anyDuplicated(d, by = c("permno","yq")))
d <- merge(d, scales, by = "yq")
d[, `:=`(belief_disp = belief_disp / alpha_sd, disp_idio = disp_idio / idio_sd, disp_fac = disp_fac / factor_sd)]
setcolorder(d, c("permno","yq"))
sfx <- UNIV_SUFFIX
arrow::write_parquet(d, file.path(DERIV_DIR, paste0("completed_stock_quarters", sfx, ".parquet")))

# the consequence scripts' panel: completed aggregate + all stock-level attributes
original <- read_deriv("disagreement_panel")
attrs <- setdiff(names(original), c(names(d), "first_ret_disp_ssn", "n_mgr_ssn", "n_mgr_y1"))
matched <- merge(d, original[, c("permno","yq", attrs), with = FALSE], by = c("permno","yq"), all.x = TRUE)
matched[, `:=`(first_ret_disp_ssn = first_ret_disp, n_mgr_ssn = n_mgr, n_mgr_y1 = n_mgr)]
arrow::write_parquet(matched, file.path(DERIV_DIR, paste0("disagreement_completed", sfx, ".parquet")))
cat(sprintf("-> completed_stock_quarters%s.parquet, disagreement_completed%s.parquet (%s stock-quarters, %s manager rows)\n",
            sfx, sfx, big(nrow(d)), big(sum(d$n_mgr))))
