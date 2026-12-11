# =============================================================================
#  02_build_disagreement_panel.R -- DERIVED PANEL (built once, read by many).
#
#  Aggregates the manager belief panel to the stock-quarter level: the cross-
#  manager dispersion of perceived alpha (belief dispersion), of its idiosyncratic
#  and factor components, and of the managers' first-impression returns and earnings
#  forecasts; plus analyst-forecast dispersion, the recent return, and the trading
#  outcomes (next-quarter turnover and dollar volume, forward realized volatility).
#  Kept to stock-quarters held by at least MIN_MGR managers (so dispersion is
#  measurable).
#
#  Output: derived/disagreement_panel{_A|_B}.parquet (one file per universe, see
#  00_setup.R). Under the A and B universes a stock-quarter's managers include
#  those with the stock in their zero-weight universe (held = FALSE), so belief
#  dispersion is measured over holders and recent sellers alike; n_mgr counts
#  them all and n_mgr_held the current holders.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
cat(sprintf("02_build_disagreement_panel: building the stock-quarter disagreement panel (%s) ...\n", UNIV_LABEL))

mb <- read_deriv("manager_belief_panel",
                 c("manager", "permno", "yq", "held", "alpha_static", "alpha_idio", "alpha_fac",
                   "ret_mgr", "ret_mgr1", "fe_mgr", "ret_rec", "mgr_first_ever"))

# ONE ROW PER MANAGER: a manager solo-running several concurrent funds holds the
# stock in each book with the same first impression; averaging their beliefs
# first prevents duplicate rows from padding the manager count and mechanically
# deflating the first-impression dispersion.
mb <- mb[, .(alpha_static = mean(alpha_static, na.rm = TRUE),
             alpha_idio   = mean(alpha_idio,   na.rm = TRUE),
             alpha_fac    = mean(alpha_fac,    na.rm = TRUE),
             held = any(held),                                   # holds it in at least one book
             ret_mgr = first(ret_mgr), ret_mgr1 = first(ret_mgr1), fe_mgr = first(fe_mgr),
             ret_rec = first(ret_rec), mgr_first_ever = min(mgr_first_ever)),
         by = .(manager, permno, yq)]
mb[, za := zscore(alpha_static), by = yq]                # standardize beliefs within quarter
mb[, za_id := zscore(alpha_idio), by = yq]
mb[, za_fc := zscore(alpha_fac), by = yq]
mb[, seasoned := (yq - mgr_first_ever) >= 4L]            # anchor window fully realized by t
mb[, seasoned1 := (yq - mgr_first_ever) >= 5L]           # first full year (q0+1..q0+4) realized by t

agg <- mb[, .(belief_disp    = sd(za,   na.rm = TRUE),   # cross-manager disagreement
              disp_idio      = sd(za_id, na.rm = TRUE),
              disp_fac       = sd(za_fc, na.rm = TRUE),
              first_ret_disp = sd(ret_mgr, na.rm = TRUE), # dispersion in first-purchase experience
              first_ret_disp_ssn = sd(ret_mgr[seasoned], na.rm = TRUE), # seasoned anchors only
              n_mgr_ssn      = sum(seasoned & !is.na(ret_mgr)),
              first_ret_disp_y1 = sd(ret_mgr1[seasoned1], na.rm = TRUE), # first-full-year definition, predetermined
              n_mgr_y1       = sum(seasoned1 & !is.na(ret_mgr1)),
              first_eps_disp = sd(fe_mgr,  na.rm = TRUE),
              mean_alpha     = mean(za, na.rm = TRUE),
              recent_ret     = mean(ret_rec, na.rm = TRUE),
              n_mgr          = uniqueN(manager),
              n_mgr_held     = uniqueN(manager[held])),
          by = .(permno, yq)][n_mgr >= MIN_MGR & is.finite(belief_disp)]

# analyst forecast dispersion, size, realized volatility, next-quarter trading
agg <- merge(agg, read_panel("ibes_signals", c("permno", "yq", "DISP")), by = c("permno", "yq"), all.x = TRUE)
setnames(agg, "DISP", "analyst_disp")
agg <- merge(agg, read_panel("stock_qret", c("permno", "yq", "logme")), by = c("permno", "yq"), all.x = TRUE)
agg <- merge(agg, read_panel("stock_rvol", c("permno", "yq", "rvol_fwd", "rvol_trail")), by = c("permno", "yq"), all.x = TRUE)
to <- read_panel("stock_turnover", c("permno", "yq", "turnover", "qdvol"))
to[, lturn := log(pmin(pmax(turnover, 1e-4), 200))]; to[, ldvol := log1p(qdvol)]
agg <- merge(agg, to[, .(permno, yq = yq - 1L, lturn_next = lturn, ldvol_next = ldvol, qdvol_next = qdvol)],
             by = c("permno", "yq"), all.x = TRUE)
agg <- merge(agg, to[, .(permno, yq, turnover, qdvol)], by = c("permno", "yq"), all.x = TRUE)  # contemporaneous, for scope

out_name <- deriv_name("disagreement_panel")
arrow::write_parquet(agg, file.path(DERIV_DIR, paste0(out_name, ".parquet")))
cat(sprintf("02_build_disagreement_panel done: %s stock-quarters (>= %d managers) -> derived/%s.parquet\n",
            format(nrow(agg), big.mark = ","), MIN_MGR, out_name))
