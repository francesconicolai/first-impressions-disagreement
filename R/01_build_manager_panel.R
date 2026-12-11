# =============================================================================
#  01_build_manager_panel.R -- DERIVED PANEL (built once, read by many).
#
#  The solo-managed manager x stock x quarter belief frame: each individual
#  manager's perceived alpha for each stock they hold, with the three first-
#  purchase dates (the manager's career-first, this fund's first, the current
#  position's entry), the experienced return and earnings forecast at each, the
#  recency controls, and the concurrency / career fields needed to separate
#  sequential moves from concurrent (sub-advisory) books.
#
#  Output: derived/manager_belief_panel{_A|_B}.parquet (one file per universe,
#  see 00_setup.R). Under the A and B universes the frame also carries the
#  manager's zero-weight universe stocks (held = FALSE): their belief is the
#  inverted alpha at w = 0; the purchase dates and the position-entry return are
#  defined from HELD rows only (a zero row has no spell, so spell_first_ever and
#  ret_spell are missing), and the inertia-free belief exists only for held rows.
#
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
cat(sprintf("01_build_manager_panel: building the manager x stock x quarter belief panel (%s) ...\n", UNIV_LABEL))

r4  <- build_r4f()
ib  <- read_panel("ibes_signals", c("permno", "yq", "FEPS", "EPS_REV", "DISP"))
mfq <- read_mgr("manager_fund_quarter", c("fundno", "yq", "manager", "wficn"))
mfq[, fundno := as.integer(fundno)]
# Fund identity for career/concurrency counts is the MFLINKS wficn (stable across
# Thomson fundno recycling); fundno is the fallback where the wficn is missing.
mfq[, fund_key := fifelse(is.na(wficn), -as.numeric(fundno), as.numeric(wficn))]
career <- mfq[, .(n_career_funds = uniqueN(fund_key)), by = manager]

# manager's FIRST-EVER purchase with each stock, the FUND's first-ever holding of
# it, and concurrency (funds holding it now) -- all measured on the SAME
# pre-solo-screen universe (diversified 10-499 holdings), so diff_fund compares
# like with like: a fund's own co-managed or alpha-missing early quarters date
# both anchors, not just the manager's.
hold <- read_panel("alpha_panel", c("fundno", "yq", "permno", "n_holdings", "held"))
hold <- hold[held & n_holdings %between% c(MIN_HOLD, MAX_HOLD), .(fundno = as.integer(fundno), yq, permno)]  # purchases = HELD rows
# fund identity for the FUND anchor is the same fund_key as the career and
# concurrency counts (wficn where linked, else -fundno): the modal key per fundno
fkmap <- mfq[, .N, by = .(fundno, fund_key)]
setorder(fkmap, fundno, -N, fund_key)
fkmap <- fkmap[!duplicated(fundno), .(fundno, fund_key)]
holdk <- merge(hold, fkmap, by = "fundno", all.x = TRUE)
holdk[is.na(fund_key), fund_key := -as.numeric(fundno)]
fund_first <- holdk[, .(fund_first_ever = min(yq)), by = .(fund_key, permno)]
rm(holdk)
mh   <- merge(hold, mfq, by = c("fundno", "yq"), allow.cartesian = TRUE)
mgr_first <- mh[, .(mgr_first_ever = min(yq)), by = .(manager, permno)]
conc      <- mh[, .(n_fund_now    = uniqueN(fund_key)), by = .(manager, permno, yq)]
rm(mh, hold); gc()

# spell entry dates from the unscreened holdings panel (b03), so sample screens
# cannot shift a spell's start
spst <- unique(read_panel("holdings_panel", c("spell_id", "spell_start_yq")))

# both beliefs and the belief components, solo-managed positions
ast <- read_panel("alpha_panel", c("fundno", "yq", "permno", "alpha", "alpha_fac", "alpha_idio", "ivar", "n_holdings", "spell_id", "held"))
setnames(ast, "alpha", "alpha_static")
agp <- read_panel("gp_alpha_panel", c("fundno", "yq", "permno", "alpha")); setnames(agp, "alpha", "alpha_gp")
ap <- merge(ast, agp, by = c("fundno", "yq", "permno"), all.x = TRUE)      # zero rows have no GP belief
ap <- ap[n_holdings %between% c(MIN_HOLD, MAX_HOLD) & !is.na(alpha_static) & !is.na(ivar) & (!held | !is.na(alpha_gp))]
ap[, fundno := as.integer(fundno)]
ap <- merge(ap, mfq, by = c("fundno", "yq"), allow.cartesian = TRUE)
nmgr <- mfq[, .(n_mgr_fund = uniqueN(manager)), by = .(fundno, yq)]
ap <- merge(ap, nmgr, by = c("fundno", "yq"))[n_mgr_fund == 1L]          # SOLO: one manager per alpha row

# the three purchase dates (fund and spell dates from the pre-screen universes)
ap <- merge(ap, fund_first, by = c("fund_key", "permno"), all.x = TRUE)
ap <- merge(ap, spst, by = "spell_id", all.x = TRUE)
setnames(ap, "spell_start_yq", "spell_first_ever")
ap <- merge(ap, mgr_first, by = c("manager", "permno"), all.x = TRUE)
ap <- merge(ap, conc,   by = c("manager", "permno", "yq"), all.x = TRUE)
ap <- merge(ap, career, by = "manager", all.x = TRUE)

# attach the experienced return and earnings forecast at each purchase date + now
att <- function(dt, datecol, suffix) {
  rr <- r4[, .(permno, dd = yq, r4f)]; setnames(rr, "r4f", paste0("ret_", suffix))
  ff <- ib[, .(permno, dd = yq, FEPS)]; setnames(ff, "FEPS", paste0("fe_", suffix))
  dt <- merge(dt, rr, by.x = c("permno", datecol), by.y = c("permno", "dd"), all.x = TRUE)
  merge(dt, ff, by.x = c("permno", datecol), by.y = c("permno", "dd"), all.x = TRUE)
}
ap <- att(ap, "mgr_first_ever",  "mgr")
ap <- att(ap, "fund_first_ever", "fund")
ap <- att(ap, "spell_first_ever", "spell")
# the first FULL year after the career-first purchase (q0+1..q0+4): the entry-date
# robustness measure, which excludes the ambiguous entry quarter
ap <- merge(ap, r4[, .(permno, mgr_first_ever = yq - 1L, ret_mgr1 = r4f)], by = c("permno", "mgr_first_ever"), all.x = TRUE)
ap <- merge(ap, r4[, .(permno, yq, ret_rec = r4b)], by = c("permno", "yq"), all.x = TRUE)
ap <- merge(ap, ib[, .(permno, yq, fe_rec = FEPS, eps_rev = EPS_REV)], by = c("permno", "yq"), all.x = TRUE)
ap[, diff_fund := mgr_first_ever < fund_first_ever]
ap[, logivar := log(pmin(pmax(ivar, 1e-4), 0.25))]

keep <- c("manager", "fundno", "yq", "permno", "spell_id", "held",
          "alpha_static", "alpha_gp", "alpha_fac", "alpha_idio", "logivar",
          "mgr_first_ever", "fund_first_ever", "spell_first_ever", "diff_fund",
          "n_fund_now", "n_career_funds",
          "ret_mgr", "ret_mgr1", "ret_fund", "ret_spell", "ret_rec",
          "fe_mgr", "fe_fund", "fe_spell", "fe_rec", "eps_rev")
out_name <- deriv_name("manager_belief_panel")
arrow::write_parquet(ap[, ..keep], file.path(DERIV_DIR, paste0(out_name, ".parquet")))
cat(sprintf("01_build_manager_panel done: %s manager-stock-quarter rows (%.1f%% zero-weight rows) -> derived/%s.parquet\n",
            format(nrow(ap), big.mark = ","), 100 * mean(!ap$held), out_name))
