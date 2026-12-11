# =============================================================================
#  03_build_fund_flows.R -- DERIVED PANEL: fund-quarter net flows and TNA.
#  CRSP share-class monthly TNA and returns -> quarter-end TNA and quarterly return
#  per class -> summed to the MFLINKS fund (wficn); flow_q = (TNA_q - TNA_{q-1}
#  (1 + R_q)) / TNA_{q-1}, capped to [-0.5, 2]; mapped to the Thomson fundno by the
#  modal mflink2 link. Used by main_04_timing.R (entries timed by flows).
#  Output: derived/fund_flows.parquet (fundno, yq, flow, TNA). Universe-free.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
D <- DATA_ROOT
tna <- setDT(arrow::read_parquet(file.path(D, "crsp_mf", "monthly_tna_ret_nav.parquet")))
tna[, caldt := as.Date(caldt)]; tna[, yq := year(caldt) * 4L + (month(caldt) - 1L) %/% 3L]
tna <- tna[is.finite(mtna) | is.finite(mret)]
cq <- tna[, .(tna_end = { v <- mtna[!is.na(mtna)]; if (length(v)) v[length(v)] else NA_real_ },
              qret = prod(1 + fifelse(is.na(mret), 0, mret)) - 1), by = .(crsp_fundno, yq)]
setorder(cq, crsp_fundno, yq); cq[, tna_lag := shift(tna_end), by = crsp_fundno]; cq[, gap := yq - shift(yq), by = crsp_fundno]
cq <- cq[gap == 1L & is.finite(tna_lag) & tna_lag > 0]
ml1 <- setDT(arrow::read_parquet(file.path(D, "mflinks", "mflink1.parquet")))
cq <- merge(cq, ml1, by = "crsp_fundno")
fw <- cq[, .(TNA = sum(tna_end, na.rm = TRUE), TNA_lag = sum(tna_lag, na.rm = TRUE),
             R = weighted.mean(qret, tna_lag, na.rm = TRUE)), by = .(wficn, yq)]
fw <- fw[TNA_lag > 0 & is.finite(R)]; fw[, flow := pmin(pmax((TNA - TNA_lag * (1 + R)) / TNA_lag, -0.5), 2)]
ml2 <- setDT(arrow::read_parquet(file.path(D, "mflinks", "mflink2.parquet")))[, .(fundno, wficn)]
ml2 <- ml2[, .N, by = .(fundno, wficn)][order(fundno, -N)][!duplicated(fundno), .(fundno, wficn)]
ff <- merge(ml2, fw[, .(wficn, yq, flow, TNA)], by = "wficn", allow.cartesian = TRUE)[, .(fundno = as.integer(fundno), yq, flow, TNA)]
arrow::write_parquet(ff, file.path(DERIV_DIR, "fund_flows.parquet"))
cat(sprintf("bR3 done: %s fundno-quarters, %s funds, flow median %.3f -> derived/fund_flows.parquet\n",
            big(nrow(ff)), big(uniqueN(ff$fundno)), median(ff$flow)))
