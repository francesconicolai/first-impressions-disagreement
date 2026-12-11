# =============================================================================
#  around earnings announcements.
#
#  Daily log turnover on trading days [-30, +35] around IBES quarterly earnings
#  announcements, 1999-2024, on a dispersion measure from the quarter before the
#  announcement (standardized within that quarter), announcement-window [-1,+1]
#  and post-window [+2,+10] dummies, and their interactions. Columns 1-4: stock
#  and calendar-day fixed effects with log size and log current volatility;
#  column 5: announcement-event and day fixed effects. Dispersions come from the
#  completed-history population (04_build_completed_panel.R); all five columns use
#  the same event-days (finite first-impression, analyst, and belief dispersion,
#  size, volatility). Two-way clustering by stock and announcement quarter.
#
#  Output: output/tables/t10_announcements.tex
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_main_helpers.R")
setDTthreads(2); setFixest_nthreads(2)

dl <- read_panel("daily_ann_windows_long", c("permno","date","vol","shrout","anndats"))
dl[, `:=`(date = as.Date(date), anndats = as.Date(anndats))]
setorder(dl, permno, anndats, date)
dl[, event := .GRP, by = .(permno, anndats)]
dl[, idx := seq_len(.N), by = event]
dl[, k0 := { w <- which(date >= anndats); if (length(w)) w[1L] else NA_integer_ }, by = event]
dl <- dl[!is.na(k0)]
dl[, k := idx - k0]
dl <- dl[k %between% c(-30L, 35L)]
dl[, turn := vol / (shrout * 1000)]
dl <- dl[is.finite(turn) & turn > 0]
dl[, lto := log(turn)]
dl[, `:=`(W_ann  = as.integer(k %between% c(-1L,  1L)),
          W_post = as.integer(k %between% c( 2L, 10L)))]

d <- read_completed(c("permno","yq","belief_disp","first_ret_disp","analyst_disp","logme","rvol_trail"))
for (v in c("belief_disp","first_ret_disp","analyst_disp"))
  d[, (paste0("z_", v)) := zscore(get(v)), by = yq]
d[, lrvol_trail := log(pmin(pmax(rvol_trail, 0.02), 3.0))]
dl[, yq_ann := year(anndats) * 4L + (month(anndats) - 1L) %/% 3L]
dl <- merge(dl, d[, .(permno, yq = yq + 1L, z_first_ret_disp, z_analyst_disp,
                      z_belief_disp, logme, lrvol_trail)],
            by.x = c("permno","yq_ann"), by.y = c("permno","yq"))
dl <- dl[is.finite(z_first_ret_disp) & is.finite(z_analyst_disp) & is.finite(z_belief_disp) &
         is.finite(logme) & is.finite(lrvol_trail)]
cat(sprintf("events: %s | event-days: %s\n", big(uniqueN(dl$event)), big(nrow(dl))))
dl[, c("vol","shrout","turn","idx","k0") := NULL]; rm(d); gc()
for (z in c("z_first_ret_disp","z_analyst_disp","z_belief_disp")) {
  dl[, (paste0(z, "_ann"))  := get(z) * W_ann]
  dl[, (paste0(z, "_post")) := get(z) * W_post]
}

CT <- ~ permno + yq_ann
setFixest_estimation(fixef.rm = "none", lean = TRUE)
m_fr <- feols(lto ~ z_first_ret_disp + W_ann + W_post + z_first_ret_disp_ann +
                z_first_ret_disp_post + logme + lrvol_trail | permno + date, dl, cluster = CT)
m_an <- feols(lto ~ z_analyst_disp + W_ann + W_post + z_analyst_disp_ann +
                z_analyst_disp_post + logme + lrvol_trail | permno + date, dl, cluster = CT)
m_be <- feols(lto ~ z_belief_disp + W_ann + W_post + z_belief_disp_ann +
                z_belief_disp_post + logme + lrvol_trail | permno + date, dl, cluster = CT)
m_hr <- feols(lto ~ z_first_ret_disp + z_analyst_disp + W_ann + W_post +
                z_first_ret_disp_ann + z_first_ret_disp_post +
                z_analyst_disp_ann + z_analyst_disp_post +
                logme + lrvol_trail | permno + date, dl, cluster = CT)
m_ev <- feols(lto ~ W_ann + W_post +
                z_first_ret_disp_ann + z_first_ret_disp_post +
                z_analyst_disp_ann + z_analyst_disp_post | event + date, dl, cluster = CT)
ms <- list(m_fr, m_an, m_be, m_hr, m_ev)
stopifnot(length(unique(vapply(ms, nobs, numeric(1)))) == 1L)

rows <- list(c("z_first_ret_disp", "First-impression dispersion"),
             c("z_first_ret_disp_ann", "First-impression dispersion $\\times$ announcement"),
             c("z_first_ret_disp_post", "First-impression dispersion $\\times$ post window"),
             c("z_analyst_disp_ann", "Analyst-forecast dispersion $\\times$ announcement"),
             c("z_analyst_disp_post", "Analyst-forecast dispersion $\\times$ post window"),
             c("z_belief_disp_ann", "Belief dispersion $\\times$ announcement"),
             c("z_belief_disp_post", "Belief dispersion $\\times$ post window"),
             c("W_ann", "Announcement window $[-1,+1]$"),
             c("W_post", "Post window $[+2,+10]$"),
             c("z_analyst_disp", "Analyst-forecast dispersion"),
             c("z_belief_disp", "Belief dispersion"),
             c("lrvol_trail", "Current volatility"),
             c("logme", "Log size"))
lines <- c("\\begin{tabular}{lccccc}", "\\toprule", num_head(5), "\\midrule",
  unlist(lapply(rows, function(r) coef_rows(r[2], ms, r[1]))),
  "\\midrule",
  trow("Fixed effects", c(rep("Stock, day", 4), "\\tcell{Announcement,\\\\day}")),
  nobs_row(ms), "\\bottomrule", "\\end{tabular}")
write_fragment("tab:announcements", lines, "t10_announcements.tex")
