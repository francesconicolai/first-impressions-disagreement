# =============================================================================
#  ia_D_horizon.R -- INTERNET APPENDIX tab:horizon: investment horizons and
#  disagreement (universe A).
#
#  A manager's horizon is the average age of her positive
#  positions over her observed career; global terciles among managers with at
#  least eight manager-stock-quarter observations (08_build_disag_extensions.R). The
#  sample requires completed histories, at least six typed managers, all three
#  horizon groups, and analyst dispersion. Panel A: stock x quarter FE; Panel B:
#  horizon disagreement = sqrt(manager-count-weighted between-group sum of squares
#  / (N - 1)), quarter FE, identical 192,002 stock-quarters. Stock-and-quarter
#  clustering; stars from the clustered p-value.
#  Output: output/tables/ta25_horizon.tex. Needs 08_build_disag_extensions.R.
#  Francesco Nicolai & Simona Risteska
# =============================================================================
if (!exists("BUILD_DIR")) source("00_setup.R")
source("00_ia_d_helpers.R")

hz <- iad_read("manager_horizon_types")
m <- iad_read("completed_managers_A", c("manager","permno","yq","za","r0","anchor"))
m <- merge(m, hz[, .(manager, hgrp)], by = "manager")
keys <- m[, .(n = .N, ng = uniqueN(hgrp)), by = .(permno, yq)][n >= 6L & ng == 3L]
d <- iad_read("completed_stock_quarters_A", c("permno","yq","analyst_disp"))
keys <- merge(keys, d[is.finite(analyst_disp)], by = c("permno","yq"))
m <- merge(m, keys[, .(permno, yq)], by = c("permno","yq")); m[, fi_age := yq - anchor]
grand <- m[, .(grand_mean = mean(za), first_ret_disp = sd(r0), n = .N), by = .(permno, yq)]
groups <- m[, .(mu = mean(za), ng = .N), by = .(permno, yq, hgrp)]
groups <- merge(groups, grand, by = c("permno","yq")); groups[, between_ss := ng * (mu - grand_mean)^2]
hd <- merge(groups[, .(between_ss = sum(between_ss)), by = .(permno, yq)], grand, by = c("permno","yq"))
hd[, horizon_disag := sqrt(between_ss / (n - 1))]
hd <- merge(hd, keys[, .(permno, yq, analyst_disp)], by = c("permno","yq"))
for (v in c("horizon_disag","first_ret_disp","analyst_disp")) hd[, (paste0("z_", v)) := zs(get(v)), by = yq]
good <- hd[, .(ok = all(is.finite(z_horizon_disag) & is.finite(z_first_ret_disp) & is.finite(z_analyst_disp))), by = yq][ok == TRUE, yq]
hd <- hd[yq %in% good]; m <- m[yq %in% good]
mods <- list(age = dfit("fi_age", "i(hgrp, ref = 1)", m, "permno^yq"), belief = dfit("za", "i(hgrp, ref = 1)", m, "permno^yq"),
             history = dfit("z_horizon_disag", "z_first_ret_disp", hd), analyst = dfit("z_horizon_disag", "z_analyst_disp", hd),
             joint = dfit("z_horizon_disag", "z_first_ret_disp + z_analyst_disp", hd))
r <- rbindlist(list(cbind(model = "age", dext(mods$age, "hgrp::3")), cbind(model = "belief", dext(mods$belief, "hgrp::3")),
  cbind(model = "history", dext(mods$history, "z_first_ret_disp")), cbind(model = "analyst", dext(mods$analyst, "z_analyst_disp")),
  cbind(model = "joint", dext(mods$joint, "z_first_ret_disp")), cbind(model = "joint", dext(mods$joint, "z_analyst_disp"))))
print(r)
rr <- function(modname, termname = NULL, label, digits = 3) { z <- r[model == modname]; if (!is.null(termname)) z <- z[term == termname]
  paste0(label, " & ", pcell(z$b, z$p, digits), " & ", t_cell(z$t, 1), EOL) }
wr <- function(modname) fmt_num(r[model == modname, wr2][1])
write_fragment("tab:horizon", c("\\begin{tabular}{lcc}", "\\toprule", paste0(" & Estimate & $t$", EOL), "\\midrule",
  paste0("\\multicolumn{3}{l}{\\textbf{Panel A: Horizon persistence and first-impression age}}", EOL),
  paste0("Split-career correlation in investment horizon & ", fmt_num(hz$persistence[1]), " &", EOL),
  rr("age", label = "First-impression age: long minus short horizon (quarters)", digits = 2),
  rr("belief", label = "Perceived alpha: long minus short horizon"),
  paste0("Manager-stock-quarter observations & ", big(nrow(m)), " &", EOL),
  "\\midrule[\\heavyrulewidth]",
  paste0("\\multicolumn{3}{l}{\\textbf{Panel B: Horizon disagreement and dispersion measures}}", EOL),
  rr("history", label = "First-impression dispersion"), paste0("\\quad within $R^2$ & ", wr("history"), " &", EOL),
  rr("analyst", label = "Analyst-forecast dispersion"), paste0("\\quad within $R^2$ & ", wr("analyst"), " &", EOL),
  rr("joint", "z_first_ret_disp", label = "First-impression dispersion, joint"),
  rr("joint", "z_analyst_disp", label = "Analyst-forecast dispersion, joint"),
  paste0("Incremental $R^2$ from first impressions & ", fmt_num(r[model == "joint", wr2][1] - r[model == "analyst", wr2]), " &", EOL),
  paste0("Stock-quarter observations & ", big(nrow(hd)), " &", EOL), "\\bottomrule", "\\end{tabular}"), "ta25_horizon.tex")
