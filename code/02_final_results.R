################################################################################
# High-Dimensional Distributions of Quality-Adjusted Life Expectancy: A Panel Data Approach
# 02_final_results.R: the final Wave 24 results (main-text Tables 1, 5 and 6; Appendix Tables
#                     S2.1-S2.2, S3.1, S3.5, S4.1-S4.4, S6.5, S7.1-S7.3) from the predictions of
#                     01_main_analysis.R with INDEX_WAVE = 24
# Author: Shan Jiang, Ali Furkan Kalay, Bonny Parkinson, Richard Cookson, Yuanyuan Gu
#
# Final specification: dynamic survival averaged over 30 simulated income paths, old-age
# calibration to the ABS 2022-24 life tables, shrunk individual utility anchor, Wave 24
# responding-person population weight, comparisons adjusted for age within ten-year bands.
# Standard errors: bootstrap with the fitted models and the completed data held fixed.
# Writes results/final_results.rds and results/final_results_*.csv (aggregates only).
################################################################################

################################################################################
# SECTION 1: INITIAL SETUP
################################################################################
rm(list = ls())
setwd("C:/data")
sapply(c("data.table", "haven", "survival", "flexsurv", "splines", "nnet", "MASS"), library, character.only = TRUE)
source("code/00_functions.R")

CLUSTER_RULE <- "block" # bootstrap clusters: "block" (as reported) or "household" (Wave 24 household; README section 4)
B_BOOT  <- 500          # bootstrap replicates, main tables
B_BOOT_STRESS <- 300    # bootstrap replicates, stress test
NDRAW   <- 200          # draws of the Gompertz parameters (Table S7.3)
MIN_N   <- 30           # smallest cell shown in the tables
WAVE24_FILE <- "HILDA/HILDA_2024 wave/Combined_x240c.dta"

IN <- "results/window_12_24"
P  <- readRDS(file.path(IN, "predictions.rds"))
d <- P$d; pars <- P$pars; ub <- P$ub; anchors <- P$anchors
panel <- as.data.table(haven::zap_labels(readRDS(file.path(IN, "df_with_cohorts.rds")))); panel[, hgsex := as.integer(hgsex)]
gm <- readRDS(file.path(IN, "gompertz_models.rds")); cx <- readRDS(file.path(IN, "cox_models.rds"))
res <- copy(P$res)
res[, `:=`(sq = ceiling(as.numeric(hhsad10_imp) / 2), hhs3ra = as.integer(hhs3ra_imp),
           cl = make_clusters(xwaveid, CLUSTER_RULE, WAVE24_FILE, "x"))]
A <- res[analysis_set == TRUE]
A[, `:=`(w = hhwtrps, LE = LE_dyn30_cal, QALE = QALE_dyn30_cal_eb, band = fifelse(age >= 80, 80L, as.integer(10 * floor(age / 10))))]
OUT <- list()
cat("analysis set:", nrow(A), "\n")

################################################################################
# SECTION 2: SAMPLES (Table 1, Table S3.1)
################################################################################
seifa <- A[, .N, keyby = sq]
OUT$samples <- data.table(
  wave24_respondents = nrow(res), positive_weight = sum(res$hhwtrps > 0), analysis_set = nrow(A),
  excluded = sum(res$hhwtrps > 0) - nrow(A), women = sum(A$hgsex == 2), men = sum(A$hgsex == 1),
  age_mean = mean(A$age), age_sd = sd(A$age),
  pct_q1 = 100 * seifa[sq == 1, N] / nrow(A), pct_q2 = 100 * seifa[sq == 2, N] / nrow(A), pct_q3 = 100 * seifa[sq == 3, N] / nrow(A),
  pct_q4 = 100 * seifa[sq == 4, N] / nrow(A), pct_q5 = 100 * seifa[sq == 5, N] / nrow(A),
  sf6d_observed_wave24 = A[, sum(is.finite(ghsf6d_orig) & ghsf6d_orig >= 0)],
  sf6d_obs_per_person_median = median(A$n_obs_sf), sf6d_obs_per_person_min = min(A$n_obs_sf), sf6d_obs_per_person_max = max(A$n_obs_sf),
  no_observed_sf6d = sum(A$n_obs_sf == 0),
  panel_person_waves = nrow(panel), panel_people = uniqueN(panel$xwaveid),
  panel_sf6d_observed = panel[, sum(is.finite(ghsf6d_orig) & ghsf6d_orig >= 0)],
  deaths_men = cx$male$nevent, deaths_women = cx$female$nevent,
  deaths_gompertz = gm$male$events + gm$female$events)
print(t(OUT$samples))

################################################################################
# SECTION 3: LE AND QALE BY AGE, SEX AND SEIFA QUINTILE (Table 5, Table S4.1)
################################################################################
# weighted mean and SD by quintile; Q5-Q1 gap adjusted for age within the band, bootstrap SE
cell_table <- function(v) rbindlist(lapply(c(2, 1), function(s) rbindlist(lapply(c(seq(20, 70, 10), 80), function(b) {
  z <- A[hgsex == s & band == b]
  cells <- z[, .(m = wmean(get(v), w), sd = wsd(get(v), w), n = .N), keyby = sq]
  a  <- age_adjust(z[[v]], z$w, z$sq, z$age)
  bs <- boot_se(z, function(dd) age_adjust(dd[[v]], dd$w, dd$sq, dd$age)$gap, B = B_BOOT, cluster = z$cl)
  shown <- function(col) sapply(1:5, function(q) { r <- cells[sq == q]; if (nrow(r) == 0 || r$n < MIN_N) NA_real_ else r[[col]] })
  data.table(outcome = v, sex = s, band = b, n = nrow(z),
             mean_q1 = shown("m")[1], mean_q2 = shown("m")[2], mean_q3 = shown("m")[3], mean_q4 = shown("m")[4], mean_q5 = shown("m")[5],
             sd_q1 = shown("sd")[1], sd_q2 = shown("sd")[2], sd_q3 = shown("sd")[3], sd_q4 = shown("sd")[4], sd_q5 = shown("sd")[5],
             gap = a$gap, se = bs[["se"]], lo = bs[["lo"]], hi = bs[["hi"]], q1_adj = a$means[1], q5_adj = a$means[5],
             rel_gap = a$gap / a$means[1], min_cell = min(cells$n), raw_gap = cells[sq == 5, m] - cells[sq == 1, m]) }))))
OUT$qale_cells <- cell_table("QALE")   # Table 5
OUT$le_cells   <- cell_table("LE")     # Table S4.1
print(rbind(OUT$qale_cells, OUT$le_cells)[, .(outcome, sex, band, n, gap = round(gap, 2), se = round(se, 2), rel = round(100 * rel_gap, 1))])

################################################################################
# SECTION 4: INEQUALITY WITHIN AND BETWEEN SOCIAL GROUPS (Table 6)
################################################################################
# Within one ten-year band, on QALE adjusted for age within the band (age trend removed by sex):
# A. mean log deviation decomposition by sex x SEIFA (+ remoteness, + utility-trajectory type)
# B. Atkinson EDE from individuals versus from sex x SEIFA cell means (inequality aversion 0.5, 1, 2)
# C. distributional characteristic (equity weight) of a QALY to each SEIFA quintile
A[, rem := fifelse(hhs3ra == 0, "city", "other")]          # major cities versus other areas
inequality_block <- function(b) {
  z <- A[band == b & QALE > 0]
  z[, ystd := age_adjust(QALE, w, sq, age)$y_std, by = hgsex]; z <- z[ystd > 0]
  parts <- list(sex_seifa = paste(z$hgsex, z$sq), plus_remoteness = paste(z$hgsex, z$sq, z$rem),
                plus_type = paste(z$hgsex, z$sq, z$rem, z$cohort))
  pa <- rbindlist(lapply(names(parts), function(nm) { m <- mld_decomp(z$ystd, z$w, parts[[nm]])
    data.table(band = b, partition = nm, cells = uniqueN(parts[[nm]]), total = m[["total"]], between = m[["between"]], within = m[["within"]], within_share = 100 * m[["within_share"]]) }))
  g  <- parts$sex_seifa
  pb <- rbindlist(lapply(c(0.5, 1, 2), function(e) { v <- ede_gap(z$ystd, z$w, g, e)
    data.table(band = b, eps = e, ede_individual = v[["individual"]], ede_group_means = v[["group_means"]], difference = v[["difference"]]) }))
  stat_ab <- function(dd) { gg <- paste(dd$hgsex, dd$sq)
    c(100 * mld_decomp(dd$ystd, dd$w, gg)[["within_share"]], sapply(c(0.5, 1, 2), function(e) ede_gap(dd$ystd, dd$w, gg, e)[["difference"]])) }
  bs <- boot_se(z, stat_ab, B = B_BOOT, cluster = z$cl)
  pa[partition == "sex_seifa", within_share_se := bs["se", 1]]; pb[, difference_se := bs["se", 2:4]]
  stat_c <- function(dd) unlist(lapply(c(1, 2), function(e) sapply(1:5, function(q) dist_char(dd, dd$sq == q, e))))
  bsc <- boot_se(z, stat_c, B = B_BOOT, cluster = z$cl)
  pc <- data.table(band = b, eps = rep(c(1, 2), each = 10), q = rep(rep(1:5, each = 2), 2), basis = rep(c("individual", "group_means"), 10),
                   value = stat_c(z), se = bsc["se", ])
  list(n = nrow(z), mean = wmean(z$ystd, z$w), panelA = pa, panelB = pb, panelC = pc,
       sd_adj = z[, .(sd_QALE_adj = wsd(ystd, w), n = .N), keyby = .(hgsex, sq)])   # within-cell SD after the age adjustment
}
ineq <- lapply(c(40, 60), inequality_block)
OUT$table6_A <- rbindlist(lapply(ineq, `[[`, "panelA")); OUT$table6_B <- rbindlist(lapply(ineq, `[[`, "panelB"))
OUT$table6_C <- rbindlist(lapply(ineq, `[[`, "panelC"))
OUT$table6_n <- data.table(band = c(40, 60), n = sapply(ineq, `[[`, "n"), mean_ystd = sapply(ineq, `[[`, "mean"))
OUT$within_cell_sd_40 <- A[band == 40, .(sd_QALE = wsd(QALE, w), sd_LE = wsd(LE, w), n = .N), keyby = .(hgsex, sq)]
OUT$within_cell_sd_adj <- rbindlist(lapply(ineq, function(b) cbind(band = b$panelA$band[1], b$sd_adj)))
print(OUT$table6_A); print(OUT$table6_B); print(OUT$table6_C[band == 40])

################################################################################
# SECTION 5: REMOTENESS, UTILITY TYPES AND INTERSECTIONS (Tables S4.2-S4.3)
################################################################################
cellstat <- function(z) data.table(N = nrow(z), LE_mean = if (nrow(z) >= MIN_N) wmean(z$LE, z$w) else NA_real_, LE_sd = if (nrow(z) >= MIN_N) wsd(z$LE, z$w) else NA_real_,
                                   QALE_mean = if (nrow(z) >= MIN_N) wmean(z$QALE, z$w) else NA_real_, QALE_sd = if (nrow(z) >= MIN_N) wsd(z$QALE, z$w) else NA_real_)
A[, rem2 := fifelse(hhs3ra == 0, "Major cities", "Regional and remote")]
A[, typ := factor(cohort, levels = c("low", "med", "high"), labels = c("Persistently lower", "Middle", "Persistently higher"))]
# S4.2 Panel A: five remoteness categories, ages pooled (descriptive)
OUT$remoteness_cells <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(0:4, function(r) cbind(sex = s, hhs3ra = r, cellstat(A[hgsex == s & hhs3ra == r]))))))
# S4.2 Panel B: major cities minus other areas, adjusted for age within the band, bootstrap SE
geo_adj <- function(y, w, city, age) { ac <- age - sum(w * age) / sum(w); X <- cbind(1, as.numeric(city), ac); ok <- is.finite(y) & is.finite(w) & w > 0
  b <- tryCatch(solve(crossprod(X[ok, ] * sqrt(w[ok])), crossprod(X[ok, ] * sqrt(w[ok]), y[ok] * sqrt(w[ok]))), error = function(e) rep(NA_real_, 3)); b[2] }
A[, city := hhs3ra == 0]
OUT$remoteness_gaps <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(c(seq(20, 70, 10), 80), function(b) { z <- A[hgsex == s & band == b]
  rbindlist(lapply(c("LE", "QALE"), function(v) data.table(sex = s, band = b, outcome = v, n_city = sum(z$city), n_other = sum(!z$city),
    gap = geo_adj(z[[v]], z$w, z$city, z$age),
    se = boot_se(z, function(dd) geo_adj(dd[[v]], dd$w, dd$city, dd$age), B = B_BOOT, cluster = z$cl)[["se"]]))) }))))
OUT$remoteness_pooled <- A[, .(LE = wmean(LE, w), QALE = wmean(QALE, w), n = .N), keyby = .(hgsex, rem2)]
# utility-trajectory types (not tabulated in the 20261105 version); S4.3 intersections of the extreme SEIFA quintiles
OUT$type_cells <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(levels(A$typ), function(t) cbind(sex = s, type = t, cellstat(A[hgsex == s & typ == t]))))))
OUT$intersections <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(c(1, 5), function(q) rbindlist(lapply(c("Major cities", "Regional and remote"), function(r)
  rbindlist(lapply(levels(A$typ), function(t) cbind(sex = s, sq = q, remoteness = r, type = t, cellstat(A[hgsex == s & sq == q & rem2 == r & typ == t]))))))))))

################################################################################
# SECTION 6: CALIBRATION AND NUMBER OF PATHS (Tables S7.1, S7.2, S6.5)
################################################################################
bl <- c(seq(20, 70, 10), 80)
OUT$calibration_means <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(bl, function(b) { z <- A[hgsex == s & band == b]
  data.table(sex = s, band = b, LE_uncal = wmean(z$LE_dyn30, z$w), LE_cal = wmean(z$LE, z$w), QALE_uncal = wmean(z$QALE_dyn30_eb, z$w), QALE_cal = wmean(z$QALE, z$w)) }))))
OUT$calibration_gaps <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(c(20, 40, 60, 80), function(b) rbindlist(lapply(c("LE", "QALE"), function(v) {
  z <- A[hgsex == s & band == b]; vu <- if (v == "LE") "LE_dyn30" else "QALE_dyn30_eb"
  data.table(sex = s, band = b, outcome = v, gap_before = age_adjust(z[[vu]], z$w, z$sq, z$age)$gap, gap_after = age_adjust(z[[v]], z$w, z$sq, z$age)$gap,
             sd_before = wsd(z[[vu]], z$w), sd_after = wsd(z[[v]], z$w)) }))))))
OUT$one_vs_30_paths <- rbindlist(lapply(1:2, function(s) rbindlist(lapply(seq(20, 80, 10), function(b) { z <- A[hgsex == s & band == b]
  sd1 <- wsd(z$LE_dyn1, z$w); sd30 <- wsd(z$LE_dyn30, z$w); prm <- sqrt(wmean((z$LE_dyn1 - z$LE_dyn30)^2, z$w))
  data.table(sex = s, band = b, n = nrow(z), mean_1 = wmean(z$LE_dyn1, z$w), mean_30 = wmean(z$LE_dyn30, z$w),
             paired_rmse = prm, sd_1 = sd1, sd_30 = sd30, path_share = 100 * prm^2 * (30 / 31) / sd1^2,   # Table S6.5: the share of the one-path variance that is path noise
             spearman = z[, cor(LE_dyn1, LE_dyn30, method = "spearman"), by = sq][, median(V1)]) }))))
# the same paired comparison for the whole analysis set and for two age bands with the sexes pooled (Appendix Section S6.4)
OUT$one_vs_30_overall <- rbindlist(lapply(list(all = A, `40-49` = A[band == 40], `60-69` = A[band == 60]), function(z) {
  d <- abs(z$LE_dyn1 - z$LE_dyn30); o <- order(d)
  data.table(n = nrow(z), paired_rmse = sqrt(wmean(d^2, z$w)), mean_abs = wmean(d, z$w), p95_abs = d[o][which(cumsum(z$w[o]) / sum(z$w) >= 0.95)[1]]) }), idcol = "group")
# share of simulated person-years in the lowest income quintile at ages 70 and 90 (people aged 20-49 at baseline, all 30 paths)
q1_at <- function(a) rbindlist(lapply(1:2, function(s) { ids <- which(res$analysis_set & res$hgsex == s & res$age >= 20 & res$age < 50)
  data.table(sex = s, age = a, share_q1 = mean(unlist(lapply(ids, function(i) P$paths30[[i]][, a - res$age[i] + 1] == 1)))) }))
OUT$lowest_quintile_drift <- rbind(q1_at(70), q1_at(90))

################################################################################
# SECTION 7: STRESS TEST (Table S4.4)
################################################################################
AS <- which(res$analysis_set); w_pos <- pmax(d$hhwtrps, 0)
cal24 <- function(curves, dd = d) calibrate_curves(curves, dd, w_pos, P$abs_long, P$ABS_MAX)$curves
u_eb <- apply_anchor(ub, anchors$eb)
headline_block <- function(LE, QALE, label, rows = AS, weight = w_pos) {
  x <- data.table(id = rows, hgsex = res$hgsex[rows], age = res$age[rows], sq = res$sq[rows], w = weight[rows],
                  LE = LE[rows], QALE = QALE[rows], cl = res$cl[rows])[is.finite(LE) & is.finite(QALE) & w > 0]
  out <- list()
  for (b in c(40, 60)) { z <- x[10 * floor(age / 10) == b]
    for (s in 1:2) for (v in c("LE", "QALE")) { zz <- z[hgsex == s]
      a  <- age_adjust(zz[[v]], zz$w, zz$sq, zz$age)
      bs <- boot_se(zz, function(dd) age_adjust(dd[[v]], dd$w, dd$sq, dd$age)$gap, B = B_BOOT_STRESS, cluster = zz$cl)
      out[[length(out) + 1]] <- data.table(scenario = label, band = b, sex = s, outcome = v, n = nrow(zz),
                                           raw_gap = zz[sq == 5, wmean(get(v), w)] - zz[sq == 1, wmean(get(v), w)], gap = a$gap, se = bs[["se"]]) }
    z[, ystd := age_adjust(QALE, w, sq, age)$y_std, by = hgsex]; z <- z[ystd > 0]
    g <- paste(z$hgsex, z$sq); m <- mld_decomp(z$ystd, z$w, g)
    stb <- function(dd) { gg <- paste(dd$hgsex, dd$sq)
      c(100 * mld_decomp(dd$ystd, dd$w, gg)[["within_share"]], ede_gap(dd$ystd, dd$w, gg, 1)[["difference"]], ede_gap(dd$ystd, dd$w, gg, 2)[["difference"]]) }
    bs <- boot_se(z, stb, B = B_BOOT_STRESS, cluster = z$cl)
    out[[length(out) + 1]] <- data.table(scenario = label, band = b, sex = 0, outcome = "table6", n = nrow(z),
      within_share = 100 * m[["within_share"]], within_se = bs["se", 1],
      ede1 = ede_gap(z$ystd, z$w, g, 1)[["difference"]], ede1_se = bs["se", 2], ede2 = ede_gap(z$ystd, z$w, g, 2)[["difference"]], ede2_se = bs["se", 3],
      within_cell_sd = z[, .(sdv = wsd(QALE, w), ww = sum(w)), by = .(hgsex, sq)][, wmean(sdv, ww)], mean_QALE = wmean(z$QALE, z$w)) }
  rbindlist(out, fill = TRUE)
}
ST <- list()
ST$final <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_eb, "Final specification")
ST$static <- headline_block(res$LE_static_cal, res$QALE_static_cal_eb, "1. Income held at baseline (static)")
# 2. more persistent income: transitions also depend on the person's running mean quintile
alt <- readRDS(file.path(IN, "income_markov_alternatives.rds"))
hq <- panel[!is.na(inc_q) & year <= 24, .(xwaveid, year, iq = as.integer(as.character(inc_q)))][order(xwaveid, year)][, .(qbar = mean(iq), nb = .N), by = xwaveid]
k <- match(d$xwaveid, hq$xwaveid)
paths_h <- income_paths(d, multinom_prob_fun(alt$history), n_paths = 30, seed = 20261009,
                        qbar0 = ifelse(is.na(k), as.numeric(as.character(d$inc_q)), hq$qbar[k]), nbar0 = ifelse(is.na(k), 1, hq$nb[k]))
x <- integrate_le_qale(cal24(dynamic_curves(d, pars, paths_h)), u_eb); setorder(x, id)
ST$persistent <- headline_block(x$LE, x$QALE, "2. More persistent income process")
# 3-5. utility anchors
ST$published <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_published, "3. Single-observation utility offset")
ST$shrink50  <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_shrink50, "4. Utility offset shrunk by half")
ST$anchor3   <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_anchor3, "Three-observation mean anchor")
ST$none      <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_none, "5. No individual utility adjustment")
# 6. mortality covariates averaged over the three most recent waves
avg_covariates <- function(d, panel, vars = c("smoker", "married", "bmi_low", "bmi_over", "bmi_obese", "lsat_low", "lsat_high"), k = 3) {
  h <- panel[xwaveid %in% d$xwaveid]; setorder(h, xwaveid, -year); h <- h[, head(.SD, k), by = xwaveid]
  avg <- h[, lapply(.SD, function(x) mean(as.numeric(x), na.rm = TRUE)), by = xwaveid, .SDcols = vars]
  out <- copy(d); k <- match(out$xwaveid, avg$xwaveid)
  for (v in vars) set(out, j = v, value = ifelse(is.na(out[[v]]), NA_real_, avg[[v]][k]))
  out }
d_avg <- avg_covariates(d, panel[year <= 24], k = 3)
x <- integrate_le_qale(cal24(dynamic_curves(d_avg, pars, P$paths30), d_avg), u_eb); setorder(x, id)
ST$avgcov <- headline_block(x$LE, x$QALE, "6. Mortality covariates averaged over three waves")
# 7. age-varying effects (on the Gompertz shape) for the covariates failing the PH test: the single covariates whose
#    Schoenfeld test rejects at the 5% level in the Cox model of the same window (Table S3.2)
ph <- readRDS(file.path(IN, "cox_ph_tests.rds"))
av_terms <- lapply(c("male", "female"), function(s) { tb <- ph[[s]]$table; rownames(tb)[tb[, "p"] < 0.05 & rownames(tb) %in% COVS] })
cat("covariates with an age-varying effect: men", paste(av_terms[[1]], collapse = ", "), "; women", paste(av_terms[[2]], collapse = ", "), "\n")
stopifnot(length(av_terms[[1]]) > 0, length(av_terms[[2]]) > 0)
dfs <- panel[is.finite(age_start) & is.finite(age_stop) & is.finite(event) & age_stop > age_start & age_stop >= 15 & age_stop <= 120 & age_start >= 14 & (age_stop - age_start) <= 5]
dfs <- dfs[complete.cases(dfs[, .(college, smoker, married, bmi_low, bmi_over, bmi_obese, lsat_low, lsat_high, inc_q)])]
fml <- Surv(age_start, age_stop, event) ~ college + smoker + married + bmi_low + bmi_over + bmi_obese + lsat_low + lsat_high + inc_q + married:inc_q
g_np <- lapply(1:2, function(s) flexsurvreg(fml, anc = list(shape = reformulate(av_terms[[s]])), data = as.data.frame(dfs[hgsex == s]), dist = "gompertz"))
pars_np <- list(gompertz_pars(g_np[[1]]), gompertz_pars(g_np[[2]]))
x <- integrate_le_qale(cal24(dynamic_curves(d, pars_np, P$paths30)), u_eb); setorder(x, id)
ST$agevary <- headline_block(x$LE, x$QALE, "7. Age-varying hazard effects")
OUT$agevarying <- rbindlist(lapply(1:2, function(s) { r <- g_np[[s]]$res.t[grep("^shape\\(", rownames(g_np[[s]]$res.t)), , drop = FALSE]
  data.table(sex = s, term = sub("^shape\\((.*)\\)$", "\\1", rownames(r)), est = r[, "est"], lo = r[, "L95%"], hi = r[, "U95%"],
             aic_ph = AIC(gm[[s]]), aic_agevarying = AIC(g_np[[s]])) }))                                   # Table S3.5
# 8. respondents with an observed baseline SF-6D only
ST$observed <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_eb, "8. Observed baseline SF-6D only",
                              rows = AS[is.finite(res$ghsf6d_orig[AS]) & res$ghsf6d_orig[AS] >= 0])
# 9. rows 2, 5 and 6 together
x <- integrate_le_qale(cal24(dynamic_curves(d_avg, pars, paths_h), d_avg), apply_anchor(ub, anchors$none)); setorder(x, id)
ST$all <- headline_block(x$LE, x$QALE, "9. Rows 2, 5 and 6 together")
# record rows: one path; the continuing-sample weight; before calibration; the September 2026 version
wtm_rows <- AS[res$hhwtrpm[AS] > 0]
ST$onepath  <- headline_block(res$LE_dyn1_cal, res$QALE_dyn1_cal_eb, "One income path (the September path)")
ST$wtm      <- headline_block(res$LE_dyn30_cal, res$QALE_dyn30_cal_eb, "Weight hhwtrpm (continuing sample only)", rows = wtm_rows, weight = pmax(res$hhwtrpm, 0))
ST$uncal    <- headline_block(res$LE_dyn30, res$QALE_dyn30_eb, "Before old-age calibration")
ST$calcoded <- headline_block(res$LE_dyn1_calcoded, res$QALE_dyn1_calcoded_published,
                              "September version in full (one path, single-observation offset, calibration weights as coded, weight hhwtrpm)",
                              rows = wtm_rows, weight = pmax(res$hhwtrpm, 0))
OUT$stress <- rbindlist(ST, fill = TRUE)
print(OUT$stress[outcome == "table6" & band == 40, .(scenario = substr(scenario, 1, 50), n, within = round(within_share, 1), se = round(within_se, 1), ede2 = round(ede2, 2), sd = round(within_cell_sd, 2))])

################################################################################
# SECTION 8: UNCERTAINTY IN THE SURVIVAL PARAMETERS (Table S7.3)
################################################################################
# NDRAW draws of each sex's Gompertz parameters from N(estimate, covariance); static and dynamic LE
# (one income path per person, held fixed: the first of the 30 final paths), uncalibrated
paths_first <- lapply(P$paths30, function(M) if (is.null(M)) NULL else M[1, , drop = FALSE])
draw_pars <- function(fit, k) { set.seed(100 + k); z <- mvrnorm(1, fit$res.t[, "est"], fit$cov); f2 <- fit; f2$res.t[, "est"] <- z; gompertz_pars(f2) }
gap_block <- function(LE, lab) {
  x <- data.table(hgsex = res$hgsex[AS], age = res$age[AS], sq = res$sq[AS], w = w_pos[AS], LE = LE[AS])[is.finite(LE) & w > 0]
  x[, band := fifelse(age >= 80, 80, 10 * floor(age / 10))]
  x[band <= 80, .(gap = age_adjust(LE, w, sq, age)$gap), by = .(hgsex, band)][, draw := lab] }
G <- list(); IND <- INDs <- matrix(NA_real_, nrow(d), NDRAW)
for (k in seq_len(NDRAW)) {
  pk  <- list(draw_pars(gm$male, k), draw_pars(gm$female, 1000 + k))   # seeds 100 + k (men) and 1100 + k (women)
  les <- static_curves(d, pk)[, .(LE = area_trap(age, surv)), by = id]; setorder(les, id)
  led <- dynamic_curves(d, pk, paths_first)[, .(LE = area_trap(age, surv)), by = id]; setorder(led, id)
  INDs[, k] <- les$LE; IND[, k] <- led$LE
  G[[k]] <- rbind(gap_block(les$LE, "static")[, k := k], gap_block(led$LE, "dynamic")[, k := k])
  if (k %% 20 == 0) cat(sprintf("  survival draw %d/%d\n", k, NDRAW))
}
G <- rbindlist(G)
le_dyn_point <- dynamic_curves(d, pars, paths_first)[, .(LE = area_trap(age, surv)), by = id][order(id), LE]   # at the fitted parameters, same path
pt <- rbind(gap_block(res$LE_static, "static")[, k := 0], gap_block(le_dyn_point, "dynamic")[, k := 0])
OUT$survival_draws <- merge(G[, .(sd = sd(gap), lo = quantile(gap, .025), hi = quantile(gap, .975), mean_draw = mean(gap)), by = .(hgsex, band, draw)],
                            pt[, .(hgsex, band, draw, point = gap)], by = c("hgsex", "band", "draw"))
OUT$survival_draws_individual <- data.table(hgsex = d$hgsex[AS], sd_dynamic = apply(IND[AS, , drop = FALSE], 1, sd), sd_static = apply(INDs[AS, , drop = FALSE], 1, sd))[
  , .(sd_dynamic = mean(sd_dynamic, na.rm = TRUE), sd_static = mean(sd_static, na.rm = TRUE)), by = hgsex]

################################################################################
# SECTION 9: COMPLETE-CASE SENSITIVITY (Tables S2.1-S2.2)
################################################################################
# survival and utility models refitted on observed values only (no imputation); static LE and
# QALE (single-observation offset, uncalibrated) for the Wave 24 respondents with every input observed
df_cc <- copy(panel)
for (v in c("edhigh1", "bmi", "ghsf6d", "lssmkf", "losat", "mrcurr")) { df_cc[[paste0(v, "_imp")]] <- df_cc[[paste0(v, "_orig")]]; df_cc[get(paste0(v, "_imp")) < 0, paste0(v, "_imp") := NA] }
df_cc[, `:=`(college = as.integer(edhigh1_imp %in% c(1, 2, 3)), smoker = as.integer(lssmkf_imp >= 3), married = as.integer(mrcurr_imp %in% c(1, 2)),
             bmi_low = as.integer(bmi_imp < 20), bmi_over = as.integer(bmi_imp > 25 & bmi_imp <= 30), bmi_obese = as.integer(bmi_imp > 30),
             lsat_low = as.integer(losat_imp < 6), lsat_high = as.integer(losat_imp > 8))]
surv_cc <- df_cc[, .(age_start, age_stop, event, college, smoker, married, bmi_low, bmi_over, bmi_obese, lsat_low, lsat_high, inc_q, hgsex)]
surv_cc <- surv_cc[complete.cases(surv_cc)][age_stop > age_start & age_stop >= 15 & age_stop <= 120 & age_start >= 14 & (age_stop - age_start) <= 5]
sur_formula <- Surv(age_start, age_stop, event) ~ college + smoker + married + bmi_low + bmi_over + bmi_obese + lsat_low + lsat_high + inc_q + married:inc_q
gm_cc <- lapply(1:2, function(s) flexsurvreg(sur_formula, data = as.data.frame(surv_cc[hgsex == s]), dist = "gompertz"))
df_cc[, `:=`(res = NA_real_, cohort = NA_character_)]
for (s in 1:2) {
  idx <- which(df_cc$hgsex == s & !is.na(df_cc$ghsf6d_imp) & !is.na(df_cc$age))
  base <- lm(ghsf6d_imp ~ 0 + ns(age, df = 5) + as.factor(year), data = df_cc[idx])
  df_cc$res[idx] <- residuals(base)
  pr <- aggregate(res ~ xwaveid, data = as.data.frame(df_cc[idx]), FUN = mean); qn <- quantile(pr$res, c(0.25, 0.75))
  pr$lab <- ifelse(pr$res <= qn[1], "low", ifelse(pr$res >= qn[2], "high", "med"))
  sx <- which(df_cc$hgsex == s); df_cc$cohort[sx] <- pr$lab[match(df_cc$xwaveid[sx], pr$xwaveid)]
}
df_cc[, cohort := factor(cohort, levels = c("low", "med", "high"))]
um_cc <- lapply(1:2, function(s) lm(ghsf6d_imp ~ 0 + ns(age, df = 4):cohort + as.factor(year) + cohort, data = df_cc[hgsex == s & !is.na(ghsf6d_imp) & !is.na(cohort)]))
need_cc <- c("age", "hgsex", "inc_q", "ghsf6d_imp", "cohort", "college", "smoker", "married", "bmi_low", "bmi_over", "bmi_obese", "lsat_low", "lsat_high", "year")
d_cc <- df_cc[year == 24][complete.cases(df_cc[year == 24, ..need_cc])]
ub_cc <- utility_base(d_cc, um_cc)
x <- integrate_le_qale(static_curves(d_cc, lapply(gm_cc, gompertz_pars)), apply_anchor(ub_cc, d_cc$ghsf6d_imp - ub_cc[, base[1], by = id]$V1)); setorder(x, id)
cc <- data.table(xwaveid = d_cc$xwaveid, LE_cc = x$LE, QALE_cc = x$QALE)
cc2 <- merge(cc[xwaveid %in% A$xwaveid], A[, .(xwaveid, w, hgsex, sq, LE_static, QALE_static_published)], by = "xwaveid")
OUT$complete_case <- data.table(analysis = c("Primary (imputed), analysis set", "Primary (imputed), complete-case subsample", "Complete-case refit, same subsample"),
                                N = c(nrow(A), nrow(cc2), nrow(cc2)),
                                LE = c(wmean(A$LE_static, A$w), wmean(cc2$LE_static, cc2$w), wmean(cc2$LE_cc, cc2$w)),
                                QALE = c(wmean(A$QALE_static_published, A$w), wmean(cc2$QALE_static_published, cc2$w), wmean(cc2$QALE_cc, cc2$w)))
OUT$complete_case_seifa <- cc2[, .(complete_case = wmean(QALE_cc, w), primary = wmean(QALE_static_published, w)), keyby = .(hgsex, sq)]
OUT$complete_case_gradient <- cc2[, .(complete_case = wmean(QALE_cc, w), primary = wmean(QALE_static_published, w)), keyby = sq]
print(OUT$complete_case)

################################################################################
# SECTION 10: SAVE (aggregates only)
################################################################################
saveRDS(OUT, "results/final_results.rds")
for (nm in names(OUT)) fwrite(OUT[[nm]], sprintf("results/final_results_%s.csv", nm))
cat("final results written to results/\n")
