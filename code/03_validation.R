################################################################################
# High-Dimensional Distributions of Quality-Adjusted Life Expectancy: A Panel Data Approach
# 03_validation.R: out-of-sample validation and model checks (main-text Tables 2-4 and Figures
#                  1-2; Appendix Tables S3.6, S5.1-S5.6, S6.1-S6.7 and the checks quoted in the text)
# Author: Shan Jiang, Ali Furkan Kalay, Bonny Parkinson, Richard Cookson, Yuanyuan Gu
#
# Needs 01_main_analysis.R run for INDEX_WAVE = 17, 18, 19, 20, 23 (training Waves 12-INDEX,
# held-out Waves INDEX+1 to 24; 19 is the primary split) and 24. Also reads the held-out
# SF-6D from the wave files and the published age x sex x IRSD utilities of Rodda et al. (2025).
# Writes results/validation.rds and results/validation_*.csv (aggregates only).
################################################################################

################################################################################
# SECTION 1: INITIAL SETUP
################################################################################
rm(list = ls())
setwd("C:/data")
sapply(c("data.table", "haven", "splines", "nnet", "readxl"), library, character.only = TRUE)
source("code/00_functions.R")

WINDOWS <- c(17, 18, 19, 20, 23); PRIMARY <- 19
RODDA_XLSX  <- "references/Rodda 2025 VIH/1-s2.0-S1098301525001226-mmc6.xlsx"
AGES <- c(25, 45, 65, 85); AGE_HW <- 3; N_BOOT <- 800

load_window <- function(iw) {
  dir <- sprintf("results/window_12_%d", iw)
  pan <- as.data.table(haven::zap_labels(readRDS(file.path(dir, "df_with_cohorts.rds")))); pan[, hgsex := as.integer(hgsex)]
  um <- readRDS(file.path(dir, "utility_models.rds"))
  P <- readRDS(file.path(dir, "predictions.rds")); P$paths30 <- NULL; P$paths1 <- NULL   # not needed here; saves memory
  list(P = P, panel = pan, umods = list(um$male, um$female),
       markov = readRDS(file.path(dir, "income_markov_model.rds")), alt = readRDS(file.path(dir, "income_markov_alternatives.rds")),
       mice = file.path(dir, "mice_result.rds"))
}
W <- lapply(c(WINDOWS, 24), load_window); names(W) <- as.character(c(WINDOWS, 24))
P24 <- copy(W[["24"]]$panel)[, `:=`(iq = as.integer(as.character(inc_q)), hhwtrpm = as.numeric(hhwtrpm), year = as.integer(year), age = as.numeric(age))]
setorder(P24, xwaveid, year)
OUT <- list()

################################################################################
# SECTION 2: UTILITY VALIDATION (Table 2 Panel A, Tables S5.1-S5.3, Figures 1 and S5.1)
################################################################################
# Predicted SF-6D of the index cohort at each held-out wave against the observed value:
#   L longitudinal (type curve + single-observation offset); E and B cross-sectional age profiles by
#   sex x SEIFA quintile from the end and the beginning year of the window; ENS the mean of the
#   per-wave profiles; ROD published age x sex x IRSD-quintile utilities (Rodda et al. 2025)
read_rodda <- function(path) {
  rd <- function(sheet, sex) { x <- suppressMessages(read_excel(path, sheet = sheet, skip = 4, col_names = FALSE))
    age <- suppressWarnings(as.numeric(x[[1]]))
    rbindlist(lapply(1:5, function(q) data.table(hgsex = sex, q = q, age = round(age), util = suppressWarnings(as.numeric(x[[2 + (q - 1) * 5]]))))) }
  rbind(rd("S.23 males by IRSD", 1L), rd("S2.4 females by IRSD", 2L))[is.finite(age) & is.finite(util)]
}
RODDA <- read_rodda(RODDA_XLSX)
rodda_lookup <- function(s, q, aa) {           # the published value for the person's sex, SEIFA quintile and age
  key <- data.table(hgsex = s, q = rep(q, length(aa)), age = pmin(pmax(round(aa), min(RODDA$age)), max(RODDA$age)))   # built outside RODDA[...], whose scope holds a column q
  RODDA[key, on = .(hgsex, q, age), x.util]
}
# observed SF-6D in the held-out waves, from the Waves 12-24 panel (the same values as the wave files)
REAL <- P24[is.finite(ghsf6d_orig) & ghsf6d_orig >= 0 & year >= 18, .(xwaveid, sf6d_real = ghsf6d_orig, year)]

uval_window <- function(iw) {
  set.seed(42); VAL <- (iw + 1):24; P <- W[[as.character(iw)]]$P
  panel <- copy(W[[as.character(iw)]]$panel)[, `:=`(seifa_q = ceiling(as.numeric(hhsad10_imp) / 2), hhwtrpm = as.numeric(hhwtrpm), age = as.numeric(age), ghsf6d_imp = as.numeric(ghsf6d_imp), year = as.integer(year))]
  idx <- P$res[, .(xwaveid, seifa_q = ceiling(as.numeric(hhsad10_imp) / 2), hhwtrpm = as.numeric(hhwtrpm), age = as.numeric(age), hgsex, ghb = as.numeric(ghsf6d_imp))]
  idx <- idx[is.finite(hhwtrpm) & hhwtrpm > 0 & is.finite(seifa_q)]
  u <- apply_anchor(P$ub, P$anchors$published)[, `:=`(xwaveid = P$d$xwaveid[id], kk = age - P$d$age[id])]
  long_pred <- unique(u[abs(kk - round(kk)) < 1e-6 & round(kk) %in% (VAL - iw), .(xwaveid, k = as.integer(round(kk)), util_long = util)], by = c("xwaveid", "k"))
  real <- REAL[year %in% VAL][, .(xwaveid, sf6d_real, k = year - iw)]
  # cross-sectional profiles: weighted natural spline in age by sex x quintile (cells of more than 50)
  build_profile <- function(wy) { dd <- panel[year == wy & is.finite(seifa_q) & !is.na(ghsf6d_imp) & hhwtrpm > 0 & !is.na(age)]; m <- list()
    for (s in 1:2) for (q in 1:5) { z <- dd[hgsex == s & seifa_q == q]; if (nrow(z) > 50) m[[paste(s, q)]] <- lm(ghsf6d_imp ~ ns(age, df = 5), data = z, weights = hhwtrpm) }; m }
  prof_E <- build_profile(iw); prof_B <- build_profile(12); prof_ENS <- lapply(12:iw, build_profile)
  pred_cell <- function(ml, s, q, aa) { m <- ml[[paste(s, q)]]; if (is.null(m)) rep(NA_real_, length(aa)) else as.numeric(predict(m, data.frame(age = aa))) }
  pred_ens  <- function(s, q, aa) { Pm <- sapply(prof_ENS, function(pl) pred_cell(pl, s, q, aa)); if (is.null(dim(Pm))) mean(Pm, na.rm = TRUE) else rowMeans(Pm, na.rm = TRUE) }
  # every person x held-out horizon
  cmp <- idx[, .(xwaveid, hgsex, seifa_q, age_base = age, ghb, w = hhwtrpm)]
  cmp <- cmp[rep(seq_len(.N), each = length(VAL))][, k := rep(VAL - iw, times = nrow(idx))]
  cmp[, age_att := age_base + k]
  cmp <- merge(cmp, real, by = c("xwaveid", "k"), all.x = TRUE)
  cmp <- merge(cmp, long_pred, by = c("xwaveid", "k"), all.x = TRUE)
  cmp[, `:=`(util_xsE = NA_real_, util_xsB = NA_real_, util_ens = NA_real_, util_rod = NA_real_)]
  for (s in 1:2) for (q in 1:5) { r <- cmp[, which(hgsex == s & seifa_q == q & is.finite(age_att))]; if (!length(r)) next
    aa <- cmp$age_att[r]
    set(cmp, r, "util_xsE", pred_cell(prof_E, s, q, aa)); set(cmp, r, "util_xsB", pred_cell(prof_B, s, q, aa))
    set(cmp, r, "util_ens", pred_ens(s, q, aa));         set(cmp, r, "util_rod", rodda_lookup(s, q, aa)) }
  # inverse probability of an observed held-out SF-6D (sensitivity weight)
  cmp[, w_ipcw := w]
  for (kk in sort(unique(cmp$k))) { dd <- cmp[k == kk]; dd[, obs := as.integer(is.finite(sf6d_real))]
    fit <- tryCatch(glm(obs ~ ns(age_base, 3) + factor(hgsex) + factor(seifa_q) + ghb, data = dd, family = binomial), error = function(e) NULL)
    if (!is.null(fit)) { p <- pmin(pmax(predict(fit, dd, type = "response"), 0.05), 1); cmp[k == kk, w_ipcw := w / p] } }
  approaches <- c(Longitudinal = "util_long", `Cross-sec end-year` = "util_xsE", `Cross-sec begin-year` = "util_xsB", `Cross-sec ensemble` = "util_ens", `Rodda 2025` = "util_rod")
  sub_age <- function(ac) cmp[age_base >= ac - AGE_HW & age_base <= ac + AGE_HW & is.finite(sf6d_real) & is.finite(util_long)]
  # four metrics: individual RMSE, RMSE of the five SEIFA means, Q5-Q1 gap error, within-quintile SD error
  met <- rbindlist(lapply(AGES, function(ac) { sc <- sub_age(ac); if (!nrow(sc)) return(NULL)
    rbindlist(lapply(names(approaches), function(a) { pcol <- approaches[[a]]; sc2 <- sc[is.finite(get(pcol))]
      qd <- sc2[, .(rm = weighted.mean(sf6d_real, w), pm = weighted.mean(get(pcol), w), rsd = wsd2(sf6d_real, w), psd = wsd2(get(pcol), w)), by = seifa_q]
      g <- function(col) { v5 <- qd[seifa_q == 5, get(col)]; v1 <- qd[seifa_q == 1, get(col)]; if (length(v5) == 1 && length(v1) == 1) v5 - v1 else NA_real_ }
      data.table(window = iw, age = ac, approach = a, N = nrow(sc2),
                 ind_RMSE = sqrt(weighted.mean((sc2[[pcol]] - sc2$sf6d_real)^2, sc2$w)), ind_RMSE_ipcw = sqrt(weighted.mean((sc2[[pcol]] - sc2$sf6d_real)^2, sc2$w_ipcw)),
                 groupmean_RMSE = sqrt(mean((qd$pm - qd$rm)^2)), gap_real = g("rm"), gap_pred = g("pm"), gap_err = abs(g("pm") - g("rm")),
                 spread_real = mean(qd$rsd), spread_pred = mean(qd$psd), spread_err = sqrt(mean((qd$psd - qd$rsd)^2))) })) }))
  # person-cluster bootstrap of longitudinal minus end-year cross-sectional, ages 45 and 65
  boot_age <- function(ac, B = N_BOOT) { sc <- sub_age(ac)[is.finite(util_xsE)]; if (nrow(sc) < 50) return(NULL)
    ids <- unique(sc$xwaveid); dif <- matrix(NA_real_, B, 3)
    qstat <- function(dd) { qd <- dd[, .(rm = weighted.mean(sf6d_real, w), lpm = weighted.mean(util_long, w), epm = weighted.mean(util_xsE, w),
                                          rsd = wsd2(sf6d_real, w), lsd = wsd2(util_long, w), esd = wsd2(util_xsE, w)), by = seifa_q]
      gap <- function(cc) { v5 <- qd[seifa_q == 5, get(cc)]; v1 <- qd[seifa_q == 1, get(cc)]; if (length(v5) == 1 && length(v1) == 1) v5 - v1 else NA_real_ }
      c(mse = weighted.mean((dd$util_long - dd$sf6d_real)^2, dd$w) - weighted.mean((dd$util_xsE - dd$sf6d_real)^2, dd$w),
        gap = abs(gap("lpm") - gap("rm")) - abs(gap("epm") - gap("rm")),
        spread = sqrt(mean((qd$lsd - qd$rsd)^2)) - sqrt(mean((qd$esd - qd$rsd)^2))) }
    for (b in 1:B) { db <- merge(data.table(xwaveid = sample(ids, length(ids), TRUE)), sc, by = "xwaveid", allow.cartesian = TRUE); dif[b, ] <- qstat(db) }
    data.table(window = iw, age = ac, metric = c("ind_MSE_diff", "gap_err_diff", "spread_err_diff"), est = qstat(sc),
               lo = apply(dif, 2, quantile, .025, na.rm = TRUE), hi = apply(dif, 2, quantile, .975, na.rm = TRUE)) }
  # longitudinal model against the end-year profile in every horizon cell (window x baseline age x years ahead):
  # the comparison by target year of Appendix Section S5.4
  cells <- rbindlist(lapply(AGES, function(ac) { sc <- sub_age(ac)[is.finite(util_xsE)]; if (!nrow(sc)) return(NULL)
    sc[, .(window = iw, age = ac, target = 2000L + iw + k[1], N = .N, W = sum(w), rmse_long = sqrt(weighted.mean((util_long - sf6d_real)^2, w)),
           rmse_xsE = sqrt(weighted.mean((util_xsE - sf6d_real)^2, w))), keyby = k] }))
  list(metrics = met, boot = rbindlist(lapply(c(45, 65), boot_age)), cells = cells)
}
wsd2 <- function(x, w) sqrt(weighted.mean((x - weighted.mean(x, w))^2, w))   # weighted SD as in the June validation script
UV <- lapply(WINDOWS, uval_window)
OUT$uval_metrics <- rbindlist(lapply(UV, `[[`, "metrics"))          # Table 2 Panel A (window 19, ages 25-65), Table S5.1
OUT$uval_boot    <- rbindlist(lapply(UV, `[[`, "boot"))             # Table S5.2
OUT$uval_horizons <- rbindlist(lapply(UV, `[[`, "cells"))[, .(window, age, k, target, N, W, rmse_long, rmse_xsE)]   # Section S5.4 (target years; N person-waves, W their weight)
OUT$uval_scoreboard <- OUT$uval_metrics[age %in% c(45, 65) & approach %in% c("Longitudinal", "Cross-sec end-year"),
  .(ind = mean(ind_RMSE), gm = mean(groupmean_RMSE), gap = mean(gap_err), spread = mean(spread_err)), by = .(approach, age)]   # Table S5.3
OUT$uval_within_sd <- merge(OUT$uval_metrics[, .(pred = mean(spread_pred)), by = .(age, approach)],
                            OUT$uval_metrics[approach == "Longitudinal", .(realised = mean(spread_real)), by = age], by = "age")   # Figure S5.1
print(OUT$uval_metrics[window == PRIMARY & age <= 65, .(age, approach, ind = round(ind_RMSE, 4), gm = round(groupmean_RMSE, 4), gap = round(gap_err, 4), sd = round(spread_err, 4))])

################################################################################
# SECTION 3: EVERY RULE GIVEN THE SAME BASELINE INFORMATION (Table 2 Panel B, Tables S5.4-S5.6)
################################################################################
# Held-out observed SF-6D (from the Waves 12-24 panel) against the type curve plus each anchor rule,
# on a common set of person-waves (people with at least one observed SF-6D in the training waves)
observed <- as.data.frame(P24[is.finite(ghsf6d_orig) & ghsf6d_orig >= 0, .(xwaveid, year, actual = ghsf6d_orig)])
RULES <- c("long_full", "long_no_offset", "long_shrink50", "long_decay5", "long_anchor3", "long_eb", "long_eb3", "locf", "xs", "xs_anchored")
rules_window <- function(iw) {
  Wi <- W[[as.character(iw)]]; panel <- as.data.frame(Wi$panel); models <- Wi$umods
  idx <- as.data.frame(Wi$P$res); idx$q <- ceiling(as.numeric(idx$hhsad10_imp) / 2)
  idx <- idx[is.finite(idx$hhwtrpm) & idx$hhwtrpm > 0 & is.finite(idx$q), ]
  # audit of the window: deaths after the window, imputation rows using the death indicator, transition gaps
  pmat <- readRDS(Wi$mice)$predictorMatrix
  ord <- panel[order(panel$xwaveid, panel$year), ]; tr <- ord[ord$year < iw & !is.na(ord$inc_q), ]
  same <- tr$xwaveid[-nrow(tr)] == tr$xwaveid[-1]; gaps <- diff(tr$year)[same]
  audit <- data.frame(window = iw, training_people = length(unique(panel$xwaveid)),
                      future_deaths = sum(!duplicated(panel$xwaveid) & is.finite(panel$yodeath) & panel$yodeath > 2000 + iw, na.rm = TRUE),
                      imputation_rows_using_death = sum(pmat[, "isdeath"] != 0), transition_pairs = length(gaps),
                      nonannual_transition_pairs = sum(gaps != 1), max_transition_gap = max(gaps))
  # single-observation offset; three most recent observed residuals; shrunk anchors (lambda from 01)
  idx$base_model <- NA_real_
  for (s in 1:2) { r <- idx$hgsex == s; idx$base_model[r] <- predict(models[[s]], newdata = idx[r, ]) }
  idx$offset <- idx$ghsf6d_imp - idx$base_model
  hist <- panel[panel$xwaveid %in% idx$xwaveid & is.finite(panel$ghsf6d_orig) & panel$ghsf6d_orig >= 0, ]
  hist$fit <- NA_real_
  for (s in 1:2) { r <- hist$hgsex == s; hist$fit[r] <- predict(models[[s]], newdata = hist[r, ]) }
  hist$residual <- hist$ghsf6d_orig - hist$fit
  hist <- hist[order(hist$xwaveid, -hist$year), ]; hist <- hist[ave(hist$year, hist$xwaveid, FUN = seq_along) <= 3, ]
  anchor <- aggregate(residual ~ xwaveid, data = hist, FUN = mean); count <- aggregate(residual ~ xwaveid, data = hist, FUN = length)
  idx$anchor3 <- anchor$residual[match(idx$xwaveid, anchor$xwaveid)]; idx$anchor_n <- count$residual[match(idx$xwaveid, count$xwaveid)]
  j <- match(idx$xwaveid, Wi$P$res$xwaveid); lam <- Wi$P$lambda$lambda[idx$hgsex]
  idx$eb_all <- ifelse(is.na(idx$anchor3), NA, Wi$P$anchors$eb[j])
  n3 <- pmin(Wi$P$res$n_obs_sf[j], 3); idx$eb3 <- n3 / (n3 + lam) * idx$anchor3
  cmp <- merge(idx, observed[observed$year > iw, c("xwaveid", "year", "actual")], by = "xwaveid", suffixes = c("", "_validation"))
  cmp$k <- cmp$year_validation - iw; cmp$age_base <- cmp$age; cmp$age <- cmp$age_base + cmp$k
  cmp$raw <- NA_real_
  for (s in 1:2) { r <- cmp$hgsex == s; cmp$raw[r] <- predict(models[[s]], newdata = cmp[r, ]) }
  cmp$long_full      <- clip(cmp$raw + cmp$offset)
  cmp$long_no_offset <- clip(cmp$raw)
  cmp$long_shrink50  <- clip(cmp$raw + 0.5 * cmp$offset)
  cmp$long_decay5    <- clip(cmp$raw + 2^(-cmp$k / 5) * cmp$offset)
  cmp$long_anchor3   <- clip(cmp$raw + cmp$anchor3)
  cmp$long_eb        <- clip(cmp$raw + cmp$eb_all)
  cmp$long_eb3       <- clip(cmp$raw + cmp$eb3)
  cmp$locf           <- clip(cmp$ghsf6d_imp)
  cmp$xs <- cmp$xs_anchored <- NA_real_
  panel$q <- ceiling(as.numeric(panel$hhsad10_imp) / 2)
  for (s in 1:2) for (q in 1:5) {
    dd <- panel[panel$year == iw & panel$hgsex == s & panel$q == q & is.finite(panel$ghsf6d_imp) & is.finite(panel$hhwtrpm) & panel$hhwtrpm > 0, ]
    if (nrow(dd) < 51) next
    m <- lm(ghsf6d_imp ~ ns(age, df = 5), data = dd, weights = hhwtrpm); r <- cmp$hgsex == s & cmp$q == q
    pred <- predict(m, newdata = cmp[r, ]); base <- predict(m, newdata = data.frame(age = cmp$age_base[r]))
    cmp$xs[r] <- clip(pred); cmp$xs_anchored[r] <- clip(pred + cmp$ghsf6d_imp[r] - base)
  }
  met <- list(); hh <- list()
  for (ac in AGES) {
    d <- cmp[abs(cmp$age_base - ac) <= 3, ]; d <- d[complete.cases(d[, c("actual", "hhwtrpm", "q", RULES)]), ]; if (!nrow(d)) next
    for (a in RULES) { w <- d$hhwtrpm; p <- d[[a]]; y <- d$actual
      mq <- sapply(1:5, function(q) { r <- d$q == q; c(real = wmean(y[r], w[r]), pred = wmean(p[r], w[r]), real_sd = wsd(y[r], w[r]), pred_sd = wsd(p[r], w[r])) })
      met[[paste(ac, a)]] <- data.frame(window = iw, age = ac, approach = a, n_rows = nrow(d), n_people = length(unique(d$xwaveid)),
        RMSE = sqrt(wmean((p - y)^2, w)), bias = wmean(p - y, w), groupmean_RMSE = sqrt(mean((mq["real", ] - mq["pred", ])^2)),
        gap_real = mq["real", 5] - mq["real", 1], gap_pred = mq["pred", 5] - mq["pred", 1], spread_real = mean(mq["real_sd", ]), spread_pred = mean(mq["pred_sd", ]),
        spread_error = sqrt(mean((mq["real_sd", ] - mq["pred_sd", ])^2)), anchor_three_fraction = mean(d$anchor_n >= 3))
      for (k in sort(unique(d$k))) { r <- d$k == k; hh[[paste(ac, a, k)]] <- data.frame(window = iw, age = ac, k = k, approach = a, n = sum(r), RMSE = sqrt(wmean((p[r] - y[r])^2, w[r])), bias = wmean(p[r] - y[r], w[r])) } }
  }
  list(cmp = as.data.table(cmp[, c("xwaveid", "age_base", "k", "hgsex", "q", "hhwtrpm", "actual", "anchor_n", RULES)]),
       metrics = rbindlist(met), horizons = rbindlist(hh), audit = audit)
}
RW <- lapply(WINDOWS, rules_window); names(RW) <- as.character(WINDOWS)
OUT$rules_metrics  <- rbindlist(lapply(RW, `[[`, "metrics"))     # Table 2 Panel B and Table S5.4 (window 19), Table S5.6
OUT$rules_horizons <- rbindlist(lapply(RW, `[[`, "horizons"))
OUT$window_audit   <- rbindlist(lapply(RW, `[[`, "audit"))
# person-cluster bootstrap of the RMSE difference, each rule minus the permanent single-observation offset
boot_rules <- function(x, rules, ref = "long_full", B = N_BOOT) rbindlist(lapply(rules, function(a) {
  ag <- x[, .(ws = sum(hhwtrpm), l = sum(hhwtrpm * (get(ref) - actual)^2), a = sum(hhwtrpm * (get(a) - actual)^2)), keyby = xwaveid]; n <- nrow(ag)
  boot <- replicate(B, { r <- sample.int(n, n, TRUE); sw <- sum(ag$ws[r]); sqrt(sum(ag$a[r]) / sw) - sqrt(sum(ag$l[r]) / sw) })
  data.table(comparator = if (ref == "long_full") a else paste(a, "minus", ref), diff = sqrt(sum(ag$a) / sum(ag$ws)) - sqrt(sum(ag$l) / sum(ag$ws)),
             lower = quantile(boot, .025), upper = quantile(boot, .975), n_people = n) }))
common_set <- function(cmp, ac) { x <- cmp[abs(age_base - ac) <= 3]; x[complete.cases(x[, c("actual", "hhwtrpm", "q", RULES), with = FALSE])] }
# (a) the September 2026 rules (Table S5.5 rows 1-3 and 5-8): one random-number stream, primary split
set.seed(20260911)
OUT$rules_boot <- rbindlist(lapply(c(45, 65), function(ac) cbind(window = PRIMARY, age = ac,
  boot_rules(common_set(RW[[as.character(PRIMARY)]]$cmp, ac), c("long_no_offset", "long_shrink50", "long_decay5", "long_anchor3", "locf", "xs", "xs_anchored")))))
# (b) the shrunk anchors (Table S5.5 row 4 and last row): a second stream with the same seed, every window
OUT$rules_boot_eb <- rbindlist(lapply(WINDOWS, function(iw) { set.seed(20260911)
  rbindlist(lapply(c(45, 65), function(ac) { x <- common_set(RW[[as.character(iw)]]$cmp, ac)
    cbind(window = iw, age = ac, rbind(boot_rules(x, c("long_anchor3", "long_eb", "long_eb3", "long_shrink50")), boot_rules(x, "long_eb", ref = "long_anchor3"))) })) }))
print(OUT$rules_metrics[window == PRIMARY & age %in% c(25, 45, 65), .(age, approach, RMSE = round(RMSE, 4), sd = round(spread_pred, 3))])

################################################################################
# SECTION 4: INCOME TRANSITIONS (Figure 2, Tables S6.1, S6.6, S6.7)
################################################################################
# 4.1 Held-out one-year transitions (Waves INDEX to 24, positive continuing-sample weight)
held_out <- function(iw) { tr <- P24[is.finite(iq) & is.finite(hhwtrpm) & hhwtrpm > 0, .(xwaveid, year, age, hgsex, iq, w = hhwtrpm, sf = ghsf6d_imp)]
  tr[, `:=`(iq_next = shift(iq, -1), yr_next = shift(year, -1)), by = xwaveid]; tr[is.finite(iq_next) & yr_next == year + 1 & year >= iw] }
ll <- function(Pm, oj, w) -weighted.mean(log(pmax(1e-6, Pm[cbind(seq_along(oj), oj)])), w)
pr <- function(m, h) predict(m, newdata = data.frame(inc_q = factor(h$iq, levels = 1:5), age = h$age, hgsex = factor(h$hgsex, levels = c(1, 2))), type = "probs")
TM <- list(); P1 <- list()
for (iw in WINDOWS) { hold <- held_out(iw); pp <- pr(W[[as.character(iw)]]$markov, hold); oj <- hold$iq_next
  TM[[as.character(iw)]] <- rbindlist(lapply(1:5, function(i) { id <- which(hold$iq == i); w <- hold$w[id]
    data.table(window = iw, from = i, to = 1:5, obs = sapply(1:5, function(j) weighted.mean(oj[id] == j, w)), pred = as.numeric(apply(pp[id, , drop = FALSE], 2, weighted.mean, w = w))) }))
  P1[[as.character(iw)]] <- data.table(window = iw, n = nrow(pp), matrix_RMSE = sqrt(mean((TM[[as.character(iw)]]$pred - TM[[as.character(iw)]]$obs)^2)),
                                       logloss = ll(pp, oj, hold$w), pct_moved = weighted.mean(hold$iq != oj, hold$w)) }
OUT$transition_matrices <- rbindlist(TM)   # Figure 2 (window 19)
OUT$transition_accuracy <- rbindlist(P1)   # Table S6.1

# 4.2 Training pairs that span more than one year, and a refit on one-year pairs only
pairs <- function(Pn, last_year) { tr <- Pn[year >= 12 & year <= last_year & !is.na(iq), .(xwaveid, year, age, hgsex, iq, sf = ghsf6d_imp)][order(xwaveid, year)]
  tr[, `:=`(iq_next = shift(iq, -1), yr_next = shift(year, -1)), by = xwaveid]; tr[!is.na(iq_next)][, gap := yr_next - year][] }
P19 <- copy(W[["19"]]$panel)[, `:=`(iq = as.integer(as.character(inc_q)), year = as.integer(year), age = as.numeric(age))]
tr24 <- pairs(P24, 23); tr19 <- pairs(P19, 18)
fitm <- function(tr) multinom(inc_q_next ~ inc_q + age + hgsex, data = tr[, .(inc_q_next = factor(iq_next, 1:5), inc_q = factor(iq, 1:5), age, hgsex = factor(hgsex, 1:2))], trace = FALSE, maxit = 500)
m24_ann <- fitm(tr24[gap == 1]); m19_ann <- fitm(tr19[gap == 1])
g24 <- transition_grid(W[["24"]]$markov, 20:100); g24a <- transition_grid(m24_ann, 20:100)
OUT$transition_pairs <- data.table(model = c("12-24", "12-19"), pairs = c(nrow(tr24), nrow(tr19)), non_annual = c(sum(tr24$gap > 1), sum(tr19$gap > 1)),
                                   max_gap = c(max(tr24$gap), max(tr19$gap)), max_abs_change_prob = c(max(abs(g24$P - g24a$P)), NA))

# 4.3 Held-out log loss of the model against simple benchmarks (Table S6.6), 12-19 training pairs
hold <- held_out(19)
M_all <- prop.table(table(factor(tr19$iq, 1:5), factor(tr19$iq_next, 1:5)), 1)
M_ann <- prop.table(table(factor(tr19[gap == 1]$iq, 1:5), factor(tr19[gap == 1]$iq_next, 1:5)), 1)
M_sex <- lapply(1:2, function(s) prop.table(table(factor(tr19[gap == 1 & hgsex == s]$iq, 1:5), factor(tr19[gap == 1 & hgsex == s]$iq_next, 1:5)), 1))
M_sexage <- tr19[gap == 1][, ab := 10 * floor(age / 10)][, .N, by = .(hgsex, ab, iq, iq_next)][, p := N / sum(N), by = .(hgsex, ab, iq)]
P_sexage <- { h <- copy(hold)[, ab := pmin(10 * floor(age / 10), 80)]; k <- merge(h[, .(r = .I, hgsex, ab, iq)], M_sexage, by = c("hgsex", "ab", "iq"), all.x = TRUE, allow.cartesian = TRUE); k <- k[!is.na(p)]
  Pm <- matrix(0, nrow(h), 5); Pm[cbind(k$r, k$iq_next)] <- k$p; Pm[rowSums(Pm) == 0, ] <- 0.2; Pm }
marg <- prop.table(table(factor(hold$iq_next, 1:5)))
hq <- P24[!is.na(iq), .(xwaveid, year, iq)][order(xwaveid, year)][, qbar := cumsum(iq) / seq_len(.N), by = xwaveid]
hold2 <- merge(hold, hq[, .(xwaveid, year, qbar)], by = c("xwaveid", "year"))
OUT$transition_logloss <- data.table(
  predictor = c("Markov model (12-19)", "Markov model refitted on one-year pairs", "5x5 matrix, all training pairs", "5x5 matrix, one-year pairs",
                "5x5 matrix by sex", "5x5 matrix by sex and ten-year age band", "Marginal distribution of destinations", "Uniform (1/5)", "History-dependent model (12-19 fit)"),
  logloss = c(ll(pr(W[["19"]]$markov, hold), hold$iq_next, hold$w), ll(pr(m19_ann, hold), hold$iq_next, hold$w),
              ll(M_all[hold$iq, ], hold$iq_next, hold$w), ll(M_ann[hold$iq, ], hold$iq_next, hold$w),
              ll(t(sapply(seq_len(nrow(hold)), function(i) M_sex[[hold$hgsex[i]]][hold$iq[i], ])), hold$iq_next, hold$w),
              ll(P_sexage, hold$iq_next, hold$w), ll(matrix(rep(as.numeric(marg), each = nrow(hold)), nrow(hold)), hold$iq_next, hold$w), log(5),
              ll(predict(W[["19"]]$alt$history, newdata = data.frame(inc_q = factor(hold2$iq, 1:5), qbar = hold2$qbar, age = hold2$age, hgsex = factor(hold2$hgsex, 1:2)), type = "probs"), hold2$iq_next, hold2$w)))

# 4.4 Observed income mobility over 1, 3, 5 and 10 years against the mobility implied by the models (Table S6.7)
obs_pairs_k <- function(k) { x <- P24[is.finite(iq) & is.finite(hhwtrpm) & hhwtrpm > 0, .(xwaveid, year, age, hgsex, iq)]
  m <- merge(x, x[, .(xwaveid, year = year - k, iq_k = iq)], by = c("xwaveid", "year")); m[, k := k]; m }
kstep_grid <- function(tg, k, ages = 20:100) { A <- array(NA_real_, c(2, length(ages), 5, 5))
  for (s in 1:2) for (ai in seq_along(ages)) { M <- diag(5)
    for (j in 0:(k - 1)) { a <- min(max(ages[ai] + j, tg$age0), tg$age0 + dim(tg$P)[2] - 1); M <- M %*% tg$P[s, a - tg$age0 + 1, , ] }
    A[s, ai, , ] <- M }
  list(A = A, ages = ages) }
implied_rows <- function(kg, age0, sex, q0) { ai <- pmin(pmax(round(age0), min(kg$ages)), max(kg$ages)) - min(kg$ages) + 1
  t(sapply(seq_along(age0), function(i) kg$A[sex[i], ai[i], q0[i], ])) }
summ <- function(from, Pm) { dq <- abs(outer(from, 1:5, "-")); c(moved = mean(rowSums(Pm * (dq > 0))), moved2 = mean(rowSums(Pm * (dq >= 2))), mean_abs = mean(rowSums(Pm * dq))) }
trh <- P24[year <= 23 & !is.na(iq), .(xwaveid, year, age, hgsex, iq)][order(xwaveid, year)]
trh[, qbar := cumsum(iq) / seq_len(.N), by = xwaveid]
trh[, `:=`(iq_next = shift(iq, -1), yr_next = shift(year, -1)), by = xwaveid]; trh <- trh[!is.na(iq_next)]
hist_n <- trh[, .(year, qbar, nb = seq_len(.N)), by = xwaveid]        # the person's running mean and the count behind it
sim_hist_k <- function(m, k, n_paths = 20) {
  dd <- data.table(xwaveid = m$xwaveid, hgsex = m$hgsex, age = m$age, inc_q = factor(m$iq, 1:5))
  hb <- merge(m[, .(xwaveid, year)], hist_n, by = c("xwaveid", "year"), all.x = TRUE)
  hb[is.na(qbar), `:=`(qbar = as.numeric(dd$inc_q[.I]), nb = 1)]
  pth <- income_paths(dd, multinom_prob_fun(W[["24"]]$alt$history), n_paths = n_paths, seed = 3, qbar0 = hb$qbar, nbar0 = hb$nb, horizon = k)
  t(sapply(seq_along(pth), function(i) { M <- pth[[i]]; if (is.null(M) || ncol(M) <= k) return(rep(NA, 5)); tabulate(M[, k + 1], 5) / nrow(M) })) }
B_l <- coef(W[["24"]]$alt$twolag); cn_l <- colnames(B_l)
prob_lag <- function(q, qp, age, sex) { X <- matrix(0, length(q), length(cn_l), dimnames = list(NULL, cn_l)); X[, "(Intercept)"] <- 1
  for (k2 in 2:5) { X[, paste0("inc_q", k2)] <- as.numeric(q == k2); X[, paste0("inc_q_prev", k2)] <- as.numeric(qp == k2) }
  X[, "age"] <- age; X[, "hgsex2"] <- as.numeric(sex == 2); eta <- cbind(0, X %*% t(B_l)); e <- exp(eta - apply(eta, 1, max)); e / rowSums(e) }
trl <- copy(trh)[, iq_prev := shift(iq, 1), by = xwaveid][!is.na(iq_prev)]
sim_lag_k <- function(m, k, n_paths = 10) {
  prev <- merge(m[, .(r = .I, xwaveid, year)], trl[, .(xwaveid, year, iq_prev)], by = c("xwaveid", "year"), all.x = TRUE)[order(r)]
  qp0 <- ifelse(is.na(prev$iq_prev), m$iq, prev$iq_prev)
  set.seed(4); acc <- matrix(0, nrow(m), 5)
  for (p in seq_len(n_paths)) { q <- m$iq; qp <- qp0
    for (j in seq_len(k)) { Pm <- prob_lag(q, qp, m$age + j - 1, m$hgsex); u <- runif(length(q)); cs <- Pm %*% upper.tri(diag(5), diag = TRUE)
      nq <- 1L + rowSums(u > cs[, 1:4, drop = FALSE]); qp <- q; q <- nq }
    acc[cbind(seq_along(q), q)] <- acc[cbind(seq_along(q), q)] + 1 }
  acc / n_paths }
tg24 <- transition_grid(W[["24"]]$markov, 15:110)
OUT$mobility <- rbindlist(lapply(c(1, 3, 5, 10), function(k) { m <- obs_pairs_k(k)
  oh <- matrix(0, nrow(m), 5); oh[cbind(seq_len(nrow(m)), m$iq_k)] <- 1
  rbind(data.table(k = k, n_pairs = nrow(m), source = "observed", t(summ(m$iq, oh))),
        data.table(k = k, n_pairs = nrow(m), source = "first-order model", t(summ(m$iq, implied_rows(kstep_grid(tg24, k), m$age, m$hgsex, m$iq)))),
        data.table(k = k, n_pairs = nrow(m), source = "history-dependent model", t(summ(m$iq, sim_hist_k(m, k, n_paths = 10)))),
        data.table(k = k, n_pairs = nrow(m), source = "two-lag model", t(summ(m$iq, sim_lag_k(m, k, n_paths = 10))))) }))
print(OUT$mobility)

# 4.5 Does current SF-6D predict the next income move? (reverse causality; one-year 12-19 pairs)
trs <- tr19[gap == 1 & is.finite(sf)]
ms <- multinom(inc_q_next ~ inc_q + age + hgsex + sf, data = trs[, .(inc_q_next = factor(iq_next, 1:5), inc_q = factor(iq, 1:5), age, hgsex = factor(hgsex, 1:2), sf)], trace = FALSE, maxit = 500)
pp <- predict(ms, newdata = data.frame(inc_q = factor(3, 1:5), age = 45, hgsex = factor(1, 1:2), sf = c(0.6, 0.9)), type = "probs")
OUT$transition_sf6d <- data.table(dest = 2:5, coef_sf = coef(ms)[, "sf"], p_down_Q3_men45_sf06 = sum(pp[1, 1:2]), p_down_Q3_men45_sf09 = sum(pp[2, 1:2]),
  # held-out log loss with and without SF-6D on the transitions of Table S6.6 (the model without is the one-year-pairs refit)
  logloss_with_sf = ll(predict(ms, newdata = data.frame(inc_q = factor(hold$iq, 1:5), age = hold$age, hgsex = factor(hold$hgsex, 1:2), sf = hold$sf), type = "probs"), hold$iq_next, hold$w),
  logloss_without_sf = ll(pr(m19_ann, hold), hold$iq_next, hold$w), n_heldout = nrow(hold))

################################################################################
# SECTION 5: STATIC VERSUS DYNAMIC IN THE VALIDATION WINDOWS (Table 4, Table S6.4, Figure S6.1)
################################################################################
# one income path per person, uncalibrated, single-observation offset, continuing-sample weight
P3 <- list(); BYIQ <- list()
for (iw in WINDOWS) { r <- W[[as.character(iw)]]$P$res
  m <- r[, .(xwaveid, iq = as.integer(as.character(inc_q)), q = ceiling(as.numeric(hhsad10_imp) / 2), w = hhwtrpm, LE_s = LE_static, QALE_s = QALE_static_published, LE_d = LE_dyn1, QALE_d = QALE_dyn1_published)]
  m <- m[is.finite(w) & w > 0][, `:=`(dLE = LE_d - LE_s, dQALE = QALE_d - QALE_s)]
  BYIQ[[as.character(iw)]] <- m[is.finite(iq), .(window = iw, N = .N, LE_static = weighted.mean(LE_s, w), LE_dynamic = weighted.mean(LE_d, w),
                                                 dLE = weighted.mean(dLE, w), dQALE = weighted.mean(dQALE, w)), by = iq][order(iq)]
  byq <- m[is.finite(q), .(LE_s = weighted.mean(LE_s, w), LE_d = weighted.mean(LE_d, w), QALE_s = weighted.mean(QALE_s, w), QALE_d = weighted.mean(QALE_d, w)), by = q][order(q)]
  set.seed(11); bm <- replicate(N_BOOT, { s <- m[sample(.N, .N, TRUE)]; c(weighted.mean(s$dLE, s$w), weighted.mean(s$dQALE, s$w)) })
  P3[[as.character(iw)]] <- data.table(window = iw, mean_dLE = weighted.mean(m$dLE, m$w), dLE_lo = quantile(bm[1, ], .025), dLE_hi = quantile(bm[1, ], .975),
    mean_dQALE = weighted.mean(m$dQALE, m$w), dQALE_lo = quantile(bm[2, ], .025), dQALE_hi = quantile(bm[2, ], .975),
    gap_LE_static = byq[q == 5, LE_s] - byq[q == 1, LE_s], gap_LE_dynamic = byq[q == 5, LE_d] - byq[q == 1, LE_d],
    gap_QALE_static = byq[q == 5, QALE_s] - byq[q == 1, QALE_s], gap_QALE_dynamic = byq[q == 5, QALE_d] - byq[q == 1, QALE_d]) }
OUT$static_dynamic_windows <- rbindlist(P3)          # Table S6.4
OUT$static_dynamic_by_income <- rbindlist(BYIQ)      # Table 4 Panel B (window 19), Figure S6.1
# Table 4 Panel A: primary split, 1,000 person bootstrap replicates
r19 <- W[["19"]]$P$res
m19 <- r19[, .(w = hhwtrpm, LE_s = LE_static, LE_d = LE_dyn1, Q_s = QALE_static_published, Q_d = QALE_dyn1_published, sq = ceiling(as.numeric(hhsad10_imp) / 2))][is.finite(w) & w > 0]
m19[, `:=`(dLE = LE_d - LE_s, dQ = Q_d - Q_s)]
set.seed(11); bm <- replicate(1000, { s <- m19[sample(.N, .N, TRUE)]; c(wmean(s$dLE, s$w), wmean(s$dQ, s$w)) })
byq <- m19[is.finite(sq), .(LE_s = wmean(LE_s, w), LE_d = wmean(LE_d, w), Q_s = wmean(Q_s, w), Q_d = wmean(Q_d, w)), keyby = sq]
OUT$table4 <- m19[, .(LE_s = wmean(LE_s, w), LE_d = wmean(LE_d, w), Q_s = wmean(Q_s, w), Q_d = wmean(Q_d, w), sd_s = wsd(LE_s, w), sd_d = wsd(LE_d, w),
                      dLE_abs = wmean(abs(dLE), w), dQ_abs = wmean(abs(dQ), w))][
  , `:=`(dLE_lo = quantile(bm[1, ], .025), dLE_hi = quantile(bm[1, ], .975), dQ_lo = quantile(bm[2, ], .025), dQ_hi = quantile(bm[2, ], .975),
         gapLE_s = byq[sq == 5, LE_s] - byq[sq == 1, LE_s], gapLE_d = byq[sq == 5, LE_d] - byq[sq == 1, LE_d],
         gapQ_s = byq[sq == 5, Q_s] - byq[sq == 1, Q_s], gapQ_d = byq[sq == 5, Q_d] - byq[sq == 1, Q_d])][]
# mean absolute dynamic-minus-static difference with one and with 30 paths (primary split)
w19 <- pmax(r19$hhwtrpm, 0); ok19 <- w19 > 0 & is.finite(r19$LE_static) & is.finite(r19$LE_dyn30) & is.finite(r19$LE_dyn1)
OUT$mean_abs_change <- data.table(LE_1path = weighted.mean(abs(r19$LE_dyn1 - r19$LE_static)[ok19], w19[ok19]), LE_30paths = weighted.mean(abs(r19$LE_dyn30 - r19$LE_static)[ok19], w19[ok19]),
                                  QALE_1path = weighted.mean(abs(r19$QALE_dyn1_published - r19$QALE_static_published)[ok19], w19[ok19]),
                                  QALE_30paths = weighted.mean(abs(r19$QALE_dyn30_published - r19$QALE_static_published)[ok19], w19[ok19]))
# one simulated path against the mean of 30 for the same people (primary split): paired differences in residual LE (Section S6.4)
one30 <- function(sel) { dd <- abs(r19$LE_dyn1 - r19$LE_dyn30)[sel]; ww <- w19[sel]; o <- order(dd)
  data.table(n = sum(sel), paired_rmse = sqrt(weighted.mean(dd^2, ww)), mean_abs = weighted.mean(dd, ww), p95_abs = dd[o][which(cumsum(ww[o]) / sum(ww) >= 0.95)[1]]) }
OUT$one_vs_30_validation <- rbindlist(list(all = one30(ok19), `40-49` = one30(ok19 & r19$age >= 40 & r19$age < 50), `60-69` = one30(ok19 & r19$age >= 60 & r19$age < 70)), idcol = "group")
print(OUT$table4)

################################################################################
# SECTION 6: THE ABS SOCIOECONOMIC GRADIENT IN LE (Table 3, Tables S6.2-S6.3)
################################################################################
# Weighted mean residual LE at baseline ages 25, 45 and 65 (+/- 3 years) by sex and SEIFA quintile
# against ABS life expectancy by IRSAD quintile (deciles weighted by the cohort's decile mix)
abs_quintiles <- function(dd, w, abs_long) { ds <- data.table(hgsex = dd$hgsex, decile = as.integer(dd$hhsad10_imp), w = w)[is.finite(decile), .(wd = sum(w)), by = .(hgsex, decile)]
  ds[, q := ceiling(decile / 2)][, share_q := wd / sum(wd), by = .(hgsex, q)]
  merge(copy(abs_long)[, q := ceiling(decile / 2)], ds[, .(hgsex, decile, share_q)], by = c("hgsex", "decile"))[, .(ex = sum(ex * share_q)), by = .(hgsex, q, age_yr)] }
abs_compare <- function(dd, LE_s, LE_d, w_mean, w_abs, abs_long, exact = FALSE, label = "") {
  aq <- abs_quintiles(dd, w_abs, abs_long)
  x <- data.table(hgsex = dd$hgsex, age = dd$age, q = ceiling(as.numeric(dd$hhsad10_imp) / 2), w = w_mean, LE_s = LE_s, LE_d = LE_d)[is.finite(q) & is.finite(w) & is.finite(LE_s) & is.finite(LE_d)]
  if (!exact) {
    mle <- rbindlist(lapply(c(25, 45, 65), function(a) x[age >= a - 3 & age <= a + 3, .(age_c = a, Static = weighted.mean(LE_s, w), Dynamic = weighted.mean(LE_d, w)), by = .(hgsex, q)]))
    ale <- rbindlist(lapply(c(25, 45, 65), function(a) aq[age_yr >= a - 3 & age_yr <= a + 3, .(age_c = a, ABS = mean(ex)), by = .(hgsex, q)]))
  } else {   # each respondent matched to the ABS value at his or her own age
    xa <- merge(x, aq, by.x = c("hgsex", "q", "age"), by.y = c("hgsex", "q", "age_yr"))
    mle <- rbindlist(lapply(c(25, 45, 65), function(a) xa[age >= a - 3 & age <= a + 3, .(age_c = a, Static = weighted.mean(LE_s, w), Dynamic = weighted.mean(LE_d, w), ABS = weighted.mean(ex, w)), by = .(hgsex, q)]))
    ale <- mle[, .(hgsex, q, age_c, ABS)]; mle[, ABS := NULL] }
  m <- merge(mle, ale, by = c("hgsex", "q", "age_c"))
  m[, `:=`(es = Static - ABS, ed = Dynamic - ABS)][, `:=`(es_c = es - mean(es), ed_c = ed - mean(ed)), by = .(hgsex, age_c)]   # level vs shape
  gap <- m[q %in% c(1, 5)][order(hgsex, age_c, q)][, .(gap_static = diff(Static), gap_dynamic = diff(Dynamic), gap_ABS = diff(ABS)), by = .(hgsex, age_c)]
  data.table(label = label, rmse_total_static = sqrt(mean(m$es^2)), rmse_total_dynamic = sqrt(mean(m$ed^2)),
             rmse_shape_static = sqrt(mean(m$es_c^2)), rmse_shape_dynamic = sqrt(mean(m$ed_c^2)),
             gap_rmse_static = sqrt(mean((gap$gap_static - gap$gap_ABS)^2)), gap_rmse_dynamic = sqrt(mean((gap$gap_dynamic - gap$gap_ABS)^2)),
             strata_dynamic_closer_gap = sum(abs(gap$gap_dynamic - gap$gap_ABS) < abs(gap$gap_static - gap$gap_ABS)), cells = list(m)) }
P19r <- W[["19"]]$P; r <- P19r$res
wpm <- pmax(r$hhwtrpm, 0); wps <- pmax(r$hhwtrps, 0)
OUT$abs_rows <- rbind(
  abs_compare(r, r$LE_static_calcoded, r$LE_dyn1_calcoded, r$hhwtrpm, r$hhwtrps, P19r$abs_long, FALSE, "June 2026: one path, calibration weights as coded"),
  abs_compare(r, r$LE_static_calcoded, r$LE_dyn1_calcoded, wpm, wps, P19r$abs_long, FALSE, "as June, negative weight codes removed from the means and the ABS shares"),
  abs_compare(r, r$LE_static_cal, r$LE_dyn1_cal, wpm, wps, P19r$abs_long, FALSE, "Table 3: corrected calibration weights, one path, continuing-sample weight"),
  abs_compare(r, r$LE_static_cal, r$LE_dyn30_cal, wpm, wps, P19r$abs_long, FALSE, "corrected calibration, 30 paths, continuing-sample weight"),
  abs_compare(r, r$LE_static_cal, r$LE_dyn30_cal, wps, wps, P19r$abs_long, FALSE, "corrected calibration, 30 paths, full weight"),
  abs_compare(r, r$LE_static_cal, r$LE_dyn30_cal, wps, wps, P19r$abs_long, TRUE, "Table 3 note: 30 paths, full weight, exact-age matching"),
  abs_compare(r, r$LE_static, r$LE_dyn30, wps, wps, P19r$abs_long, TRUE, "uncalibrated, 30 paths, full weight, exact-age matching"))
# across the validation windows (Table S6.2) and the cells of the primary split (Table S6.3)
OUT$abs_windows <- rbindlist(lapply(WINDOWS, function(iw) { Pw <- W[[as.character(iw)]]$P; rw <- Pw$res
  cbind(window = iw, abs_compare(rw, rw$LE_static_cal, rw$LE_dyn1_cal, pmax(rw$hhwtrpm, 0), pmax(rw$hhwtrps, 0), Pw$abs_long)[, .(rmse_static = rmse_total_static, rmse_dynamic = rmse_total_dynamic)]) }))
OUT$abs_cells <- OUT$abs_rows$cells[[3]][order(hgsex, age_c, q), .(hgsex, age_c, q, ABS, Dynamic, Static)]
OUT$abs_gaps  <- OUT$abs_cells[q %in% c(1, 5)][order(hgsex, age_c, q), .(gap_static = diff(Static), gap_dynamic = diff(Dynamic), gap_ABS = diff(ABS)), by = .(hgsex, age_c)]
OUT$abs_mean_error_by_q <- OUT$abs_cells[, .(static_minus_abs = mean(Static - ABS), dynamic_minus_abs = mean(Dynamic - ABS)), keyby = q]
print(OUT$abs_rows[, !"cells"])

################################################################################
# SECTION 7: PREDICTED AND OBSERVED DEATHS IN 2020-2023, WAVE 19 COHORT (Table S3.6)
################################################################################
d19 <- copy(r19)[, `:=`(died = is.finite(yodeath) & yodeath >= 2020 & yodeath <= 2023, p_static = 1 - S4_static, p_dynamic = 1 - S4_dyn1, q = ceiling(as.numeric(hhsad10_imp) / 2))]
ok <- d19[is.finite(p_dynamic) & hhwtrps > 0 & is.finite(q)]
ok[, risk5 := cut(p_dynamic, quantile(p_dynamic, 0:5 / 5), include.lowest = TRUE, labels = 1:5)]
auc <- function(p, y) { rk <- rank(p); n1 <- sum(y); n0 <- sum(!y); (sum(rk[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
seen <- P24[year > 19, unique(xwaveid)]; ok2 <- ok[xwaveid %in% seen | died]
OUT$deaths_by_risk  <- ok[, .(n = .N, mean_pred_risk = mean(p_dynamic), observed_deaths = sum(died), expected_deaths = sum(p_dynamic)), keyby = risk5][, ratio := observed_deaths / expected_deaths][]
OUT$deaths_by_seifa <- ok[, .(n = .N, observed_deaths = sum(died), expected_static = sum(p_static), expected_dynamic = sum(p_dynamic)), keyby = .(hgsex, q)][
  , `:=`(ratio_static = observed_deaths / expected_static, ratio_dynamic = observed_deaths / expected_dynamic)][]
OUT$deaths_by_age   <- ok[, .(n = .N, observed_deaths = sum(died), expected_dynamic = sum(p_dynamic)), keyby = .(band = pmin(10 * floor(age / 10), 80))][, ratio := observed_deaths / expected_dynamic][]
OUT$deaths_summary <- data.table(n = nrow(ok), observed = sum(ok$died), expected_static = sum(ok$p_static), expected_dynamic = sum(ok$p_dynamic),
                                 auc_dynamic = auc(ok$p_dynamic, ok$died), auc_static = auc(ok$p_static, ok$died), auc_age_sex = auc(ok$age + 0.001 * ok$hgsex, ok$died),
                                 n_seen_again = nrow(ok2), observed_seen = sum(ok2$died), expected_seen = sum(ok2$p_dynamic))
print(OUT$deaths_summary)

################################################################################
# SECTION 8: CHECKS QUOTED IN THE TEXT
################################################################################
# 8.1 Imputed covariate values of the 12-19 fit that belong to people who died after 2019
z <- readRDS(W[["19"]]$mice); ids <- z$data$xwaveid
died_after <- P19[!duplicated(xwaveid) & is.finite(yodeath) & yodeath > 2019, xwaveid]
cells <- rbindlist(lapply(names(z$imp), function(v) { im <- z$imp[[v]]; if (is.null(im) || !nrow(im)) return(NULL)
  data.table(var = sub("_[0-9]+$", "", v), year = as.integer(sub(".*_", "", v)), xwaveid = ids[as.integer(rownames(im))]) }))
cells <- merge(cells, P19[, .(xwaveid, year, used = TRUE)], by = c("xwaveid", "year"), all.x = TRUE)[used == TRUE]
cells[, death_after := xwaveid %in% died_after]
OUT$check_imputed_after_death <- cells[, .(used_imputed_cells = .N, of_post2019_deaths = sum(death_after), people_post2019 = uniqueN(xwaveid[death_after])), keyby = var][
  , uses_death_indicator := var %in% c("edhigh1", "hhsad10", "lssmkf", "mrcurr", "hhs3ra")][]
# 8.2 Wave 24 respondents without a prediction, by weight group; imputed baseline SF-6D
idx <- merge(P24[year == 24], P24[, .(first_year = min(year), any_sf = any(is.finite(ghsf6d_orig) & ghsf6d_orig >= 0), n_obs = sum(is.finite(ghsf6d_orig) & ghsf6d_orig >= 0)), by = xwaveid], by = "xwaveid")
idx[, `:=`(na_surv = is.na(smoker) | is.na(bmi_low) | is.na(college) | is.na(married) | is.na(lsat_low) | is.na(inc_q), na_util = is.na(ghsf6d_imp) | is.na(cohort))]
idx[, wgrp := fifelse(hhwtrpm > 0, "hhwtrpm>0", fifelse(hhwtrps > 0, "hhwtrps>0 only (top-up)", fifelse(hhwtrps == 0, "weight 0", "weight code -10")))]
OUT$check_no_prediction <- idx[, .(n = .N, no_survival_input = sum(na_surv), no_utility_input = sum(na_util), either = sum(na_surv | na_util), missing_sf6d = sum(is.na(ghsf6d_imp)),
                                   entered_at_wave24 = sum(first_year == 24), not_in_master_file = sum(is.na(yodeath))), keyby = wgrp]
AS <- idx[hhwtrps > 0 & !na_surv & !na_util]
OUT$check_sf6d_imputed <- data.table(set = c("all Wave 24", "analysis set"), n = c(nrow(idx), nrow(AS)),
  baseline_sf6d_imputed = c(idx[, sum(!(is.finite(ghsf6d_orig) & ghsf6d_orig >= 0))], AS[, sum(!(is.finite(ghsf6d_orig) & ghsf6d_orig >= 0))]),
  no_observed_sf6d_any_wave = c(idx[, sum(!any_sf)], AS[, sum(!any_sf)]), fewer_than_3_observed = c(idx[, sum(n_obs < 3)], AS[, sum(n_obs < 3)]))
# 8.3 Year-to-year change of each mortality covariate and its share of the change in the log hazard
Pc <- copy(P24)
Pc[, bmi_cat := fifelse(bmi_low == 1, "low", fifelse(bmi_over == 1, "over", fifelse(bmi_obese == 1, "obese", "normal")))]
Pc[, lsat_cat := fifelse(lsat_low == 1, "low", fifelse(lsat_high == 1, "high", "mid"))]
Pc[, obs_ok := is.finite(lssmkf_orig) & lssmkf_orig >= 0 & is.finite(bmi_orig) & bmi_orig > 0 & is.finite(mrcurr_orig) & mrcurr_orig >= 0 & is.finite(losat_orig) & losat_orig >= 0 & is.finite(edhigh1_orig) & edhigh1_orig >= 0]
Pc[, `:=`(nxt_year = shift(year, -1), nxt_ok = shift(obs_ok, -1), nxt_smoker = shift(smoker, -1), nxt_married = shift(married, -1), nxt_bmi = shift(bmi_cat, -1),
          nxt_lsat = shift(lsat_cat, -1), nxt_iq = shift(iq, -1), nxt_college = shift(college, -1)), by = xwaveid]
Ac <- Pc[nxt_year == year + 1 & obs_ok & nxt_ok & is.finite(iq) & is.finite(nxt_iq)]
OUT$check_covariate_change <- data.table(covariate = c("Income quintile", "Smoking", "Partnership", "BMI group", "Life satisfaction group", "University education"),
  annual_change_rate = c(Ac[, mean(iq != nxt_iq)], Ac[, mean(smoker != nxt_smoker)], Ac[, mean(married != nxt_married)], Ac[, mean(bmi_cat != nxt_bmi)], Ac[, mean(lsat_cat != nxt_lsat)], Ac[, mean(college != nxt_college)]),
  n_pairs = nrow(Ac))
OUT$check_covariate_contribution <- rbindlist(lapply(1:2, function(s) { b <- W[["24"]]$P$pars[[s]]; a <- Ac[hgsex == s]
  dx <- data.table(smoker = (a$nxt_smoker - a$smoker) * b$beta[["smoker"]], married = (a$nxt_married - a$married) * b$beta[["married"]],
                   bmi = ((a$nxt_bmi == "low") - (a$bmi_cat == "low")) * b$beta[["bmi_low"]] + ((a$nxt_bmi == "over") - (a$bmi_cat == "over")) * b$beta[["bmi_over"]] + ((a$nxt_bmi == "obese") - (a$bmi_cat == "obese")) * b$beta[["bmi_obese"]],
                   lsat = ((a$nxt_lsat == "low") - (a$lsat_cat == "low")) * b$beta[["lsat_low"]] + ((a$nxt_lsat == "high") - (a$lsat_cat == "high")) * b$beta[["lsat_high"]],
                   income = (b$binc[a$nxt_iq] + b$bint[a$nxt_iq] * a$nxt_married) - (b$binc[a$iq] + b$bint[a$iq] * a$married),
                   college = (a$nxt_college - a$college) * b$beta[["college"]])
  mac <- sapply(dx, function(v) mean(abs(v)))
  data.table(sex = s, covariate = names(dx), mean_abs_contribution = mac, share_of_mean_abs_change = mac / sum(mac), share_of_variance = sapply(dx, var) / var(rowSums(dx))) }))
# 8.4 Predicted utility below the SF-6D floor (0.301) under the single-observation offset, analysis set
P24p <- W[["24"]]$P
u2 <- P24p$ub[, .(id, age, util = clip(base + P24p$anchors$published[id]))][id %in% match(AS$xwaveid, P24p$d$xwaveid) & is.finite(util)]
OUT$check_utility_floor <- data.table(grid_points = nrow(u2), below_0301 = u2[, sum(util < 0.301)], share_points = u2[, mean(util < 0.301)],
                                      people_ever_below = u2[, any(util < 0.301), by = id][V1 == TRUE, .N], people = uniqueN(u2$id))

################################################################################
# SECTION 9: SAVE (aggregates only)
################################################################################
OUT$abs_rows <- OUT$abs_rows[, !"cells"]
saveRDS(OUT, "results/validation.rds")
for (nm in names(OUT)) fwrite(OUT[[nm]], sprintf("results/validation_%s.csv", nm))
cat("validation results written to results/\n")
