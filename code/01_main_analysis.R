################################################################################
# High-Dimensional Distributions of Quality-Adjusted Life Expectancy: A Panel Data Approach
# 01_main_analysis.R: panel data, multiple imputation, survival, utility and income models,
#                     and the individual static and dynamic predictions for ONE training window
# Author: Shan Jiang, Ali Furkan Kalay, Bonny Parkinson, Richard Cookson, Yuanyuan Gu
#
# Run once for each training window (Waves 12 to INDEX_WAVE; the index cohort is Wave INDEX_WAVE):
#   INDEX_WAVE = 24             final predictions, all waves (no held-out data)
#   INDEX_WAVE = 17, 18, 19, 20, 23   validation windows; later waves held out (19 is the primary split)
# e.g. from a terminal:  Rscript code/01_main_analysis.R 24
#
# Inputs (under C:/data):
#   HILDA/HILDA_2024 wave/Combined_<l..x>240c.dta   Waves 12-24, HILDA Release 24.0c
#   HILDA/HILDA_2024 wave/Master_x240c.dta          Release 24.0c master file: year of birth and deaths (deaths found up to the
#                                                   Wave 24 fieldwork: to 2024, and one in 2025)
#   results_20260614/cross sectional approach/DO004_20112024.xlsx   ABS life tables by IRSAD decile, 2011-2024
# Outputs: results/window_12_<INDEX_WAVE>/ (unit-record data: do not share)
################################################################################

################################################################################
# SECTION 1: INITIAL SETUP
################################################################################
rm(list = ls())
setwd("C:/data")
set.seed(42)

# load needed packages
sapply(c("tidyverse", "data.table", "haven", "survival", "flexsurv", "splines", "mice", "nnet", "readxl", "lme4"),
       library, character.only = TRUE)
source("code/00_functions.R")

args <- commandArgs(trailingOnly = TRUE)
INDEX_WAVE <- if (length(args)) as.integer(args[1]) else 24

# window controls (the only things that differ between the six runs)
WINDOW <- list(
  first_wave = 12,                          # first HILDA wave (2012)
  index_wave = INDEX_WAVE,                  # last training wave = prediction (index) cohort
  train_end_year = 2000 + INDEX_WAVE,       # deaths after this year are censored in the validation windows
  censor_future_deaths = INDEX_WAVE < 24,   # validation windows: no post-window mortality in the models
  abs_table = min(INDEX_WAVE - 11, 12),     # ABS DO004 table for the period around the index year (Table 12 = 2022-24)
  out_dir = sprintf("results/window_12_%d", INDEX_WAVE))
OUT <- WINDOW$out_dir
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# data sources
HILDA_DIR   <- "HILDA/HILDA_2024 wave"                      # HILDA Release 24.0c: every wave file and the master file
MASTER_FILE <- file.path(HILDA_DIR, "Master_x240c.dta")     # year of birth and deaths up to the Wave 24 fieldwork
ABS_XLSX    <- "results_20260614/cross sectional approach/DO004_20112024.xlsx"   # ABS life tables by IRSAD decile

# pre-assume key parameters for the following analyses
PARAMS <- list(
  min_age = 20,           # adults aged 20 and over
  max_age = 110,          # everyone is assumed dead by 110 (end of the LE and QALE grids)
  n_imputations = 1,      # one stochastic imputation
  mice_iterations = 10,   # MICE cycles
  n_paths = 30,           # simulated income paths per person (final specification)
  path_seed = 20261008,   # seed of the 30 income paths
  astar = 90              # old-age calibration to the ABS life tables starts at this age
)

# switches
RESUME <- FALSE              # TRUE: skip Sections 2 and 3.1-3.4 and start from the panel and the imputation saved by an
                             # earlier run of this window (df_after_imputation.rds, mice_result.rds); the HILDA files are not read
NO_LEAK_IMPUTATION <- FALSE  # TRUE: the death indicator used by the imputation counts only deaths up to the end of the
                             # training period (a sensitivity check for the validation windows; README section 4)

################################################################################
# SECTION 2: DATA LOADING AND ASSEMBLY: longitudinal panel
################################################################################
if (!RESUME) {
wave_vars <- c(
  "hhiage",  # age at interview
  "hgsex",   # sex: 1 = male, 2 = female
  "hifdip", "hifdin",    # household disposable income, positive and negative parts
  "tifeftp", "tifeftn",  # individual disposable income, positive and negative parts
  "edhigh1", # highest education level (1-3 = university)
  "bmi",     # body mass index
  "ghsf6d",  # SF-6D utility (primary outcome)
  "ghsf6ap", # SF-36 physical component summary (imputation predictor)
  "hhs3ra",  # remoteness: 0 = major cities, 1 inner regional, 2 outer regional, 3 remote, 4 very remote
  "hhsad10", # SEIFA IRSAD decile: 1 = most disadvantaged, 10 = least disadvantaged
  "lssmkf",  # smoking frequency (>= 3: current smoker)
  "losat",   # life satisfaction, 0-10
  "mrcurr",  # marital status (1-2: married or de facto)
  "hhwtrps", # responding-person population weight (cross-sectional, full sample)
  "hhwtrpm"  # responding-person population weight (continuing sample)
)

master <- read_dta(MASTER_FILE)
master <- master %>% select(all_of(c("xwaveid", "yodeath", "aadeath", "isdeath", "yob")))

years <- WINDOW$first_wave:WINDOW$index_wave
waves <- letters[years]                                # wave 12 = "l", ..., wave 24 = "x"

# one wave file -> generic variable names (only the variables used are read)
read_one_wave <- function(i) {
  w  <- waves[i]; yr <- years[i]
  file_path <- file.path(HILDA_DIR, paste0("Combined_", w, "240c.dta"))
  want <- paste0(w, wave_vars)
  d  <- read_dta(file_path, col_select = any_of(c("xwaveid", want)))
  have <- want[want %in% names(d)]
  d <- d %>% select(all_of(c("xwaveid", have)))
  miss <- setdiff(want, have)
  for (m in miss) d[[m]] <- NA                          # a variable missing from a wave file is set to NA
  d <- d %>% select(all_of(c("xwaveid", want)))
  d$year <- yr
  colnames(d) <- c("xwaveid", wave_vars, "year")
  if (length(miss) > 0) message(sprintf("  wave %d: %d variable(s) not found, set NA: %s",
                                        yr, length(miss), paste(sub(paste0("^", w), "", miss), collapse = ", ")))
  d
}
df <- rbindlist(lapply(seq_along(years), read_one_wave), use.names = TRUE, fill = TRUE)
df <- merge(df, master, by = "xwaveid", all.x = TRUE, all.y = FALSE)
}

################################################################################
# SECTION 3: MULTIPLE IMPUTATION OF HILDA VARIABLES
################################################################################
# 3.1 Variables, missing-value codes and the wide (person x wave) layout
imputation_vars <- c("edhigh1", "bmi", "ghsf6d", "ghsf6ap", "hhs3ra", "hhsad10", "lssmkf", "losat", "mrcurr")
if (!RESUME) {
missing_summary <- data.frame(
  variable = imputation_vars, n_total = nrow(df),
  n_missing = sapply(df[, ..imputation_vars], function(x) sum(is.na(x) | x < 0)),
  pct_missing = sapply(df[, ..imputation_vars], function(x) 100 * mean(is.na(x) | x < 0)))
print(missing_summary[order(-missing_summary$pct_missing), ], row.names = FALSE)

imp_long <- df %>% select(xwaveid, year, all_of(imputation_vars))
for (var in imputation_vars) if (is.numeric(imp_long[[var]])) imp_long[[var]][imp_long[[var]] < 0] <- NA   # negative codes = missing
imp_wide <- imp_long %>%
  pivot_wider(id_cols = xwaveid, names_from = year, values_from = all_of(imputation_vars), names_sep = "_")

time_invariant <- df %>% group_by(xwaveid) %>%
  summarise(hgsex = first(hgsex), yob = first(yob),
            isdeath = if (NO_LEAK_IMPUTATION) as.integer(any(isdeath == 1 & yodeath >= 0 & yodeath <= WINDOW$train_end_year, na.rm = TRUE))
                      else max(isdeath, na.rm = TRUE),
            n_waves = n(), .groups = "drop")
imp_wide <- imp_wide %>% left_join(time_invariant, by = "xwaveid")
imp_wide <- as.data.frame(haven::zap_labels(imp_wide))

# 3.2 Methods: pmm for continuous variables, polr for ordered and polyreg for unordered categories
ordered_categorical_vars   <- c("edhigh1", "hhsad10", "lssmkf")
unordered_categorical_vars <- c("mrcurr", "hhs3ra")
for (var_base in ordered_categorical_vars)
  for (col in grep(paste0("^", var_base, "_[0-9]+$"), colnames(imp_wide), value = TRUE)) imp_wide[[col]] <- as.ordered(factor(imp_wide[[col]]))
for (var_base in unordered_categorical_vars)
  for (col in grep(paste0("^", var_base, "_[0-9]+$"), colnames(imp_wide), value = TRUE)) imp_wide[[col]] <- factor(imp_wide[[col]])

init <- mice(imp_wide, m = 1, maxit = 0, printFlag = FALSE)
meth <- init$method; pred <- init$predictorMatrix
for (var_base in ordered_categorical_vars)
  for (col in grep(paste0("^", var_base, "_[0-9]+$"), names(meth), value = TRUE)) meth[col] <- "polr"
for (var_base in unordered_categorical_vars)
  for (col in grep(paste0("^", var_base, "_[0-9]+$"), names(meth), value = TRUE)) meth[col] <- "polyreg"
for (var in c("xwaveid", "hgsex", "yob", "isdeath", "n_waves")) if (var %in% names(meth)) { meth[var] <- ""; pred[, var] <- 0; pred[var, ] <- 0 }

# 3.3 Predictors of each categorical variable: the same variable in the other waves, sex, year of
#     birth, the death indicator, number of waves, and BMI, SF-6D, PCS and life satisfaction of the same wave
for (var in names(meth[meth %in% c("polyreg", "polr")])) {
  var_parts <- strsplit(var, "_")[[1]]
  var_base  <- paste(var_parts[-length(var_parts)], collapse = "_")
  var_wave  <- var_parts[length(var_parts)]
  pred[var, ] <- 0
  same_var_cols <- grep(paste0("^", var_base, "_[0-9]+$"), colnames(pred), value = TRUE)
  same_var_cols <- same_var_cols[same_var_cols != var]
  if (length(same_var_cols) > 0) pred[var, same_var_cols] <- 1
  for (v in c("hgsex", "yob", "isdeath", "n_waves")) if (v %in% colnames(pred)) pred[var, v] <- 1
  key_pred <- c(paste0("bmi_", var_wave), paste0("ghsf6d_", var_wave), paste0("ghsf6ap_", var_wave), paste0("losat_", var_wave))
  key_pred <- key_pred[key_pred %in% colnames(pred)]
  if (length(key_pred) > 0) pred[var, key_pred] <- 1
}

# 3.4 Impute
set.seed(42)
imp_result <- mice(data = imp_wide, method = meth, predictorMatrix = pred,
                   m = PARAMS$n_imputations, maxit = PARAMS$mice_iterations, seed = 42, printFlag = TRUE)
} else {           # RESUME: the saved panel (with the original values as <var>_orig) and the saved imputation
  df <- readRDS(file.path(OUT, "df_after_imputation.rds")); imp_result <- readRDS(file.path(OUT, "mice_result.rds"))
  for (var in imputation_vars) { df[[var]] <- df[[paste0(var, "_orig")]]; df[[paste0(var, "_imp")]] <- NULL }
}

# 3.5 Return the completed values to the long panel (originals kept as <var>_orig). The completed
#     categorical columns are factors: their values are taken, not their level codes.
imp_long_complete <- complete(imp_result, 1) %>%
  pivot_longer(cols = -c(xwaveid, hgsex, yob, isdeath, n_waves), names_to = c(".value", "year"), names_sep = "_") %>%
  mutate(year = as.integer(year)) %>% select(-c(hgsex, yob, isdeath, n_waves)) %>%
  mutate(across(where(is.factor), ~ as.numeric(as.character(.x))))

for (var in imputation_vars) {
  orig_col <- paste0(var, "_orig")
  if (!orig_col %in% colnames(df)) df[[orig_col]] <- df[[var]]
  df <- df %>%
    left_join(imp_long_complete %>% select(xwaveid, year, !!var), by = c("xwaveid", "year"), suffix = c("_old", "_new")) %>%
    mutate(!!paste0(var, "_imp") := ifelse(is.na(!!sym(paste0(var, "_old"))) | !!sym(paste0(var, "_old")) < 0,
                                           !!sym(paste0(var, "_new")), !!sym(paste0(var, "_old")))) %>%
    select(-ends_with("_old"), -ends_with("_new"))
}

# 3.6 Age
df$age <- 2000 + df$year - df$yob
df <- df %>% filter(age >= PARAMS$min_age)
saveRDS(df, file.path(OUT, "df_after_imputation.rds"))
saveRDS(imp_result, file.path(OUT, "mice_result.rds"))

################################################################################
# SECTION 4: SURVIVAL ANALYSIS
################################################################################
# 4.1 Household income quintiles (rank within year and sex) and mortality covariates
df <- df %>% mutate(hh_disp_inc = hifdip - hifdin, ind_disp_inc = tifeftp - tifeftn)
df <- df %>% group_by(year, hgsex) %>%
  mutate(hh_disp_inc_rank = percent_rank(hh_disp_inc), inc_rank = percent_rank(ind_disp_inc)) %>% ungroup()
df <- df %>% group_by(hgsex) %>%
  mutate(inc_q = cut(hh_disp_inc_rank, breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1.0), labels = c(1, 2, 3, 4, 5), include.lowest = TRUE)) %>%
  ungroup()
df$college   <- as.integer(df$edhigh1_imp %in% c(1, 2, 3))
df$smoker    <- as.integer(df$lssmkf_imp >= 3)
df$married   <- as.integer(df$mrcurr_imp %in% c(1, 2))
df$bmi_low   <- as.integer(df$bmi_imp < 20)
df$bmi_over  <- as.integer((df$bmi_imp > 25) & (df$bmi_imp <= 30))
df$bmi_obese <- as.integer(df$bmi_imp > 30)
df$lsat_low  <- as.integer(df$losat_imp < 6)
df$lsat_high <- as.integer(df$losat_imp > 8)

# 4.2 Start-stop (age-scale) records; a recorded death is the event of the person's last record.
#     The year of death comes from the Release 24 master file in every window. The validation windows
#     count only the deaths up to the end of their own training period.
df$yod <- as.numeric(df$yodeath)
.death_in_window <- function(yod) {
  ok <- (yod >= 0)
  if (isTRUE(WINDOW$censor_future_deaths)) ok <- ok & (yod <= WINDOW$train_end_year)
  ok
}
df <- df %>% arrange(xwaveid, year) %>% group_by(xwaveid) %>%
  mutate(age_start = age - 1, age_stop = age, last_obs = (row_number() == n()),
         died = (last_obs & .death_in_window(yod)),
         age_stop = ifelse(died, yod - yob, age_stop), event = died * 1L) %>%
  ungroup() %>% select(-died, -last_obs)
cat(sprintf("deaths in the panel: %d (men %d, women %d)\n", sum(df$event == 1, na.rm = TRUE),
            sum(df$event == 1 & df$hgsex == 1, na.rm = TRUE), sum(df$event == 1 & df$hgsex == 2, na.rm = TRUE)))

key_vars <- c("xwaveid", "age_start", "age_stop", "event", "college", "smoker", "married",
              "bmi_low", "bmi_over", "bmi_obese", "lsat_low", "lsat_high", "hh_disp_inc_rank", "inc_q", "hgsex")
df_surv <- df %>% select(all_of(key_vars)) %>% filter(complete.cases(.)) %>%
  filter(age_stop > age_start, age_stop >= 15, age_stop <= 120, age_start >= 14, (age_stop - age_start) <= 5)

sur_formula <- as.formula(
  "Surv(age_start, age_stop, event) ~ college + smoker + married +
   bmi_low + bmi_over + bmi_obese + lsat_low + lsat_high + inc_q + married:inc_q")

# 4.3 Cox model and proportional-hazards tests (Table S3.2)
fit_cox_male   <- coxph(sur_formula, data = df %>% filter(hgsex == 1), ties = "breslow")
fit_cox_female <- coxph(sur_formula, data = df %>% filter(hgsex == 2), ties = "breslow")
cox_zph <- list(male = cox.zph(fit_cox_male), female = cox.zph(fit_cox_female)); print(cox_zph)

# 4.4 Parametric distribution comparison, intercept-only (Table S3.3)
dist_list <- c("weibull", "exp", "gamma", "lnorm", "llogis", "gompertz")
fit_dist <- function(dist_name, sex_val, data) {
  m <- flexsurvreg(Surv(age_start, age_stop, event) ~ 1, data = data %>% filter(hgsex == sex_val), dist = dist_name)
  c(AIC = AIC(m), BIC = BIC(m), logLik = as.numeric(logLik(m)))
}
dist_comparison <- lapply(1:2, function(s) {
  r <- as.data.frame(t(sapply(dist_list, fit_dist, sex_val = s, data = df_surv))); r$Distribution <- dist_list; r[order(r$AIC), ] })
names(dist_comparison) <- c("male", "female"); print(dist_comparison)

# 4.5 Gompertz models by sex (Table S3.4)
fit_gompertz_male   <- flexsurvreg(sur_formula, data = df_surv %>% filter(hgsex == 1), dist = "gompertz")
fit_gompertz_female <- flexsurvreg(sur_formula, data = df_surv %>% filter(hgsex == 2), dist = "gompertz")
saveRDS(list(male = fit_cox_male, female = fit_cox_female), file.path(OUT, "cox_models.rds"))
saveRDS(cox_zph, file.path(OUT, "cox_ph_tests.rds"))
saveRDS(dist_comparison, file.path(OUT, "distribution_selection_aic_bic.rds"))
saveRDS(list(male = fit_gompertz_male, female = fit_gompertz_female), file.path(OUT, "gompertz_models.rds"))
rm(imp_result, imp_long_complete, fit_cox_male, fit_cox_female, df_surv); invisible(gc())   # free memory

################################################################################
# SECTION 5: HEALTH UTILITY MODELLING
################################################################################
# 5.1 Utility-trajectory types: each person's mean residual from a sex-specific age profile
#     (natural spline, df = 5, plus survey-year effects); lowest quarter = "low", highest = "high"
# 5.2 Type-specific SF-6D curves: natural spline in age (df = 4) by type, plus year and type effects
df$res <- 0
df$cohort_low <- 0; df$cohort_med <- 0; df$cohort_high <- 0
for (s in 1:2) {
  rows <- df$hgsex == s
  base_model <- lm(ghsf6d_imp ~ 0 + ns(age, df = 5) + as.factor(year), data = df[rows, ], na.action = na.exclude)
  df$res[rows] <- residuals(base_model)                       # NA for the rows without an SF-6D value
  pr <- df[rows, ] %>% group_by(xwaveid) %>% summarise(avg_residual = mean(res, na.rm = TRUE), n_waves = n())
  q25 <- quantile(pr$avg_residual, 0.25, na.rm = TRUE); q75 <- quantile(pr$avg_residual, 0.75, na.rm = TRUE)
  df$cohort_low[rows  & df$xwaveid %in% pr$xwaveid[which(pr$avg_residual <= q25)]] <- 1
  df$cohort_med[rows  & df$xwaveid %in% pr$xwaveid[which(pr$avg_residual >  q25 & pr$avg_residual < q75)]] <- 1
  df$cohort_high[rows & df$xwaveid %in% pr$xwaveid[which(pr$avg_residual >= q75)]] <- 1
}
df$cohort <- as.factor(ifelse(df$cohort_low == 1, "low", ifelse(df$cohort_med == 1, "med", "high")))
util_model_male   <- lm(ghsf6d_imp ~ 0 + ns(age, df = 4):cohort + as.factor(year) + cohort, data = df[df$hgsex == 1, ])
util_model_female <- lm(ghsf6d_imp ~ 0 + ns(age, df = 4):cohort + as.factor(year) + cohort, data = df[df$hgsex == 2, ])
saveRDS(list(male = util_model_male, female = util_model_female), file.path(OUT, "utility_models.rds"))
saveRDS(df, file.path(OUT, "df_with_cohorts.rds"))

################################################################################
# SECTION 6: INCOME TRANSITIONS
################################################################################
# 6.1 First-order Markov model: next year's quintile given the current quintile, age and sex,
#     from the person's consecutive observed records in the training waves (index wave excluded)
transition_data <- df %>%
  filter(year >= WINDOW$first_wave & year <= (WINDOW$index_wave - 1)) %>%
  select(xwaveid, year, age, hgsex, inc_q) %>% filter(!is.na(inc_q)) %>%
  group_by(xwaveid) %>% arrange(year) %>%
  mutate(inc_q_next = lead(inc_q), age_at_transition = age, year_at_transition = year) %>%
  filter(!is.na(inc_q_next)) %>% ungroup()
transition_data$hgsex <- as.factor(transition_data$hgsex)
markov_model <- multinom(inc_q_next ~ inc_q + age + hgsex, data = transition_data, trace = FALSE)
saveRDS(markov_model, file.path(OUT, "income_markov_model.rds"))

# 6.2 Alternatives used in the stress test and the mobility check: transitions that also depend on
#     the person's running mean quintile (history-dependent), or on the previous quintile (two lags)
panel <- as.data.table(haven::zap_labels(df)); panel[, hgsex := as.integer(hgsex)]
trh <- panel[year <= WINDOW$index_wave - 1 & !is.na(inc_q), .(xwaveid, year, age, hgsex, iq = as.integer(as.character(inc_q)))][order(xwaveid, year)]
trh[, qbar := cumsum(iq) / seq_len(.N), by = xwaveid]
trh[, `:=`(iq_next = shift(iq, -1), yr_next = shift(year, -1)), by = xwaveid]; trh <- trh[!is.na(iq_next)]
markov_history <- multinom(inc_q_next ~ inc_q + qbar + age + hgsex, trace = FALSE, maxit = 500,
                           data = trh[, .(inc_q_next = factor(iq_next, 1:5), inc_q = factor(iq, 1:5), qbar, age, hgsex = factor(hgsex, 1:2))])
trl <- copy(trh)[, iq_prev := shift(iq, 1), by = xwaveid][!is.na(iq_prev)]
markov_twolag <- multinom(inc_q_next ~ inc_q + inc_q_prev + age + hgsex, trace = FALSE, maxit = 500,
                          data = trl[, .(inc_q_next = factor(iq_next, 1:5), inc_q = factor(iq, 1:5), inc_q_prev = factor(iq_prev, 1:5), age, hgsex = factor(hgsex, 1:2))])
saveRDS(list(history = markov_history, twolag = markov_twolag), file.path(OUT, "income_markov_alternatives.rds"))

################################################################################
# SECTION 7: STATIC AND DYNAMIC PREDICTIONS FOR THE INDEX COHORT
################################################################################
# 7.1 Index cohort and model pieces
d <- panel[year == WINDOW$index_wave]; setorder(d, xwaveid)
pars  <- list(gompertz_pars(fit_gompertz_male), gompertz_pars(fit_gompertz_female))
umods <- list(util_model_male, util_model_female)
tg    <- transition_grid(markov_model)
cat(sprintf("index cohort (Wave %d): %d people aged %d-%d\n", WINDOW$index_wave, nrow(d), min(d$age), max(d$age)))

# 7.2 Survival: static (baseline income held), dynamic with one path (validation design), dynamic with 30 paths
curves <- list(static = static_curves(d, pars))
paths1  <- income_path_seeded(d, tg)
paths30 <- income_paths(d, grid_prob_fun(tg), n_paths = PARAMS$n_paths, seed = PARAMS$path_seed)
curves$dyn1  <- dynamic_curves(d, pars, paths1)
curves$dyn30 <- dynamic_curves(d, pars, paths30)

# 7.3 Old-age calibration to the ABS life tables of the index period. Corrected weights: the Wave
#     INDEX_WAVE responding-person weight with negative missing-value codes set to zero. The June 2026
#     runs used the weight as stored (negative codes included); kept for the record rows ("calcoded").
abs_long <- read_abs(ABS_XLSX, paste("Table", WINDOW$abs_table)); ABS_MAX <- max(abs_long$age_yr)
w_pos <- pmax(d$hhwtrps, 0)
cal_R <- list()
for (arm in c("static", "dyn1", "dyn30")) {
  cc <- calibrate_curves(curves[[arm]], d, w_pos, abs_long, ABS_MAX, PARAMS$astar)
  curves[[paste0(arm, "_cal")]] <- cc$curves; cal_R[[arm]] <- cc$R
}
for (arm in c("static", "dyn1"))
  curves[[paste0(arm, "_calcoded")]] <- calibrate_curves(curves[[arm]], d, d$hhwtrps, abs_long, ABS_MAX, PARAMS$astar)$curves

# 7.4 Utility curves and the individual anchors
ub <- utility_base(d, umods)
UA <- utility_anchors(d, panel, umods, ub, WINDOW$index_wave)
print(UA$lambda)

# 7.5 LE and QALE for every survival arm x anchor
res <- d[, .(xwaveid, hgsex, age, year, hhwtrps, hhwtrpm, hhsad10_imp, hhs3ra_imp, inc_q, cohort, college, smoker, married,
             bmi_low, bmi_over, bmi_obese, lsat_low, lsat_high, ghsf6d_imp, ghsf6d_orig, yob, yodeath, n_obs_sf = UA$n_obs_sf)]
for (an in names(UA$anchors)) {
  u <- apply_anchor(ub, UA$anchors[[an]])
  for (arm in names(curves)) {
    if (grepl("calcoded", arm) && an != "published") next
    x <- integrate_le_qale(curves[[arm]], u); setorder(x, id)
    if (an == "published") res[, paste0("LE_", arm) := x$LE]
    res[, paste0("QALE_", arm, "_", an) := x$QALE]
  }
}
# probability of surviving four more years (the deaths check of the validation)
for (arm in c("static", "dyn1")) res[, paste0("S4_", arm) := curves[[arm]][age == pmin(110, d$age[id] + 4), surv[match(seq_len(nrow(d)), id)]]]

# 7.6 Analysis set: positive full-sample weight and complete survival and utility inputs
res[, valid := is.finite(LE_dyn30) & is.finite(QALE_dyn30_published) & !(LE_static %in% 0.25) & is.finite(QALE_static_published)]
res[, analysis_set := valid & hhwtrps > 0]
cat(sprintf("analysis set: %d of %d\n", sum(res$analysis_set), nrow(res)))

################################################################################
# SECTION 8: SAVE
################################################################################
saveRDS(list(window = WINDOW, no_leak = NO_LEAK_IMPUTATION, res = res, d = d, pars = pars, umods = umods,
             tg = tg, ub = ub, anchors = UA$anchors, lambda = UA$lambda, paths1 = paths1, paths30 = paths30,
             abs_long = abs_long, ABS_MAX = ABS_MAX, cal_R = cal_R),
        file.path(OUT, "predictions.rds"))
fwrite(UA$lambda, file.path(OUT, "anchor_lambda.csv"))
cat("[window 12-", WINDOW$index_wave, "] done; results in ", OUT, "\n", sep = "")
