################################################################################
# High-Dimensional Distributions of Quality-Adjusted Life Expectancy: A Panel Data Approach
# 00_functions.R: functions shared by the three analysis scripts
# Author: Shan Jiang, Ali Furkan Kalay, Bonny Parkinson, Richard Cookson, Yuanyuan Gu
#
# Sourced by 01_main_analysis.R, 02_final_results.R and 03_validation.R.
# No HILDA file is read here.
################################################################################

# mortality covariates of the Gompertz model (income quintile and its interaction with
# partnership are handled separately because they change along a simulated income path)
COVS <- c("college", "smoker", "married", "bmi_low", "bmi_over", "bmi_obese", "lsat_low", "lsat_high")

################################################################################
# 1. SURVIVAL: closed-form Gompertz predictions
################################################################################
# flexsurv parameterisation: h(t) = rate * exp(shape * t), rate = exp(log rate + x'b),
# so S(t) = exp(-rate / shape * (exp(shape * t) - 1)). The closed form gives the same
# numbers as summary.flexsurvreg(type = "survival") to about 1e-13, and is much faster.

# 1.1 Parameters of one fitted model (one sex)
gompertz_pars <- function(fit) {
  est <- fit$res.t[, "est"]; names(est) <- rownames(fit$res.t)
  list(shape   = unname(est["shape"]),
       lograte = unname(est["rate"]),
       beta    = est[COVS],
       binc    = c(0, est[paste0("inc_q", 2:5)]),           # log hazard ratio, income quintile 2-5 vs 1
       bint    = c(0, est[paste0("married:inc_q", 2:5)]),   # partnership x income interaction
       gshape  = est[grep("^shape\\(", names(est))])         # covariate effects on the shape (age-varying model only)
}
S0 <- function(t, shape, rate) exp(-rate / shape * expm1(shape * t))   # survival from age 0

# 1.2 Linear predictor without the income terms, and the person-specific shape
lp_base <- function(d, par) par$lograte + as.numeric(as.matrix(d[, ..COVS]) %*% par$beta)
shape_i <- function(d, par) {
  s <- rep(par$shape, nrow(d))
  if (length(par$gshape)) for (nm in names(par$gshape)) {
    v <- sub("^shape\\((.*)\\)$", "\\1", nm); s <- s + par$gshape[[nm]] * d[[v]] }
  s
}

# 1.3 Static survival curves: income held at its baseline quintile; half-year grid to age 110;
#     conditional survival S(age) / S(age at baseline). Returns id, age, surv.
static_curves <- function(d, pars, max_age = 110, step = 0.5) {
  out <- vector("list", nrow(d))
  for (s in 1:2) {
    r <- which(d$hgsex == s); if (!length(r)) next
    par <- pars[[s]]; dd <- d[r]
    q  <- as.integer(as.character(dd$inc_q))
    lp <- lp_base(dd, par) + par$binc[q] + par$bint[q] * dd$married
    sh <- shape_i(dd, par)
    for (k in seq_along(r)) {
      ages <- seq(dd$age[k], max_age, by = step)
      S <- S0(ages, sh[k], exp(lp[k]))
      out[[r[k]]] <- data.table(id = r[k], age = ages, surv = S / S[1])
    }
  }
  rbindlist(out)
}

# 1.4 Dynamic survival curves: the income quintile in force changes every year along each
#     simulated path; survival is the product of half-year conditional probabilities and is
#     averaged over the paths of a person. As in the original script, survival is set to 0
#     from the first interval where S(age from 0) < 1e-10 or the conditional probability is
#     not a probability. People without a survival input get a curve of 1 then 0.
dynamic_curves <- function(d, pars, paths, max_age = 110, step = 0.5) {
  N <- nrow(d); out <- vector("list", N); lp <- sh <- rep(NA_real_, N)
  for (s in 1:2) {
    r <- which(d$hgsex == s); if (!length(r)) next
    lp[r] <- lp_base(d[r], pars[[s]]); sh[r] <- shape_i(d[r], pars[[s]])
  }
  for (i in seq_len(N)) {
    par <- pars[[d$hgsex[i]]]; M <- paths[[i]]
    ages <- seq(d$age[i], max_age, by = step); n <- length(ages)
    if (is.null(M) || is.na(lp[i])) { out[[i]] <- data.table(id = i, age = ages, surv = c(1, rep(0, n - 1))); next }
    yrs <- seq(d$age[i], max_age, by = 1)
    Q <- M[, findInterval(ages[-n], yrs), drop = FALSE]                    # paths x intervals: quintile in force
    rate <- exp(lp[i] + par$binc[Q] + par$bint[Q] * d$married[i]); dim(rate) <- dim(Q)
    S1 <- exp(-rate / sh[i] * expm1(sh[i] * matrix(ages[-n], nrow(Q), n - 1, byrow = TRUE)))
    S2 <- exp(-rate / sh[i] * expm1(sh[i] * matrix(ages[-1], nrow(Q), n - 1, byrow = TRUE)))
    cond <- S2 / S1
    cond[S1 < 1e-10 | !is.finite(cond) | cond < 0 | cond > 1] <- 0
    surv <- cbind(1, t(apply(cond, 1, cumprod)))
    out[[i]] <- data.table(id = i, age = ages, surv = colMeans(surv))
  }
  rbindlist(out)
}

################################################################################
# 2. INCOME PATHS: first-order Markov transitions between household income quintiles
################################################################################

# 2.1 Transition probabilities of the fitted multinomial model on an age grid:
#     P[sex, age, from, to] (the same numbers as predict(markov_model, type = "probs"))
transition_grid <- function(markov_model, ages = 15:110) {
  g  <- CJ(hgsex = 1:2, age = ages, inc_q = 1:5)
  nd <- data.frame(inc_q = factor(g$inc_q, levels = 1:5), age = g$age, hgsex = factor(g$hgsex, levels = c(1, 2)))
  P  <- predict(markov_model, newdata = nd, type = "probs")
  arr <- array(NA_real_, c(2, length(ages), 5, 5))
  arr[cbind(rep(g$hgsex, 5), rep(match(g$age, ages), 5), rep(g$inc_q, 5), rep(1:5, each = nrow(g)))] <- as.vector(P)
  list(P = arr, age0 = min(ages))
}

# 2.2 One path per person with the random numbers of the June 2026 scripts:
#     set.seed(i) for the i-th person of the index cohort, then one sample(1:5) per year of age.
#     This is the single path of the validation analyses.
income_path_seeded <- function(d, tg, max_age = 110) {
  q0 <- as.integer(as.character(d$inc_q)); res <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    if (is.na(q0[i]) || is.na(d$age[i])) next
    yrs <- seq(d$age[i], max_age, by = 1); s <- d$hgsex[i]
    path <- integer(length(yrs)); path[1] <- q0[i]
    set.seed(i)
    if (length(yrs) > 1) for (j in 2:length(yrs))
      path[j] <- sample(1:5, size = 1, prob = tg$P[s, yrs[j - 1] - tg$age0 + 1, path[j - 1], ])
    res[[i]] <- matrix(path, nrow = 1)
  }
  res
}

# 2.3 Many paths per person (vectorised over people). prob_fun(q, qbar, age, sex) returns an
#     N x 5 matrix of transition probabilities; qbar is the running mean of the person's
#     quintiles (used only by the history-dependent model of the stress test).
income_paths <- function(d, prob_fun, n_paths = 30, freeze_from = Inf, max_age = 110, seed = 99,
                         qbar0 = NULL, nbar0 = NULL, horizon = NULL) {
  N <- nrow(d); q0 <- as.integer(as.character(d$inc_q)); ok <- !is.na(q0) & !is.na(d$age)
  steps <- if (is.null(horizon)) max_age - d$age else rep(horizon, N); S <- max(steps[ok])
  res <- lapply(seq_len(N), function(i) if (ok[i]) matrix(NA_integer_, n_paths, steps[i] + 1L) else NULL)
  set.seed(seed)
  for (p in seq_len(n_paths)) {
    q  <- q0
    qb <- if (is.null(qbar0)) as.numeric(q0) else qbar0
    nb <- if (is.null(nbar0)) rep(1, N) else nbar0
    for (i in which(ok)) res[[i]][p, 1] <- q[i]
    for (j in seq_len(S)) {
      act <- which(ok & steps >= j); if (!length(act)) break
      a  <- d$age[act] + j - 1
      P  <- prob_fun(q[act], qb[act], a, d$hgsex[act])
      u  <- runif(length(act)); cs <- P %*% upper.tri(diag(5), diag = TRUE)   # row-wise cumulative probabilities
      nq <- 1L + rowSums(u > cs[, 1:4, drop = FALSE])
      nq[a >= freeze_from] <- q[act][a >= freeze_from]
      q[act]  <- nq
      qb[act] <- (qb[act] * nb[act] + nq) / (nb[act] + 1); nb[act] <- nb[act] + 1
      for (k in seq_along(act)) res[[act[k]]][p, j + 1L] <- nq[k]
    }
  }
  res
}
grid_prob_fun <- function(tg) {                          # probabilities from transition_grid()
  A <- tg$P; a0 <- tg$age0; amax <- a0 + dim(A)[2] - 1
  function(q, qbar, age, sex) { ai <- pmin(pmax(round(age), a0), amax) - a0 + 1
    sapply(1:5, function(k) A[cbind(sex, ai, q, k)]) }
}
multinom_prob_fun <- function(m) {                       # probabilities from a multinom fit (inc_q, optional qbar, age, hgsex)
  B <- coef(m); cn <- colnames(B)
  function(q, qbar, age, sex) {
    X <- matrix(0, length(q), length(cn), dimnames = list(NULL, cn)); X[, "(Intercept)"] <- 1
    for (k in 2:5) if (paste0("inc_q", k) %in% cn) X[, paste0("inc_q", k)] <- as.numeric(q == k)
    if ("qbar" %in% cn) X[, "qbar"] <- qbar
    X[, "age"] <- age; X[, "hgsex2"] <- as.numeric(sex == 2)
    eta <- cbind(0, X %*% t(B)); e <- exp(eta - apply(eta, 1, max)); e / rowSums(e)
  }
}

################################################################################
# 3. UTILITY: type-specific SF-6D curves and the individual anchor
################################################################################

# 3.1 Type-specific prediction on each person's half-year grid (no anchor, no clipping)
utility_base <- function(d, umods, max_age = 110, step = 0.5) {
  n <- as.integer(floor((max_age - d$age) / step)) + 1L
  g <- data.table(id = rep(seq_len(nrow(d)), n))
  g[, age := d$age[id] + (seq_len(.N) - 1) * step, by = id]
  g[, `:=`(hgsex = d$hgsex[id], cohort = d$cohort[id], year = d$year[id])]
  g[, base := NA_real_]
  for (s in 1:2) {
    r <- which(g$hgsex == s & !is.na(g$cohort))
    if (length(r)) set(g, r, "base", as.numeric(predict(umods[[s]], newdata = g[r])))
  }
  g[, .(id, age, base)]
}
clip <- function(x, lo = 0, hi = 1) pmin(hi, pmax(lo, x))
apply_anchor <- function(ub, delta) { u <- copy(ub); u[, util := clip(base + delta[id])]; u[] }

# 3.2 Individual anchors (delta added to the type curve over the whole remaining life)
#   published : baseline SF-6D minus the type curve at baseline (single-observation offset)
#   anchor3   : mean residual from the type curve over the three most recent OBSERVED SF-6D values
#   eb        : shrunk anchor, n_i / (n_i + lambda) x mean residual over all observed values,
#               lambda = residual variance / person variance from a random-intercept model by sex
#   shrink50  : half the single-observation offset;  none: no individual adjustment
utility_anchors <- function(d, panel, umods, ub, index_wave) {
  h <- panel[is.finite(ghsf6d_orig) & ghsf6d_orig >= 0 & year <= index_wave, .(xwaveid, year, age, hgsex, cohort, ghsf6d_orig)]
  h[, fit := NA_real_]
  for (s in 1:2) { r <- which(h$hgsex == s); h$fit[r] <- as.numeric(predict(umods[[s]], newdata = h[r])) }
  h[, resid := ghsf6d_orig - fit]
  lam <- rbindlist(lapply(1:2, function(s) {
    m  <- lmer(resid ~ 1 + (1 | xwaveid), data = h[hgsex == s], REML = TRUE)
    vc <- as.data.frame(VarCorr(m)); su <- vc$vcov[vc$grp == "xwaveid"]; se <- vc$vcov[vc$grp == "Residual"]
    data.table(hgsex = s, var_person = su, var_noise = se, lambda = se / su, icc = su / (su + se),
               n_people = uniqueN(h[hgsex == s]$xwaveid), n_obs = nrow(h[hgsex == s])) }))
  setorder(h, xwaveid, -year)
  hs <- h[, .(n_all = .N, mean_all = mean(resid), mean3 = mean(resid[1:min(.N, 3)]), hgsex = hgsex[1]), by = xwaveid]
  hs <- merge(hs, lam[, .(hgsex, lambda)], by = "hgsex")[, eb := n_all / (n_all + lambda) * mean_all]
  j  <- match(d$xwaveid, hs$xwaveid)
  delta <- d$ghsf6d_imp - ub[, base[1], by = id]$V1
  list(anchors = list(published = delta,
                      anchor3   = ifelse(is.na(j), 0, hs$mean3[j]),
                      eb        = ifelse(is.na(j), 0, hs$eb[j]),
                      shrink50  = 0.5 * delta,
                      none      = rep(0, nrow(d))),
       n_obs_sf = ifelse(is.na(j), 0L, hs$n_all[j]), lambda = lam)
}

################################################################################
# 4. INTEGRATION AND OLD-AGE CALIBRATION
################################################################################
area_trap <- function(age, y) sum(diff(age) * (head(y, -1) + tail(y, -1)) / 2)
integrate_le_qale <- function(curves, util) {
  x <- merge(curves, util[, .(id, age, util)], by = c("id", "age"), sort = TRUE)
  x[, .(LE = area_trap(age, surv), QALE = area_trap(age, surv * util)), by = id]
}

# 4.1 ABS life tables by IRSAD decile (DO004): one sheet per three-year period
read_abs <- function(xlsx, sheet) {
  safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  raw <- suppressMessages(read_excel(xlsx, sheet = sheet, skip = 7, col_names = FALSE))
  age <- safe_num(raw[[1]])
  ab <- rbindlist(lapply(1:10, function(dd) rbindlist(list(
    data.table(decile = dd, hgsex = 1L, age_yr = age, qx = safe_num(raw[[3 + (dd - 1) * 8]]), ex = safe_num(raw[[5 + (dd - 1) * 8]])),
    data.table(decile = dd, hgsex = 2L, age_yr = age, qx = safe_num(raw[[7 + (dd - 1) * 8]]), ex = safe_num(raw[[9 + (dd - 1) * 8]]))))))
  ab <- ab[is.finite(age_yr) & is.finite(qx)]
  ab[, mu_abs := -log(pmax(1e-9, 1 - qx))]
  ab[]
}
# 4.2 Sex-level ABS hazard target at ages >= ASTAR, deciles weighted by the cohort's decile mix
abs_target <- function(d, w, abs_long, ASTAR = 90) {
  bw <- data.table(hgsex = d$hgsex, decile = as.integer(suppressWarnings(as.numeric(as.character(d$hhsad10_imp)))), w = w)
  ds <- bw[is.finite(decile), .(wd = sum(w, na.rm = TRUE)), by = .(hgsex, decile)][, share_sex := wd / sum(wd), by = hgsex]
  merge(abs_long[age_yr >= ASTAR], ds[, .(hgsex, decile, share_sex)], by = c("hgsex", "decile"))[, .(mu_abs = sum(mu_abs * share_sex)), by = .(hgsex, age_yr)]
}
# 4.3 Level calibration: from ASTAR on, each half-year survival probability p is replaced by
#     p^R, R = ABS hazard / model hazard (weighted by w x survival) for the sex and year of age
calibrate_level <- function(traj, abs_lev, ABS_MAX, ASTAR = 90, STEP = 0.5) {
  dt <- copy(traj); setorder(dt, id, age)
  dt[, p := shift(surv, -1) / surv, by = id]
  dt[, p := fifelse(is.finite(p), pmin(pmax(p, 0), 1), 0)]
  dt[, ay := pmin(floor(age), ABS_MAX)]
  dt[, mu := fifelse(age >= ASTAR & p > 0 & p < 1, -log(p) / STEP, NA_real_)]
  muL <- dt[is.finite(mu), .(mu_mod = weighted.mean(mu, w * surv)), by = .(hgsex, ay)]
  RL  <- merge(muL, abs_lev, by.x = c("hgsex", "ay"), by.y = c("hgsex", "age_yr"))[, .(hgsex, ay, R_lev = mu_abs / mu_mod)]
  dt  <- merge(dt, RL, by = c("hgsex", "ay"), all.x = TRUE); setorder(dt, id, age)
  dt[is.na(R_lev) | age < ASTAR, R_lev := 1]
  dt[, p_lev := p^R_lev]
  dt[, surv_lev := c(1, cumprod(head(p_lev, -1))), by = id]
  list(traj = dt, R = RL)
}
# 4.4 Calibrate one set of survival curves with weight vector w (one value per person)
calibrate_curves <- function(curves, d, w, abs_long, ABS_MAX, ASTAR = 90) {
  tr <- copy(curves)
  tr[, `:=`(hgsex = d$hgsex[id], decile = as.integer(d$hhsad10_imp[id]), w = w[id])]
  cal <- calibrate_level(tr, abs_target(d, w, abs_long, ASTAR), ABS_MAX = ABS_MAX, ASTAR = ASTAR)
  list(curves = cal$traj[, .(id, age, surv = surv_lev)], R = cal$R)
}

################################################################################
# 5. SUMMARIES: weighted moments, inequality measures, age adjustment, bootstrap
################################################################################
wmean <- function(x, w) sum(x * w) / sum(w)
wsd   <- function(x, w) sqrt(wmean((x - wmean(x, w))^2, w))

# 5.1 Mean log deviation, decomposed into between and within groups
mld_decomp <- function(y, w, g) {
  w <- w / sum(w); mu <- sum(w * y); tot <- sum(w * log(mu / y))
  dt <- data.table(y, w, g)[, .(pi = sum(w), mug = sum(w * y) / sum(w)), by = g]
  btw <- dt[, sum(pi * log(mu / mug))]
  c(total = tot, between = btw, within = tot - btw, within_share = (tot - btw) / tot)
}
# 5.2 Atkinson equally distributed equivalent, from individuals and from group means
ede <- function(y, w, eps) { w <- w / sum(w); if (abs(eps - 1) < 1e-12) exp(sum(w * log(y))) else sum(w * y^(1 - eps))^(1 / (1 - eps)) }
ede_gap <- function(y, w, g, eps) {
  mug <- ave(y * w, g, FUN = sum) / ave(w, g, FUN = sum)
  c(individual = ede(y, w, eps), group_means = ede(mug, w, eps), difference = ede(mug, w, eps) - ede(y, w, eps))
}
# 5.3 Distributional characteristic of a QALY given to a target group (Feldstein 1972):
#     mean y^(-eps) among recipients / population mean, individual and sex x SEIFA group-mean bases
dist_char <- function(z, target, eps) {
  g <- paste(z$hgsex, z$sq); mug <- ave(z$ystd * z$w, g, FUN = sum) / ave(z$w, g, FUN = sum)
  mi <- z$ystd^(-eps); mg <- mug^(-eps)
  c(individual = wmean(mi[target], z$w[target]) / wmean(mi, z$w),
    group_means = wmean(mg[target], z$w[target]) / wmean(mg, z$w))
}
# 5.4 Adjustment for age within a ten-year band: weighted regression on SEIFA quintile
#     indicators and centred age; returns adjusted quintile means, the Q5-Q1 gap, the age
#     slope and the age-standardised values y_std
age_adjust <- function(y, w, sq, age) {
  ac <- age - sum(w * age) / sum(w)
  X  <- cbind(sapply(1:5, function(k) as.numeric(sq == k)), ac)
  ok <- is.finite(y) & is.finite(w) & w > 0 & !is.na(sq)
  b  <- tryCatch(solve(crossprod(X[ok, ] * sqrt(w[ok])), crossprod(X[ok, ] * sqrt(w[ok]), y[ok] * sqrt(w[ok]))), error = function(e) rep(NA_real_, 6))
  list(means = b[1:5], gap = b[5] - b[1], slope = b[6], y_std = y - b[6] * ac)
}
# 5.5 Bootstrap with the fitted models and the completed data held fixed (sampling error only).
#     cluster = NULL resamples respondents; otherwise whole clusters are resampled.
boot_se <- function(z, stat, B = 500, seed = 1, cluster = NULL) {
  set.seed(seed); n <- nrow(z)
  draw <- if (is.null(cluster)) function() sample.int(n, n, TRUE) else {
    idx <- split(seq_len(n), cluster); function() unlist(idx[sample.int(length(idx), length(idx), TRUE)], use.names = FALSE) }
  r <- replicate(B, stat(z[draw()]))
  if (is.null(dim(r))) c(se = sd(r, na.rm = TRUE), lo = quantile(r, .025, names = FALSE, na.rm = TRUE), hi = quantile(r, .975, names = FALSE, na.rm = TRUE))
  else rbind(se = apply(r, 1, sd, na.rm = TRUE), lo = apply(r, 1, quantile, .025, na.rm = TRUE), hi = apply(r, 1, quantile, .975, na.rm = TRUE))
}
# 5.6 Clusters for the bootstrap. "block": ten consecutive cross-wave identifiers
#     (substr(xwaveid, 1, 6)), the rule behind the reported SEs. "household": the household
#     identifier at the index wave (<prefix>hhrhid), read from the wave file.
make_clusters <- function(xwaveid, rule = "block", wave_file = NULL, prefix = NULL) {
  if (rule == "block") return(substr(xwaveid, 1, 6))
  hh <- haven::read_dta(wave_file, col_select = c("xwaveid", paste0(prefix, "hhrhid")))
  cl <- as.character(hh[[paste0(prefix, "hhrhid")]])[match(as.character(xwaveid), as.character(hh$xwaveid))]
  stopifnot(!anyNA(cl))
  cl
}
