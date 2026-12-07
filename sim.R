# =============================================================================
# Missing baseline viral load in a "treatment-naive" cohort: simulation engine
# (sourced by dashboard.qmd; can also be run on its own, see the bottom of this file)
#
# Variables:
#   age = 1 if aged 40+
#   v0  = baseline VL category. Two levels (default): suppressed vs not
#         suppressed. Three levels (three_level = TRUE): not suppressed is
#         split into moderate and high VL.
#         Coded 1 = not suppressed (moderate if three levels), 2 = high,
#         3 = suppressed (undocumented prior ART -> not truly naive;
#         eligibility requires v0 != 3). With two levels, v0 is never 2.
#   y6  = 1 if suppressed at 6 months (outcome)
#
# Estimand: P(y6 = 1 | v0 != 3), suppression at 6 months among the truly naive.
#
# Baseline VL missingness (overall proportion fixed at p_miss0 in every scenario):
#   MCAR: constant
#   MAR : depends on age
#   MNAR: depends on age and on the true baseline VL category v0
# The 6-month outcome is always observed.
#
# Approaches:
#   0. Full data (no missingness): benchmark analysis with no missing values
#   1. Complete-case: observed viremic at baseline
#   2. Exclude-then-impute: drop observed suppressed, impute in those left
#   3. Impute-then-exclude: impute in everyone, drop imputed suppressed in each
#      imputation, pool with Rubin's rules
#
# File layout:
#   Inputs -> Calibration (derive) -> Data-generating mechanism -> Imputation
#   -> Variance -> One cohort (analyze) -> Replicates (run_sim, summarize_sim)
# =============================================================================

library(parallel)

expit <- function(x) 1 / (1 + exp(-x))

# Baseline VL category codes. With two levels, MOD means "not suppressed" and
# HIGH never occurs; the codes stay the same so the rest of the code doesn't
# need to branch on the number of levels.
MOD  <- 1
HIGH <- 2
SUPP <- 3

# ---- Inputs -----------------------------------------------------------------
# User-facing parameters: overall (marginal) targets and odds ratios.
# derive() converts them into the by-age probabilities that the data-generating
# mechanism uses, adding p_old, p_supp_young, p_supp_old, p_high_young,
# p_high_old, p_y_mod_young and p_y_mod_old.
inputs <- list(
  p_young         = 0.50,  # P(age < 40)
  p_supp          = 0.30,  # P(suppressed at baseline), overall
  or_supp_age     = 2.50,  # OR of suppressed at baseline, 40+ vs <40
  p_y_naive       = 0.70,  # P(suppressed at 6 months | not suppressed at baseline) = the truth
  or_y_age        = 2.50,  # OR of suppressed at 6 months, 40+ vs <40 (truly naive)
  p_y_supp        = 0.95,  # P(suppressed at 6 months | suppressed at baseline)
  p_miss0         = 0.20,  # P(baseline VL missing), all scenarios
  or_age          = 2.50,  # OR of missing baseline VL, 40+ vs <40 (MAR)
  or_age_mnar     = 2.50,  # OR of missing baseline VL, 40+ vs <40, given baseline VL (MNAR)
  or_supp         = 3.20,  # OR of missing baseline VL, suppressed vs not suppressed (moderate VL) (MNAR)
  # Three-level baseline VL only
  three_level     = FALSE, # split not suppressed into moderate and high VL
  p_high          = 0.50,  # P(high VL | not suppressed at baseline), overall
  or_high_age     = 1.00,  # OR of high vs moderate VL (among not suppressed), 40+ vs <40
  or_y_high       = 0.40,  # OR of suppressed at 6 months, high vs moderate VL
  or_high         = 1.00   # OR of missing baseline VL, high vs moderate VL (MNAR)
)

# ---- Calibration ------------------------------------------------------------
# By-age probabilities with a given 40+ vs <40 odds ratio whose weighted
# average equals `target`. w_young and w_old are the sizes of each age group in
# the population the target refers to (they need not sum to 1).
# Returns c(young = ..., old = ...).
by_age <- function(target, or, w_young, w_old) {
  # Solve for the <40 intercept on the logit scale; 40+ is that plus log(or)
  gap <- function(a) {
    (w_young * expit(a) + w_old * expit(a + log(or))) / (w_young + w_old) - target
  }
  a <- uniroot(gap, c(-30, 30), tol = 1e-10)$root
  c(young = expit(a), old = expit(a + log(or)))
}

# Add the derived by-age probabilities to parameter list p and return it
derive <- function(p) {
  p$p_old <- 1 - p$p_young

  # Baseline suppression by age, averaging to p_supp over the whole population
  s <- by_age(p$p_supp, p$or_supp_age, 1 - p$p_old, p$p_old)
  p$p_supp_young <- s[["young"]]
  p$p_supp_old   <- s[["old"]]

  # High vs moderate VL by age. p_high is defined among those not suppressed,
  # so the weights are each age group's share of the not-suppressed population.
  if (isTRUE(p$three_level)) {
    h <- by_age(p$p_high, p$or_high_age,
                (1 - p$p_old) * (1 - p$p_supp_young),
                p$p_old * (1 - p$p_supp_old))
    p$p_high_young <- h[["young"]]
    p$p_high_old   <- h[["old"]]
  } else {
    p$p_high_young <- p$p_high_old <- 0   # two levels: nobody has high VL
  }

  # 6-month suppression among the truly naive (v0 != SUPP): solve for the
  # moderate-VL, <40 intercept so that the marginal probability over the
  # (age, v0) cells is p_y_naive. Must come after the block above, because
  # cells() uses p_high_young and p_high_old.
  cl    <- cells(p)
  naive <- cl$v0 != SUPP
  lp    <- log(p$or_y_age) * cl$age + log(p$or_y_high) * (cl$v0 == HIGH)
  gap   <- function(a) sum((cl$w * expit(a + lp))[naive]) / sum(cl$w[naive]) - p$p_y_naive
  a     <- uniroot(gap, c(-30, 30), tol = 1e-10)$root
  p$p_y_mod_young <- expit(a)
  p$p_y_mod_old   <- expit(a + log(p$or_y_age))
  p
}

# ---- Data-generating mechanism ----------------------------------------------
# Linear predictor for P(baseline VL MISSING), without the intercept
# (miss_intercept() supplies the intercept that gives p_miss0 overall)
miss_lp <- function(p, mech, age, v0) {
  switch(mech,
         MCAR = 0 * age,
         MAR  = log(p$or_age) * age,
         MNAR = log(p$or_age_mnar) * age +
           log(p$or_high) * (v0 == HIGH) +
           log(p$or_supp) * (v0 == SUPP))
}

# P(suppressed at 6 months | v0, age). Moderate VL uses the calibrated by-age
# probability; high VL shifts it by or_y_high on the logit scale; suppressed at
# baseline uses p_y_supp regardless of age.
p_y6 <- function(p, v0, age) {
  mod <- ifelse(age == 1, p$p_y_mod_old, p$p_y_mod_young)
  ifelse(v0 == SUPP, p$p_y_supp,
         ifelse(v0 == HIGH, expit(qlogis(mod) + log(p$or_y_high)), mod))
}

# P(v0 | age): one row per person, columns moderate, high, suppressed
p_v0 <- function(p, age) {
  ps <- ifelse(age == 1, p$p_supp_old, p$p_supp_young)
  ph <- ifelse(age == 1, p$p_high_old, p$p_high_young)
  cbind((1 - ps) * (1 - ph), (1 - ps) * ph, ps)
}

# Joint distribution of (age, v0): 6 cells with population weights w.
# The high cells have weight 0 with two levels.
cells <- function(p) {
  cl    <- expand.grid(v0 = c(MOD, HIGH, SUPP), age = 0:1)
  p_age <- ifelse(cl$age == 1, p$p_old, 1 - p$p_old)
  cl$w  <- p_age * p_v0(p, cl$age)[cbind(seq_len(6), cl$v0)]   # P(age) * P(v0 | age)
  cl
}

default_params <- derive(inputs)

# Intercept that gives p_miss0 missing overall. Exact (no simulation needed),
# because all variables in the missingness model are discrete.
miss_intercept <- function(p, mech) {
  cl  <- cells(p)
  lp  <- miss_lp(p, mech, cl$age, cl$v0)
  gap <- function(a) sum(cl$w * expit(a + lp)) - p$p_miss0
  uniroot(gap, c(-30, 30), tol = 1e-10)$root
}

# P(missing baseline VL) in each (age, v0) cell, in the row order of cells()
p_miss_cells <- function(p, mech) {
  cl <- cells(p)
  expit(miss_intercept(p, mech) + miss_lp(p, mech, cl$age, cl$v0))
}

# Truth: P(y6 = 1 | not suppressed at baseline). The same in every scenario,
# because missingness doesn't change the data-generating distribution.
true_value <- function(p) {
  cl    <- cells(p)
  naive <- cl$v0 != SUPP
  sum((cl$w * p_y6(p, cl$v0, cl$age))[naive]) / sum(cl$w[naive])
}

# Implied quantities for each scenario: share missing by baseline VL category
# and by age, and share truly suppressed among those missing. miss_vir pools
# moderate and high. With two levels, miss_high is NaN (nobody is high) and
# miss_mod equals miss_vir.
describe_scenarios <- function(p) {
  cl <- cells(p)
  # Share missing within the cells flagged by `keep`
  share <- function(pm, keep) sum((cl$w * pm)[keep]) / sum(cl$w[keep])
  do.call(rbind, lapply(c("MCAR", "MAR", "MNAR"), function(mech) {
    pm <- p_miss_cells(p, mech)
    data.frame(scenario   = mech,
               miss_vir   = share(pm, cl$v0 != SUPP),
               miss_mod   = share(pm, cl$v0 == MOD),
               miss_high  = share(pm, cl$v0 == HIGH),
               miss_supp  = share(pm, cl$v0 == SUPP),
               miss_young = share(pm, cl$age == 0),
               miss_old   = share(pm, cl$age == 1),
               supp_among_missing = sum((cl$w * pm)[cl$v0 == SUPP]) / sum(cl$w * pm))
  }))
}

# Simulate one cohort of size n under missingness mechanism `mech`.
# a0 is the missingness intercept from miss_intercept(p, mech), passed in so it
# is computed once per scenario rather than once per replicate.
# Returns age, true v0, y6, and v0_obs (v0 with the missing values set to NA).
gen <- function(n, p, mech, a0) {
  age <- rbinom(n, 1, p$p_old)
  # Draw v0 by inverse CDF: 1 + number of cumulative probabilities below a uniform
  cp  <- t(apply(p_v0(p, age), 1, cumsum))
  v0  <- 1 + rowSums(runif(n) > cp[, 1:2])
  y6  <- rbinom(n, 1, p_y6(p, v0, age))
  m0  <- runif(n) < expit(a0 + miss_lp(p, mech, age, v0))   # TRUE = baseline VL missing
  data.frame(age, v0, y6, v0_obs = ifelse(m0, NA, v0))
}

# ---- Imputation -------------------------------------------------------------
# Baseline VL category is the only variable imputed. Age and y6 are binary and
# always observed, so the imputation model can be saturated: one set of
# category probabilities for each of the 4 age x y6 cells. In each imputation
# those probabilities are drawn from their posterior (Dirichlet with counts
# + 1/2, i.e. a Jeffreys prior; a Beta when two categories are observed), and
# then the missing values are drawn from them. Redrawing the probabilities in
# every imputation makes the imputations proper, so Rubin's rules account for
# uncertainty in the imputation model.
#
# A category never observed in d is never imputed:
#   - With two levels, HIGH never occurs, so it is never imputed.
#   - In exclude-then-impute, the observed suppressed are dropped before
#     impute() is called, so SUPP is never imputed. With two levels that leaves
#     MOD as the only category, and every missing value is set to MOD.
#
# d: data frame with age and y6 (0/1, complete) and v0_obs (1..L or NA)
# m: number of imputations
# L: number of category codes (3 = MOD, HIGH, SUPP, whatever the number of levels)
# Returns a list of m completed copies of v0_obs.
impute <- function(d, m, L = 3) {
  K    <- 4                      # number of age x y6 cells
  g    <- 1 + d$age + 2 * d$y6   # cell index, 1..K
  miss <- is.na(d$v0_obs)
  obs  <- !miss

  # K x L table of observed counts (row = cell, column = VL category).
  # Cell g and category v map to index g + K * (v - 1); matrix() fills by column.
  cnt  <- matrix(tabulate(g[obs] + K * (d$v0_obs[obs] - 1), K * L), K, L)
  seen <- colSums(cnt) > 0       # categories observed in at least one cell

  lapply(seq_len(m), function(k) {
    v0 <- d$v0_obs

    # Only one category observed: impute it for everyone (nothing to draw)
    if (sum(seen) == 1) {
      v0[miss] <- which(seen)
      return(v0)
    }

    # Dirichlet draw for each cell: independent Gamma(count + 1/2) draws,
    # normalized within the row below. Unseen categories get probability 0.
    P  <- matrix(rgamma(K * L, cnt + 0.5), K, L) * rep(seen, each = K)
    cp <- t(apply(P / rowSums(P), 1, cumsum))   # cumulative probabilities, K x L

    # Inverse-CDF draw: category = 1 + number of cumulative probabilities below
    # a uniform draw (the last column, always 1, is dropped). A category with
    # probability 0 adds no width, so it can never be drawn.
    v0[miss] <- 1 + rowSums(runif(sum(miss)) > cp[g[miss], -L, drop = FALSE])
    v0
  })
}

# ---- Variance ---------------------------------------------------------------
# Proportion with its binomial (Wald) SE; df = Inf gives a normal-based CI
binom_se <- function(y) {
  p <- mean(y)
  c(est = p, se = sqrt(p * (1 - p) / length(y)), df = Inf)
}

# Pool per-imputation proportions with Rubin's rules. ylist holds the outcome
# vector for each imputation; the lengths can differ, because who is in the
# analytic cohort depends on the imputed v0. Returns the pooled estimate, the
# total SE, and Rubin's (1987) degrees of freedom (Inf if the imputations agree
# exactly, i.e. no between-imputation variance).
pool_props <- function(ylist) {
  q  <- sapply(ylist, mean)                                        # estimate per imputation
  u  <- sapply(ylist, function(y) mean(y) * (1 - mean(y)) / length(y))  # its variance
  m  <- length(q)
  W  <- mean(u)                  # within-imputation variance
  B  <- var(q)                   # between-imputation variance
  Tv <- W + (1 + 1 / m) * B      # total variance
  df <- if (B > 0) (m - 1) * (1 + W / ((1 + 1 / m) * B))^2 else Inf
  c(est = mean(q), se = sqrt(Tv), df = df)
}

# ---- One cohort: all approaches ---------------------------------------------
# Apply every approach to one simulated cohort d, using m imputations.
# One row per approach: estimate, SE, df, 95% CI, n analyzed, and the number of
# truly suppressed (not naive) people left in the analytic cohort. For the
# imputation approaches, n and n_supp are averaged over imputations.
analyze <- function(d, m) {
  out <- list()
  add <- function(name, res, n, n_supp) out[[name]] <<- c(res, n = n, n_supp = n_supp)
  supp <- d$v0 == SUPP   # truly suppressed at baseline (known only in simulation)

  # 0. Full data: everyone truly naive, using the true v0
  add("0. Full data (no missingness)", binom_se(d$y6[!supp]), sum(!supp), 0)

  # 1. Complete-case: baseline VL observed and not suppressed
  c1 <- !is.na(d$v0_obs) & d$v0_obs != SUPP
  add("1. Complete-case", binom_se(d$y6[c1]), sum(c1), 0)

  # 2. Exclude-then-impute: drop the observed suppressed, then impute among
  #    those left. SUPP is never observed there, so it is never imputed and
  #    everyone kept stays in every imputation.
  k2   <- is.na(d$v0_obs) | d$v0_obs != SUPP
  y2   <- d$y6[k2]
  imp2 <- impute(d[k2, ], m)
  add("2. Exclude-then-impute",
      pool_props(lapply(imp2, function(v) y2[v != SUPP])),
      mean(sapply(imp2, function(v) sum(v != SUPP))),
      mean(sapply(imp2, function(v) sum(supp[k2][v != SUPP]))))

  # 3. Impute-then-exclude: impute in everyone, then drop those imputed (or
  #    observed) suppressed separately in each imputation
  imp3 <- impute(d, m)
  add("3. Impute-then-exclude",
      pool_props(lapply(imp3, function(v) d$y6[v != SUPP])),
      mean(sapply(imp3, function(v) sum(v != SUPP))),
      mean(sapply(imp3, function(v) sum(supp[v != SUPP]))))

  # Stack the approaches and add 95% CIs (t with Rubin's df; normal if df = Inf)
  r    <- do.call(rbind, out)
  half <- qt(0.975, r[, "df"]) * r[, "se"]
  data.frame(approach = rownames(r), r,
             lcl = r[, "est"] - half, ucl = r[, "est"] + half,
             row.names = NULL)
}

# ---- Plot colors (UNC brand; also in unc.scss) -------------------------------
unc <- c(carolina = "#4B9CD3", navy = "#13294B", pine = "#006D6A", clay = "#E95550")
approach_cols <- c("0. Full data (no missingness)" = unname(unc["navy"]),
                   "1. Complete-case"              = unname(unc["carolina"]),
                   "2. Exclude-then-impute"        = unname(unc["clay"]),
                   "3. Impute-then-exclude"        = unname(unc["pine"]))

# ---- Replicates -------------------------------------------------------------
# Run `reps` replicates of cohort size n for each missingness mechanism, in
# parallel. Each replicate gets its own seed, so results are reproducible and
# don't depend on the number of cores. progress, if given, is called as
# progress(fraction done, mechanism) after each mechanism (used by the dashboard).
# Returns a long data frame: one row per scenario x replicate x approach.
run_sim <- function(p, n, reps, m, mechs = c("MCAR", "MAR", "MNAR"), seed = 24601,
                    cores = max(1, detectCores() - 1), progress = NULL) {
  # Evaluate the arguments now, before mclapply forks (e.g. reactive Shiny inputs)
  force(p)
  force(n)
  force(m)
  force(seed)

  do.call(rbind, lapply(seq_along(mechs), function(i) {
    mech <- mechs[i]
    a0   <- miss_intercept(p, mech)   # same for every replicate in this scenario
    res  <- mclapply(seq_len(reps), function(r) {
      set.seed(seed + 100000 * i + r)
      cbind(scenario = mech, rep = r, analyze(gen(n, p, mech, a0), m))
    }, mc.cores = cores)
    if (!is.null(progress)) progress(i / length(mechs), mech)
    do.call(rbind, res)
  }))
}

# Performance by scenario and approach:
#   bias = mean(est) - truth; ESE = SD of estimates (empirical SE);
#   ASE = mean estimated SE; rmse; coverage = share of 95% CIs containing the
#   truth; n and n_supp = mean analytic n and mean number truly suppressed in it
summarize_sim <- function(sims, truth) {
  sims$scenario <- factor(sims$scenario, c("MCAR", "MAR", "MNAR"))
  groups <- split(sims, ~ scenario + approach, drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(s) {
    data.frame(scenario = s$scenario[1], approach = s$approach[1],
               mean_est = mean(s$est),
               bias     = mean(s$est) - truth,
               ESE      = sd(s$est),
               ASE      = mean(s$se),
               rmse     = sqrt(mean((s$est - truth)^2)),
               coverage = mean(s$lcl <= truth & truth <= s$ucl),
               n        = mean(s$n),
               n_supp   = mean(s$n_supp),
               row.names = NULL)
  }))
  out[order(out$scenario, out$approach), ]   # scenario first, then approach
}

# ---- Run on its own ---------------------------------------------------------
# Runs only when this file is executed directly (e.g. Rscript), not when
# sourced by dashboard.qmd
if (sys.nframe() == 0) {
  p     <- default_params
  truth <- true_value(p)
  t0    <- Sys.time()
  sims  <- run_sim(p, n = 3000, reps = 5000, m = 20)
  cat(sprintf("Truth %.1f%% (%.0f s)\n", 100 * truth, difftime(Sys.time(), t0, units = "secs")))
  print(summarize_sim(sims, truth), digits = 3, row.names = FALSE)
}
