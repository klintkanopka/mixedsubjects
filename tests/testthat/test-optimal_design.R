test_that("optimal_design returns msd_design class", {
  td <- make_test_data()
  design <- optimal_design(td$msd, budget = 10000, cost_human = 10,
                           cost_prediction = 0.01)

  expect_s3_class(design, "msd_design")
})

test_that("optimal_n_obs >= min_observed", {
  td <- make_test_data()
  design <- optimal_design(td$msd, budget = 10000, cost_human = 10,
                           cost_prediction = 0.01, min_observed = 20)

  expect_gte(design$optimal_n_obs, 20)
})

test_that("budget_used <= budget", {
  td <- make_test_data()
  design <- optimal_design(td$msd, budget = 10000, cost_human = 10,
                           cost_prediction = 0.01)

  expect_lte(design$budget_used, 10000)
})

test_that("optimal_variance > 0", {
  td <- make_test_data()
  design <- optimal_design(td$msd, budget = 10000, cost_human = 10,
                           cost_prediction = 0.01)

  expect_gt(design$optimal_variance, 0)
})

test_that("optimal_estimator is a valid name", {
  td <- make_test_data()
  design <- optimal_design(td$msd, budget = 10000, cost_human = 10,
                           cost_prediction = 0.01)

  valid_names <- c("dim", "greg", "ppi", "dt", "dip", "dip_pp", "dt_dip")
  expect_true(design$optimal_estimator %in% valid_names)
})

# --- Error cases ---

test_that("optimal_design errors on non-msd_data", {
  expect_error(
    optimal_design(data.frame(x = 1), budget = 100, cost_human = 1,
                   cost_prediction = 0.01),
    "must be an msd_data object"
  )
})

test_that("optimal_design errors on budget <= 0", {
  td <- make_test_data()
  expect_error(
    optimal_design(td$msd, budget = -100, cost_human = 10,
                   cost_prediction = 0.01),
    "must be positive"
  )
})

test_that("optimal_design errors on cost_human <= 0", {
  td <- make_test_data()
  expect_error(
    optimal_design(td$msd, budget = 10000, cost_human = -1,
                   cost_prediction = 0.01),
    "must be positive"
  )
})

test_that("optimal_design errors on treatment_prob outside (0,1)", {
  td <- make_test_data()
  expect_error(
    optimal_design(td$msd, budget = 10000, cost_human = 10,
                   cost_prediction = 0.01, treatment_prob = 0),
    "treatment_prob must be between 0 and 1"
  )
  expect_error(
    optimal_design(td$msd, budget = 10000, cost_human = 10,
                   cost_prediction = 0.01, treatment_prob = 1),
    "treatment_prob must be between 0 and 1"
  )
})

# --- D-T DiP projection with nearly collinear predictions (fixed in 1.1.1) ---

make_collinear_pilot <- function(seed, n = 700, noise = 0.14) {
  set.seed(seed)
  u <- rnorm(n)
  obs <- data.frame(S0 = u + rnorm(n, sd = noise),
                    S1 = u + 0.2 + rnorm(n, sd = noise),
                    D = rbinom(n, 1, 0.5))
  obs$Y <- 0.8 * u + 0.2 * obs$D + rnorm(n, sd = 0.6)
  pool <- obs[sample(n, n, replace = TRUE), c("D", "S0", "S1")]
  msd_data(observed = obs[c("Y", "D", "S0", "S1")], unobserved = pool)
}

test_that("pool moments come from the pool and form a valid covariance matrix", {
  pilot <- make_collinear_pilot(3)
  mo <- extract_pilot_moments(pilot)
  un <- pilot$unobserved
  expect_equal(mo$var_S1_pool, var(un$S1))
  expect_equal(mo$var_S0_pool, var(un$S0))
  expect_lte(mo$cov_S1_S0^2, mo$var_S1_pool * mo$var_S0_pool)
  expect_equal(mo$var_S_diff,
               mo$var_S1_pool + mo$var_S0_pool - 2 * mo$cov_S1_S0)
  # The case this guards against: arm variances with the pool covariance imply
  # a correlation above 1 for this pilot
  expect_gt(mo$cov_S1_S0 / sqrt(mo$var_S1 * mo$var_S0), 1)
})

test_that("projected D-T DiP variance never exceeds DiP++ and falls with pool size", {
  m_grid <- c(2, 5, 20, 100, 1000, 20000)
  for (seed in 1:25) {
    mo <- extract_pilot_moments(make_collinear_pilot(seed, noise = 0.05 + 0.015 * seed))
    v_dt <- sapply(m_grid, function(m) expected_variance("dt_dip", 400, m, 0.5, mo))
    v_pp <- sapply(m_grid, function(m) expected_variance("dip_pp", 400, m, 0.5, mo))
    expect_true(all(is.finite(v_dt)) && all(v_dt > 0))
    # D-T DiP nests DiP++ (lambda1 = lambda0), so its optimum cannot be worse
    expect_true(all(v_dt <= v_pp * (1 + 1e-8)))
    # More prediction-only units can only help
    expect_true(all(diff(v_dt) <= 1e-12))
  }
})

test_that("optimal_design does not pick a tiny pool for D-T DiP with collinear predictions", {
  pilot <- make_collinear_pilot(3)
  design <- optimal_design(pilot, budget = 2002, cost_human = 5,
                           cost_prediction = 0.05)
  dt <- design$all_results$dt_dip
  pp <- design$all_results$dip_pp
  expect_lte(dt$optimal_variance, pp$optimal_variance * (1 + 1e-8))
  # Before 1.1.1 this pilot gave n_obs = 400 with 20 prediction-only units and
  # a projected variance about a quarter of the DiP++ optimum
  expect_gt(dt$optimal_variance, 0.9 * pp$optimal_variance)
  expect_gt(dt$optimal_n_unobs, 100)
})
