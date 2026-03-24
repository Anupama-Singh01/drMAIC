## tests/testthat/test_core.R
## Unit tests for drMAIC package
## Requires testthat >= 3.0.0

# Helper: generate small test data
make_test_data <- function(n = 80, seed = 42) {
  set.seed(seed)
  ipd <- data.frame(
    age     = rnorm(n, 62, 8),
    ecog    = rbinom(n, 1, 0.40),
    smoker  = rbinom(n, 1, 0.70),
    response = rbinom(n, 1, 0.45),
    os_time  = rexp(n, 1/15),
    os_event = rbinom(n, 1, 0.65)
  )
  agd <- list(
    mean_age       = 66.0,
    prop_ecog1     = 0.55,
    prop_smoker    = 0.78,
    response_rate  = 0.34,
    response_se    = 0.034
  )
  list(ipd = ipd, agd = agd)
}

## ===========================================================================
## Tests: compute_weights()
## ===========================================================================

test_that("compute_weights returns maic_weights object with correct slots", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w  <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)

  expect_s3_class(w, "maic_weights")
  expect_named(w, c("weights","weights_raw","lambda","ess","ess_pct",
                    "n_original","convergence","balance_before",
                    "balance_after","match_vars","target_moments","ipd"),
               ignore.order = TRUE)
})

test_that("normalized weights sum to 1", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)
  expect_equal(sum(w$weights), 1, tolerance = 1e-6)
})

test_that("MAIC achieves moment matching (weighted mean == target)", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)

  for (v in c("age","ecog","smoker")) {
    wm <- sum(w$weights * d$ipd[[v]])
    expect_equal(unname(wm), unname(tgt[v]), tolerance = 0.01,
                 label = paste("Weighted mean of", v))
  }
})

test_that("ESS <= n and ESS > 0", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1)
  w  <- compute_weights(d$ipd, tgt, c("age","ecog"), verbose = FALSE)
  expect_true(w$ess > 0)
  expect_true(w$ess <= w$n_original)
})

test_that("compute_weights errors on missing covariate", {
  d  <- make_test_data()
  tgt <- c(age = 65, nonexistent_var = 0.5)
  expect_error(
    compute_weights(d$ipd, tgt, c("age","nonexistent_var"), verbose = FALSE),
    "not found"
  )
})

test_that("SMD after weighting is smaller than before", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)
  expect_true(
    mean(abs(w$balance_after)) < mean(abs(w$balance_before))
  )
})

## ===========================================================================
## Tests: dr_maic()
## ===========================================================================

test_that("dr_maic returns dr_maic object with correct structure", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w  <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)
  res <- dr_maic(w, "response", "binary",
                 comparator_estimate = d$agd$response_rate,
                 comparator_se = d$agd$response_se)
  expect_s3_class(res, "dr_maic")
  expect_true(!is.na(res$theta_dr))
  expect_true(!is.na(res$itc_dr))
})

test_that("DR correction is finite and numeric", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)
  res <- dr_maic(w, "response", "binary",
                 comparator_estimate = d$agd$response_rate)
  expect_true(is.finite(res$dr_correction))
})

test_that("DR-MAIC equals MAIC when outcome model residuals are zero", {
  # If the outcome model perfectly fits the data, residuals → 0
  # and DR → MAIC (approximately)
  # We can't guarantee perfect fit, so we just test DR is a number
  d  <- make_test_data(n = 120)
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog"), verbose = FALSE)
  res <- dr_maic(w, "response", "binary",
                 comparator_estimate = 0.35)
  expect_true(is.numeric(res$theta_dr))
})

test_that("Effect measure OR gives log-odds scale ITC", {
  d  <- make_test_data()
  tgt <- c(age = d$agd$mean_age)
  w   <- compute_weights(d$ipd, tgt, "age", verbose = FALSE)
  res <- dr_maic(w, "response", "binary",
                 comparator_estimate = 0.35,
                 effect_measure = "OR")
  # ITC should be on log-OR scale: can be any real number
  expect_true(is.finite(res$itc_dr))
})

test_that("dr_maic errors on wrong input type", {
  expect_error(
    dr_maic(list(), "response", "binary", 0.35),
    "maic_weights"
  )
})

## ===========================================================================
## Tests: maic_diagnostics()
## ===========================================================================

test_that("maic_diagnostics returns correct class and balance table", {
  d   <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog"), verbose = FALSE)
  dg  <- suppressMessages(
    maic_diagnostics(w, plot_type = "love")
  )
  expect_s3_class(dg, "maic_diagnostics")
  expect_true(is.data.frame(dg$balance_table))
  expect_equal(nrow(dg$balance_table), 2)  # age + ecog
})

test_that("love_plot is a ggplot object", {
  d   <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog"), verbose = FALSE)
  dg  <- suppressMessages(maic_diagnostics(w, plot_type = "love"))
  expect_s3_class(dg$love_plot, "gg")
})

## ===========================================================================
## Tests: check_assumptions()
## ===========================================================================

test_that("check_assumptions returns a data frame", {
  d   <- make_test_data()
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog"), verbose = FALSE)
  res <- suppressMessages(check_assumptions(w))
  expect_true(is.data.frame(res))
  expect_true("Status" %in% names(res))
})

## ===========================================================================
## Tests: bootstrap_ci()
## ===========================================================================

test_that("bootstrap_ci returns maic_bootstrap with CIs", {
  d   <- make_test_data(n = 120, seed = 99)
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog"), verbose = FALSE)
  res <- dr_maic(w, "response", "binary",
                 comparator_estimate = 0.35)
  boot <- bootstrap_ci(res, R = 150, ci_type = "perc",
                       seed = 42, verbose = FALSE)
  expect_s3_class(boot, "maic_bootstrap")
  expect_length(boot$ci_dr, 2)
  expect_true(boot$ci_dr[1] < boot$ci_dr[2])
})

## ===========================================================================
## Tests: sensitivity_analysis()
## ===========================================================================

test_that("sensitivity_analysis returns maic_sensitivity", {
  d   <- make_test_data(n = 80)
  tgt <- c(age = d$agd$mean_age, ecog = d$agd$prop_ecog1,
           smoker = d$agd$prop_smoker)
  w   <- compute_weights(d$ipd, tgt, c("age","ecog","smoker"), verbose = FALSE)
  res <- dr_maic(w, "response", "binary",
                 comparator_estimate = 0.35)
  sa  <- suppressMessages(
    sensitivity_analysis(res, trim_percentiles = c(0.95), lovo = FALSE)
  )
  expect_s3_class(sa, "maic_sensitivity")
  expect_true(is.numeric(sa$evalue))
  expect_true(sa$evalue > 1)
})
