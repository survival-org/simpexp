test_that("classify_hazard reads the three name sets off the formula", {
  st <- c("healthy", "ill", "dead")

  c0 <- classify_hazard(~ log(0.1))
  expect_equal(c0$dependence, "nothing")
  expect_equal(c0$clock, "Markov")

  c1 <- classify_hazard(~ log(0.1) + 0.05 * t)
  expect_equal(c1$dependence, "time")
  expect_equal(c1$clock, "Markov")
  expect_equal(c1$time, "t")

  c2 <- classify_hazard(~ log(0.1) + 0.3 * x, covariates = c("x", "trt"))
  expect_equal(c2$dependence, "covariates")
  expect_equal(c2$covariates, "x")
  expect_equal(c2$clock, "Markov")

  c3 <- classify_hazard(~ log(0.1) + 0.4 * t_sojourn)
  expect_equal(c3$clock, "semi-Markov")
  expect_equal(c3$dependence, "history")

  c4 <- classify_hazard(~ log(0.1) + 0.5 * n_visits_ill, states = st)
  expect_equal(c4$dependence, "history")
  expect_equal(c4$history, "n_visits_ill")
  expect_equal(c4$clock, "non-Markov")

  # looking at when the state was entered is also history dependence
  expect_equal(classify_hazard(~ log(0.1) - 0.2 * t_entry)$clock, "non-Markov")
  expect_equal(classify_hazard(~ log(0.1) - 0.2 * t_entry)$dependence, "history")
  expect_equal(classify_hazard(~ log(0.1) + n_transitions, states = st)$clock,
    "non-Markov")

  # history beats covariates in the headline, both are still reported
  c5 <- classify_hazard(~ log(0.1) + 0.3 * x + 0.2 * t_total_ill,
    covariates = "x", states = st)
  expect_equal(c5$dependence, "history")
  expect_equal(c5$covariates, "x")
})

test_that("objects from the formula's environment are reported, not misread", {
  rates <- c(0.1, 0.2, 0.3)
  f <- ~ log(rates[interval])
  cl <- classify_hazard(f, covariates = "x")
  expect_equal(cl$other, "rates")
  expect_equal(cl$time, "interval")
  expect_equal(cl$dependence, "time")

  # a covariate used as an index is still recognised as a covariate
  cl2 <- classify_hazard(~ log(rates[cbind(grp, interval)]), covariates = "grp")
  expect_equal(cl2$covariates, "grp")
  expect_equal(cl2$other, "rates")
})

test_that("the process clock is the strongest claim any hazard forces", {
  mk <- function(...) lapply(list(...), function(f) classify_hazard(f, states = "ill"))
  expect_equal(process_clock(mk(~ log(0.1), ~ log(0.2) + t)), "Markov")
  expect_equal(process_clock(mk(~ log(0.1), ~ log(0.2) + t_sojourn)), "semi-Markov")
  expect_equal(process_clock(mk(~ log(0.1) + t_sojourn, ~ log(0.2) + n_visits_ill)),
    "non-Markov")
})
