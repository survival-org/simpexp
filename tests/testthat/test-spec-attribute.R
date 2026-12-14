test_that("the specification is attached and complete", {
  set.seed(31)
  d   <- data.frame(x = rnorm(100), trt = rbinom(100, 1, 0.5))
  sim <- sim_pexp(~ log(0.2) + 0.3 * x, d, cut = seq(0, 10, by = 0.5))
  spec <- attr(sim, "simpexp")

  expect_s3_class(spec, "simpexp_spec")
  expect_setequal(names(spec),
    c("transitions", "cut", "origin", "terminal_states", "censoring_states",
      "max_transitions", "keep_history", "data", "covariates", "exposures",
      "censoring"))
  expect_equal(spec$exposures, character(0))
  expect_s3_class(spec$transitions[[1L]], "pexp_transition")
  expect_equal(spec$cut, seq(0, 10, by = 0.5))
  expect_equal(nrow(spec$data), 100L)
  expect_setequal(spec$covariates, c("x", "trt"))
  expect_null(spec$censoring)
})

test_that("formula environments are kept, so environment lookups still resolve", {
  rates <- c(0.05, 0.2, 0.35, 0.2, 0.1)
  sim <- sim_pexp(~ log(rates[interval]), data.frame(id = 1:50),
    cut = c(0, 1, 2, 4, 7, 10))
  env <- environment(attr(sim, "simpexp")$transitions[[1L]]$formula)
  expect_true(exists("rates", envir = env))
  # and the specification can therefore be simulated from again
  expect_s3_class(sim_pexp(sim), "sim_df")
})

test_that("the attribute survives row subsetting but not column selection", {
  set.seed(32)
  sim <- sim_pexp(~ log(0.3), data.frame(id = 1:50), cut = seq(0, 10, by = 0.5))
  expect_false(is.null(attr(sim[1:5, ], "simpexp")))
  expect_false(is.null(attr(head(sim, 3), "simpexp")))
  expect_false(is.null(attr(rbind(sim, sim), "simpexp")))
  expect_null(attr(sim[, 1, drop = FALSE], "simpexp"))
  expect_null(attr(subset(sim, select = c(id, status)), "simpexp"))
})

test_that("add_censoring carries the attribute and records what it did", {
  set.seed(33)
  sim <- sim_pexp(~ log(0.2), data.frame(id = 1:100), cut = seq(0, 10, by = 0.5))

  by_rate <- add_censoring(sim, rate = 0.15)
  expect_false(is.null(attr(by_rate, "simpexp")))
  expect_length(attr(by_rate, "simpexp")$censoring, 1L)
  expect_equal(attr(by_rate, "simpexp")$censoring[[1L]]$rate, 0.15)
  expect_null(attr(by_rate, "simpexp")$censoring[[1L]]$times)

  by_times <- add_censoring(sim, times = rep(3, 100), keep_censoring_time = TRUE)
  step <- attr(by_times, "simpexp")$censoring[[1L]]
  expect_equal(step$times, setNames(rep(3, 100), 1:100))
  expect_null(step$rate)
  expect_true(step$keep_censoring_time)
})
