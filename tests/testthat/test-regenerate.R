test_that("regeneration with the same data and seed reproduces the original", {
  d <- data.frame(x = rnorm(300), trt = rbinom(300, 1, 0.5))
  grid <- seq(0, 10, by = 0.5)

  set.seed(51); orig  <- sim_pexp(~ log(0.2) + 0.5 * trt - 0.3 * x, d, cut = grid)
  set.seed(51); again <- sim_pexp(orig)
  expect_equal(as.data.frame(orig), as.data.frame(again))

  set.seed(52); other <- sim_pexp(orig)
  # same subjects and covariates, different draws
  expect_equal(orig$id, other$id)
  expect_equal(orig$x, other$x)
  expect_false(identical(orig$tstop, other$tstop))
})

test_that("regeneration with new data respects the stored hazards", {
  set.seed(53)
  orig <- sim_pexp(~ log(0.2) + 0.5 * trt,
    data.frame(trt = rbinom(200, 1, 0.5)), cut = seq(0, 10, by = 0.5))

  nd   <- data.frame(trt = rep(0:1, each = 15000))
  fresh <- sim_pexp(orig, data = nd)
  expect_equal(length(unique(fresh$id)), 30000L)

  # occurrence/exposure rate per group is the specified hazard
  for (k in 0:1) {
    e <- fresh[fresh$trt == k, ]
    expect_equal(sum(e$status) / sum(e$tstop - e$tstart), 0.2 * exp(0.5 * k),
      tolerance = 0.03)
  }
})

test_that("new data is checked against the covariates the hazards use", {
  set.seed(54)
  orig <- sim_pexp(~ log(0.2) + 0.3 * x, data.frame(x = rnorm(50), z = 1),
    cut = seq(0, 5, by = 0.5))
  expect_error(sim_pexp(orig, data = data.frame(z = 1)), "missing covariate")
  # an unused covariate need not be supplied
  expect_s3_class(sim_pexp(orig, data = data.frame(x = rnorm(10))), "sim_df")
})

test_that("all three wrappers regenerate the full stored process", {
  set.seed(55)
  m <- sim_pexp_msm(
    list(transition("a", "b", ~ log(0.4)), transition("b", "c", ~ log(0.3)),
         transition("a", "lost", ~ log(0.1))),
    data.frame(id = 1:300), cut = seq(0, 10, by = 0.5),
    censoring_states = "lost")

  for (f in list(sim_pexp, sim_pexp_cr, sim_pexp_msm)) {
    r <- f(m)
    expect_s3_class(r, "sim_df")
    expect_setequal(levels(r$from), c("a", "b", "c", "lost"))
    expect_equal(attr(r, "simpexp")$censoring_states, "lost")
    expect_true(all(r$status[!is.na(r$to) & r$to == "lost"] == 0L))
  }
})

test_that("arguments written in the call override the stored ones", {
  set.seed(56)
  orig <- sim_pexp(~ log(0.2), data.frame(id = 1:200), cut = seq(0, 10, by = 0.5))

  short <- sim_pexp(orig, cut = seq(0, 3, by = 0.5))
  expect_equal(max(short$tstop), 3)
  # the stored specification is untouched
  expect_equal(max(attr(orig, "simpexp")$cut), 10)
  # and the override is recorded in the new object
  expect_equal(max(attr(short, "simpexp")$cut), 3)

  expect_error(sim_pexp(orig, origin = "nope"), "no transitions defined",
    ignore.case = TRUE)
  expect_error(sim_pexp_msm(orig, nonsense = 1), "unused argument")
})

test_that("censoring added after the fact is applied again", {
  set.seed(57)
  orig <- sim_pexp(~ log(0.1), data.frame(id = 1:2000), cut = seq(0, 10, by = 0.5))
  cens <- add_censoring(orig, rate = 0.4)

  set.seed(58); regen <- sim_pexp(cens)
  expect_lt(mean(regen$status), mean(orig$status))
  expect_equal(attr(regen, "simpexp")$censoring[[1L]]$rate, 0.4)
  # given times are reapplied exactly
  fixed <- add_censoring(orig, times = rep(2, 2000))
  expect_true(all(sim_pexp(fixed)$tstop <= 2 + 1e-9))
})

test_that("censoring added in several steps is applied again in full", {
  set.seed(60)
  orig  <- sim_pexp(~ log(0.1), data.frame(id = 1:500), cut = seq(0, 10, by = 0.5))
  twice <- add_censoring(add_censoring(orig, times = rep(2, 500)), rate = 0.1)
  regen <- sim_pexp(twice)
  expect_true(all(regen$tstop <= 2))
  expect_true(any(regen$status == 0L & regen$tstop < 2))
  expect_length(attr(regen, "simpexp")$censoring, 2L)
  expect_true(any(grepl("given times, rate 0.1", capture.output(print(summary(twice))),
    fixed = TRUE)))
})

test_that("a kept censoring time is the earliest of several steps", {
  set.seed(63)
  orig <- sim_pexp(~ log(0.01), data.frame(id = 1:50), cut = seq(0, 10, by = 0.5))
  kept <- add_censoring(orig, times = rep(2, 50), keep_censoring_time = TRUE)
  expect_true(all(add_censoring(kept, times = rep(5, 50))$censoring_time == 2))
  expect_true(all(add_censoring(kept, times = rep(1, 50))$censoring_time == 1))
})

test_that("given censoring times stay with their subjects", {
  set.seed(62)
  # half of the subjects enter late, so the first step drops some of them, and
  # other ones when it is drawn again
  orig <- sim_pexp(~ log(0.01), data.frame(id = 1:40, t_entry = rep(c(0, 4), 20)),
    cut = seq(0, 10, by = 0.5))
  times <- setNames(seq(5, 9, length.out = 40), 1:40)
  first <- add_censoring(orig, rate = 0.1)
  expect_lt(length(unique(first$id)), 40L)
  cens  <- add_censoring(first, times = rev(times), keep_censoring_time = TRUE)
  for (d in simulate(cens, nsim = 5, seed = 1)) {
    expect_equal(d$censoring_time, unname(times[as.character(d$id)]))
  }

  # without names, a subject that was dropped has no time on record
  by_position <- add_censoring(first, times = rep(7, length(unique(first$id))))
  expect_error(simulate(by_position, nsim = 20, seed = 1), "named by every")
})

test_that("censoring times from a function are drawn again", {
  set.seed(61)
  orig <- sim_pexp(~ log(0.01), data.frame(id = 1:200), cut = seq(0, 10, by = 0.5))
  cens <- add_censoring(orig, times = function(n) runif(n, 2, 8),
    keep_censoring_time = TRUE)
  regen <- sim_pexp(cens)
  expect_false(isTRUE(all.equal(regen$censoring_time, cens$censoring_time)))
  expect_true(all(regen$censoring_time >= 2 & regen$censoring_time <= 8))
  expect_true(is.function(attr(regen, "simpexp")$censoring[[1L]]$times))
  expect_error(add_censoring(orig, times = function(n) NULL), "times")
  # so new data may have a different number of subjects
  expect_equal(nrow(sim_pexp(cens, data = data.frame(id = 1:10))), 10L)
})

test_that("objects with a single recorded censoring step are simulated again", {
  set.seed(64)
  orig <- sim_pexp(~ log(0.1), data.frame(id = 1:200), cut = seq(0, 10, by = 0.5))
  old  <- add_censoring(orig, times = rep(2, 200))
  spec <- attr(old, "simpexp")
  spec$censoring <- spec$censoring[[1L]]
  spec$censoring$times <- unname(spec$censoring$times)
  attr(old, "simpexp") <- spec
  regen <- sim_pexp(old)
  expect_true(all(regen$tstop <= 2))
  expect_length(attr(regen, "simpexp")$censoring, 1L)
})

test_that("simulate honours nsim and seed", {
  set.seed(59)
  orig <- sim_pexp(~ log(0.2) - 0.3 * x, data.frame(x = rnorm(150)),
    cut = seq(0, 10, by = 0.5))

  reps <- simulate(orig, nsim = 3, seed = 42)
  expect_type(reps, "list")
  expect_length(reps, 3L)
  expect_false(identical(reps[[1L]]$tstop, reps[[2L]]$tstop))
  expect_equal(as.integer(attr(reps, "seed")), 42L)

  one <- simulate(orig, nsim = 1, seed = 42)
  expect_s3_class(one, "sim_df")
  expect_equal(one$tstop, reps[[1L]]$tstop)

  # the RNG state is restored after a seeded call
  set.seed(99)
  before <- .Random.seed
  invisible(simulate(orig, nsim = 1, seed = 5))
  expect_identical(before, .Random.seed)

  # overrides reach the regenerator
  expect_equal(max(simulate(orig, cut = seq(0, 2, by = 0.5))$tstop), 2)
})
