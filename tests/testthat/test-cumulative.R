ll_past <- function(t, tz) t >= tz
f_decay <- function(t, tz, z) 0.2 * z * exp(-(t - tz) / 2)

exposed <- function(n = 200, seed = 1) {
  set.seed(seed)
  add_tdc(data.frame(id = seq_len(n), x = rnorm(n)), tz = 0:10,
    rng_fun = function(nz) rnorm(nz))
}

test_that("a hazard formula splits on its top-level bar only", {
  plain <- split_hazard_formula(~ log(0.1) + 0.3 * x)
  expect_null(plain$cumu)
  expect_equal(deparse1(plain$lp), "log(0.1) + 0.3 * x")

  two <- split_hazard_formula(~ log(0.1) | fcumu(t, tz, z.tz))
  expect_equal(deparse1(two$lp), "log(0.1)")
  expect_equal(deparse1(two$cumu), "fcumu(t, tz, z.tz)")

  # a logical `|` has to be parenthesised to be used in arithmetic, and then it
  # is not the top-level operator, so it must not be mistaken for a separator
  guarded <- split_hazard_formula(~ log(0.1) + 0.5 * (x > 1 | x < -1))
  expect_null(guarded$cumu)
})

test_that("fcumu() names the exposure and rejects a malformed term", {
  tm <- fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past)
  expect_s3_class(tm, "pexp_cumu")
  expect_equal(tm$vars, c("tz", "z.tz"))
  expect_equal(format(tm), "fcumu(t, tz, z.tz)")

  expect_error(fcumu(t, tz, f_xyz = f_decay, ll_fun = ll_past),
    "needs the exposure time and the exposure value", fixed = TRUE)
  expect_error(
    transition(0, 1, ~ log(0.1) | s(t)),
    "must be a sum of `fcumu()` terms", fixed = TRUE)
})

test_that("a transition keeps its cumulative terms and formats them", {
  tr <- transition("healthy", "ill",
    ~ log(0.2) + 0.3 * x | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past))
  expect_length(tr$cumulative, 1L)
  expect_equal(format(tr),
    "healthy -> ill: log(0.2) + 0.3 * x | fcumu(t, tz, z.tz)")

  plain <- transition("ill", "dead", ~ log(0.1))
  expect_length(plain$cumulative, 0L)
  expect_equal(format(plain), "ill -> dead: log(0.1)")
})

test_that("add_tdc() builds one profile per subject", {
  df <- add_tdc(data.frame(id = 1:3), tz = 0:4, rng_fun = function(nz) seq_len(nz))
  expect_true(is.list(df$tz) && is.list(df$z.tz))
  expect_equal(length(df$tz), 3L)
  expect_equal(df$tz[[2L]], as.numeric(0:4))
  expect_equal(df$z.tz[[3L]], as.numeric(1:5))

  expect_error(add_tdc(data.frame(id = 1:2), tz = 0:4,
    rng_fun = function(nz) 1), "returned 1 value", fixed = TRUE)
})

test_that("the lag-lead window is applied at the interval's end", {
  # A term that fires only while t is in (4, 5] elevates the hazard in exactly
  # the interval whose END is 5. Evaluating the window at the interval's start
  # instead -- as pammtools does -- would move the elevation to the next
  # interval, so this pins the convention to one interval rather than
  # describing it.
  set.seed(42)
  cut <- 0:20
  n   <- 20000
  df  <- data.frame(id = seq_len(n))
  df$tz   <- rep(list(0), n)   # one exposure at time 0, so delta = 1
  df$z.tz <- rep(list(1), n)
  bump <- function(t, tz, z) ifelse(t > 4 & t <= 5, log(6), 0)

  sim <- sim_pexp(~ log(0.05) | fcumu(t, tz, z.tz, f_xyz = bump, ll_fun = ll_past),
    df, cut)

  lower <- cut[-length(cut)]
  upper <- cut[-1L]
  rate <- vapply(seq_along(lower), function(j) {
    expo <- sum(pmax(0, pmin(sim$tstop, upper[j]) - pmax(sim$tstart, lower[j])))
    ev   <- sum(sim$status == 1L & sim$tstop > lower[j] & sim$tstop <= upper[j])
    ev / expo
  }, numeric(1))

  expect_equal(upper[which.max(rate)], 5)
  truth <- ifelse(upper == 5, 0.05 * 6, 0.05)
  expect_equal(rate, truth, tolerance = 0.12)
})

test_that("cumu_matrix() weights the sum by the exposure spacings", {
  # With f_xyz == 1 and a window of everything in the past, the contribution is
  # the sum of the spacings, i.e. the length of the window; the first exposure
  # time is given the mean spacing because it has no predecessor.
  df <- data.frame(id = 1L)
  df$tz   <- list(c(0, 2, 4, 6))
  df$z.tz <- list(rep(1, 4))
  one <- fcumu(t, tz, z.tz, f_xyz = function(t, tz, z) rep(1, length(tz)),
    ll_fun = ll_past)
  m <- cumu_matrix(one, df, cut = 0:8)
  # at t = 1 only tz = 0 is in the window (weight = mean spacing = 2); at t = 3
  # also tz = 2 (weight 2), and so on
  expect_equal(as.vector(m)[1:4], c(2, 4, 4, 6))

  # a single exposure time has no spacing to measure, so it weighs 1
  df1 <- data.frame(id = 1L)
  df1$tz <- list(0); df1$z.tz <- list(3)
  m1 <- cumu_matrix(fcumu(t, tz, z.tz,
    f_xyz = function(t, tz, z) z, ll_fun = ll_past), df1, cut = 0:3)
  expect_equal(as.vector(m1), c(3, 3, 3))
})

test_that("several cumulative terms compose", {
  df <- data.frame(id = 1L)
  df$tz1 <- list(c(0, 1)); df$z.tz1 <- list(c(1, 1))
  df$tz2 <- list(c(0, 1)); df$z.tz2 <- list(c(1, 1))
  f1 <- function(t, tz, z) rep(1, length(tz))
  f2 <- function(t, tz, z) rep(10, length(tz))
  both <- transition(0, 1, ~ log(0.1) |
      fcumu(t, tz1, z.tz1, f_xyz = f1, ll_fun = ll_past) +
      fcumu(t, tz2, z.tz2, f_xyz = f2, ll_fun = ll_past))
  expect_length(both$cumulative, 2L)
  m <- cumu_matrices(list(both), df, cut = 0:3)[[1L]]
  only1 <- cumu_matrix(both$cumulative[[1L]], df, cut = 0:3)
  only2 <- cumu_matrix(both$cumulative[[2L]], df, cut = 0:3)
  expect_equal(m, only1 + only2)
})

test_that("a missing or malformed exposure column is reported", {
  df <- data.frame(id = 1:5, x = rnorm(5))
  expect_error(
    sim_pexp(~ log(0.1) | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past),
      df, cut = 0:5),
    "has no column `tz`", fixed = TRUE)

  df2 <- df
  df2$tz <- 0          # atomic, not a profile
  df2$z.tz <- 1
  expect_error(
    sim_pexp(~ log(0.1) | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past),
      df2, cut = 0:5),
    "must be list columns", fixed = TRUE)

  df3 <- data.frame(id = 1L)
  df3$tz <- list(c(0, 1)); df3$z.tz <- list(1)
  expect_error(
    sim_pexp(~ log(0.1) | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past),
      df3, cut = 0:5),
    "2 exposure time(s) but 1 exposure value(s)", fixed = TRUE)
})

test_that("exposure profiles stay out of the simulated columns", {
  sim <- sim_pexp(
    ~ log(0.2) + 0.3 * x | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past),
    exposed(), cut = seq(0, 10, by = 0.5))

  # a list column would make every episode carry a whole profile, and could not
  # be used in the linear predictor anyway
  expect_false(any(c("tz", "z.tz") %in% names(sim)))
  expect_true(all(vapply(sim, is.atomic, logical(1))))
  spec <- attr(sim, "simpexp")
  expect_equal(spec$exposures, c("tz", "z.tz"))
  expect_equal(spec$covariates, "x")
  expect_true(is.list(spec$data$z.tz))
})

test_that("a cumulative effect works for all three outcome types", {
  df  <- exposed(seed = 3)
  cut <- seq(0, 10, by = 0.5)
  cumu <- ~ log(0.15) | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past)

  single <- sim_pexp(cumu, df, cut)
  expect_s3_class(single, "sim_df")
  expect_equal(nrow(single), nrow(df))

  cr <- sim_pexp_cr(list(relapse = cumu, death = ~ log(0.05) + 0.2 * x),
    df, cut, censoring_states = "death")
  expect_setequal(setdiff(as.character(unique(cr$to)), NA),
    c("relapse", "death"))
  expect_true(all(cr$status[!is.na(cr$to) & cr$to == "death"] == 0L))

  msm <- sim_pexp_msm(list(
    transition("healthy", "ill", ~ log(0.3) |
        fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past)),
    transition("ill", "healthy", ~ log(0.4)),
    transition("ill", "dead", ~ log(0.2) + 0.1 * t_sojourn)),
    df, cut)
  expect_gt(sum(msm$to == "dead", na.rm = TRUE), 0L)
  expect_gt(max(msm$episode), 2L)        # states recur, so the effect is
                                         # looked up in more than one round
  expect_equal(summary(msm)$clock, "semi-Markov")
})

test_that("the cumulative contribution does not depend on the episode", {
  # The effect is a function of absolute process time and of the subject's
  # exposure, so a subject re-entering a state must see the same contribution
  # in the same interval. That is what makes precomputing it correct.
  df <- data.frame(id = 1:2)
  df$tz   <- rep(list(c(0, 5)), 2)
  df$z.tz <- rep(list(c(1, 2)), 2)
  tm <- fcumu(t, tz, z.tz, f_xyz = function(t, tz, z) z / (1 + t - tz),
    ll_fun = ll_past)
  m <- cumu_matrix(tm, df, cut = 0:10)
  expect_equal(m[1L, ], m[2L, ])        # same profile, same contribution
  expect_equal(dim(m), c(2L, 10L))
})

test_that("regeneration carries the exposures and the effect", {
  df  <- exposed(n = 150, seed = 7)
  sim <- sim_pexp(
    ~ log(0.2) | fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past),
    df, cut = seq(0, 10, by = 0.5))

  set.seed(4); a <- sim_pexp(sim)
  set.seed(4); b <- sim_pexp(sim)
  expect_identical(a, b)
  expect_false(identical(a$tstop, sim$tstop))

  nd <- add_tdc(data.frame(id = 1:40, x = 0), tz = 0:10,
    rng_fun = function(nz) rnorm(nz))
  expect_equal(nrow(sim_pexp(sim, data = nd)), 40L)

  expect_error(sim_pexp(sim, data = data.frame(id = 1:5, x = 0)),
    "missing the exposure column(s) a cumulative effect needs: tz, z.tz",
    fixed = TRUE)

  reps <- simulate(sim, nsim = 2, seed = 11)
  expect_length(reps, 2L)
})

test_that("summary() names the exposure and print() still works", {
  sim <- sim_pexp_msm(list(
    transition("healthy", "ill", ~ log(0.2) + 0.3 * x |
        fcumu(t, tz, z.tz, f_xyz = f_decay, ll_fun = ll_past)),
    transition("ill", "dead", ~ log(0.15))),
    exposed(n = 150, seed = 2), cut = seq(0, 10, by = 0.5))

  s <- summary(sim)
  expect_equal(s$classification[["healthy->ill"]]$dependence, "cumulative")
  expect_equal(s$classification[["healthy->ill"]]$cumulative, "z.tz")
  expect_equal(s$classification[["ill->dead"]]$dependence, "nothing")
  # the exposure is not silently reported as an unresolved name
  expect_false("z.tz" %in% s$classification[["healthy->ill"]]$other)
  expect_false("f_decay" %in% s$classification[["healthy->ill"]]$other)

  txt <- capture.output(print(s))
  expect_true(any(grepl("cumulative effect of z.tz", txt, fixed = TRUE)))
  expect_true(any(grepl("Markov", txt)))

  out <- capture.output(print(sim))
  expect_match(out[1L], "^# A sim_df: ")
  expect_lt(length(out), 20L)
})
