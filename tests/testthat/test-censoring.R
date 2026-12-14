test_that("censoring cuts trajectories and marks the episode", {
  set.seed(21)
  sim  <- sim_pexp(~ log(0.2), data.frame(id = 1:2000), cut = seq(0, 20, by = 0.1))
  cens <- add_censoring(sim, rate = 0.2, keep_censoring_time = TRUE)

  expect_true(all(cens$tstop <= cens$censoring_time + 1e-9))
  expect_true(all(is.na(cens$to[cens$status == 0])))
  expect_lt(mean(cens$status), mean(sim$status))
  expect_equal(length(unique(cens$id)), length(unique(sim$id)))
})

test_that("censoring with given times is exact", {
  set.seed(22)
  sim  <- sim_pexp(~ log(0.3), data.frame(id = 1:500), cut = seq(0, 20, by = 0.1))
  cens <- add_censoring(sim, times = rep(1, 500))
  expect_true(all(cens$tstop <= 1 + 1e-9))
  expect_true(all(cens$status[cens$tstop == 1] == 0))
})

test_that("censoring removes episodes that start after the censoring time", {
  set.seed(23)
  sim <- sim_pexp_msm(
    list(transition("a", "b", ~ log(1)), transition("b", "a", ~ log(1)),
         transition("b", "c", ~ log(0.1))),
    data.frame(id = 1:300), cut = seq(0, 10, by = 0.05))
  cens <- add_censoring(sim, times = rep(2, 300))
  expect_true(all(cens$tstart < 2))
  expect_lt(nrow(cens), nrow(sim))
  expect_equal(length(unique(cens$id)), 300)
})

test_that("censoring can also be specified as a competing transition", {
  set.seed(24)
  n <- 20000
  sim <- sim_pexp_msm(
    list(transition("0", "event", ~ log(0.3)),
         transition("0", "lost",  ~ log(0.1) + 0.5 * x)),
    data.frame(id = seq_len(n), x = rbinom(n, 1, 0.5)),
    cut = seq(0, 40, by = 1), censoring_states = "lost")
  # the censoring hazard depends on x, the event hazard does not
  expect_gt(mean(sim$to[sim$x == 1] == "lost", na.rm = TRUE),
            mean(sim$to[sim$x == 0] == "lost", na.rm = TRUE))
  # with constant hazards the share of events is h_event / (h_event + h_cens)
  for (xx in c(0, 1)) {
    ev <- sim[sim$x == xx & !is.na(sim$to), ]
    expect_equal(mean(ev$to == "event"), 0.3 / (0.3 + 0.1 * exp(0.5 * xx)),
      tolerance = 0.02)
  }
})

test_that("entering a censoring state gives status 0 but keeps `to`", {
  set.seed(25)
  n   <- 2000
  dat <- data.frame(id = seq_len(n), x = rnorm(n))
  grid <- seq(0, 10, by = 0.1)

  cr <- sim_pexp_cr(list(event = ~ log(0.15), lost = ~ log(0.10) + 0.8 * x),
    dat, cut = grid, censoring_states = "lost")
  expect_true(all(cr$status[!is.na(cr$to) & cr$to == "lost"] == 0L))
  expect_true(all(cr$status[!is.na(cr$to) & cr$to == "event"] == 1L))
  # `to` is kept, so status == 0 no longer implies a missing `to`
  expect_true(any(cr$status == 0L & !is.na(cr$to)))
  expect_true(all(cr$status[is.na(cr$to)] == 0L))

  msm <- sim_pexp_msm(
    list(transition("healthy", "ill",     ~ log(0.3)),
         transition("healthy", "dropout", ~ log(0.08) + 0.5 * x),
         transition("ill",     "dead",    ~ log(0.15)),
         transition("ill",     "dropout", ~ log(0.20) + 0.5 * x)),
    dat, cut = grid, censoring_states = "dropout")
  expect_true(all(msm$status[!is.na(msm$to) & msm$to == "dropout"] == 0L))
  # an ordinary terminal state is still an event
  expect_true(all(msm$status[!is.na(msm$to) & msm$to == "dead"] == 1L))
  expect_true(all(msm$status[!is.na(msm$to) & msm$to == "ill"] == 1L))
  # and the transition is still labelled
  expect_true(all(!is.na(msm$transition[!is.na(msm$to) & msm$to == "dropout"])))
})

test_that("a censoring state ends the trajectory", {
  set.seed(26)
  sim <- sim_pexp_msm(
    list(transition("a", "b",    ~ log(0.8)),
         transition("b", "a",    ~ log(0.8)),
         transition("a", "lost", ~ log(0.3)),
         transition("b", "c",    ~ log(0.2))),
    data.frame(id = 1:500), cut = seq(0, 20, by = 0.1),
    censoring_states = "lost")

  # no subject has an episode after the one entering `lost`
  by_id <- split(seq_len(nrow(sim)), sim$id)
  expect_true(all(vapply(by_id, function(i) {
    hit <- which(!is.na(sim$to[i]) & sim$to[i] == "lost")
    length(hit) == 0L || hit == length(i)
  }, logical(1))))
})

test_that("`censoring_states` changes the status and nothing else", {
  trans <- list(
    transition("healthy", "ill",     ~ log(0.3)),
    transition("healthy", "dropout", ~ log(0.08)),
    transition("ill",     "dead",    ~ log(0.15)),
    transition("ill",     "dropout", ~ log(0.20)))
  dat <- data.frame(id = 1:1000)

  set.seed(27)
  with_cs <- sim_pexp_msm(trans, dat, cut = seq(0, 10, by = 0.1),
    censoring_states = "dropout")
  set.seed(27)
  without  <- sim_pexp_msm(trans, dat, cut = seq(0, 10, by = 0.1))

  # declaring the state as censoring must not change which subjects stay at risk
  expect_identical(with_cs[setdiff(names(with_cs), "status")],
                   without[setdiff(names(without), "status")])
  expect_identical(which(with_cs$status != without$status),
                   which(!is.na(with_cs$to) & with_cs$to == "dropout"))
})

test_that("several censoring states stay distinguishable", {
  set.seed(28)
  sim <- sim_pexp_cr(
    list(event    = ~ log(0.2),
         withdrew = ~ log(0.1),
         lost     = ~ log(0.1)),
    data.frame(id = 1:3000), cut = seq(0, 10, by = 0.1),
    censoring_states = c("withdrew", "lost"))

  expect_true(all(sim$status[sim$to %in% c("withdrew", "lost")] == 0L))
  expect_gt(sum(sim$to == "withdrew", na.rm = TRUE), 0L)
  expect_gt(sum(sim$to == "lost", na.rm = TRUE), 0L)
  expect_true(all(sim$status[!is.na(sim$to) & sim$to == "event"] == 1L))
})

test_that("a state name that no transition mentions is rejected", {
  dat   <- data.frame(id = 1:50)
  cut   <- seq(0, 5, by = 0.5)
  trans <- list(
    transition("healthy", "ill",     ~ log(0.3)),
    transition("healthy", "dropout", ~ log(0.1)),
    transition("ill",     "dead",    ~ log(0.2)))

  # a typo used to be silent: the name matched no state, so the argument that
  # was meant to mark censoring simply did nothing
  expect_error(
    sim_pexp_msm(trans, dat, cut, censoring_states = "droput"),
    "`censoring_states` names state(s) that no transition mentions: droput",
    fixed = TRUE)
  expect_error(
    sim_pexp_msm(trans, dat, cut, terminal_states = "ded"),
    "`terminal_states` names state(s) that no transition mentions: ded",
    fixed = TRUE)
  expect_error(
    sim_pexp_cr(list(relapse = ~ log(0.1), cens = ~ log(0.05)), dat, cut,
      censoring_states = "censoring"),
    "Known states: 0, relapse, cens", fixed = TRUE)

  # the message lists what the caller could have meant
  expect_error(sim_pexp_msm(trans, dat, cut, censoring_states = "droput"),
    "Known states: healthy, ill, dropout, dead", fixed = TRUE)

  expect_silent(sim_pexp_msm(trans, dat, cut, censoring_states = "dropout"))
  expect_silent(sim_pexp_msm(trans, dat, cut, censoring_states = character()))
})
