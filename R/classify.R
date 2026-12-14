# What a hazard formula depends on, read off its right-hand side.
#
# This is the only thing about a specification that can be determined
# mechanically: `all.vars()` on the right-hand side, matched against the three
# name sets the simulator knows about. It is used for two statements, the
# Markov/semi-Markov/non-Markov classification of the event transitions and the
# four-way dependence split reported per transition, so that both rest on the
# same reading of the same formulas.

# Time scales the simulator provides. `t` is an alias of `tend`, and `interval`
# is the index of the interval `tend` falls in, so all of these except
# `t_entry` and `t_sojourn` measure time since the origin of the process.
time_scale_vars <- function() {
  c("tstart", "tend", "t", "t_entry", "t_sojourn", "interval")
}

# History features for a given set of states, named as `history_features()`
# names them.
history_vars <- function(states) {
  nm <- make.names(states)
  c("n_transitions", paste0("n_visits_", nm), paste0("t_total_", nm))
}

# Classify one hazard formula.
#
# `other` holds the names that are none of the above: objects looked up in the
# formula's environment, such as the `rates` of `~ log(rates[interval])`. They
# are reported rather than ignored, because the simulator cannot tell what they
# vary with.
classify_hazard <- function(formula, covariates = character(), states = character(),
                            cumulative = list()) {
  # Only the linear-predictor part is read by name. The cumulative part is a
  # sum of `fcumu()` calls whose arguments are column names and functions, not
  # terms of the predictor, so reading it with all.vars() would report the
  # exposure columns and the user's `f_xyz` as unresolved names. It is reported
  # from the parsed terms instead, which is also what keeps a hazard that
  # consists of nothing but a cumulative effect from being called "nothing".
  vars <- all.vars(split_hazard_formula(formula)$lp)
  ts   <- intersect(vars, time_scale_vars())
  hist <- intersect(vars, history_vars(states))
  covs <- intersect(vars, covariates)
  other <- setdiff(vars, c(ts, hist, covs))

  # Which clock the hazard runs on. Looking back past the current state --
  # through a history feature or through the time the state was entered -- is
  # what makes a process non-Markov; `t_sojourn` resets the clock on entry and
  # makes it semi-Markov; everything else measures time since the origin.
  # A cumulative effect does not enter here. An exposure profile is a covariate
  # that happens to be a function of time, fixed before follow-up begins and
  # the same whatever the process does, so a hazard carrying one still depends
  # on nothing but the current time and the subject's covariates.
  clock <- if (length(hist) || "t_entry" %in% ts) {
    "non-Markov"
  } else if ("t_sojourn" %in% ts) {
    "semi-Markov"
  } else {
    "Markov"
  }

  # Headline dependence, most specific first: a cumulative effect depends on
  # time and on an exposure at once and is the least guessable of the four, and
  # a hazard that looks at the history also looks at time, so "history" is the
  # more informative of those two. When the current state was entered is part of
  # the history, so `t_entry` and `t_sojourn` count as such: unlike `t`, they
  # differ between subjects.
  exposures <- vapply(cumulative, function(z) z$vars[2L], character(1),
    USE.NAMES = FALSE)
  dependence <- if (length(cumulative)) {
    "cumulative"
  } else if (length(hist) || any(c("t_entry", "t_sojourn") %in% ts)) {
    "history"
  } else if (length(covs)) {
    "covariates"
  } else if (length(ts)) {
    "time"
  } else {
    "nothing"
  }

  list(vars = vars, time = ts, history = hist, covariates = covs,
    other = other, cumulative = exposures, clock = clock,
    dependence = dependence)
}

# The clock of a whole process: the strongest claim any of its hazards forces.
process_clock <- function(classified) {
  clocks <- vapply(classified, `[[`, character(1), "clock")
  if ("non-Markov" %in% clocks) {
    "non-Markov"
  } else if ("semi-Markov" %in% clocks) {
    "semi-Markov"
  } else {
    "Markov"
  }
}

# Classify every transition of a specification.
classify_spec <- function(spec) {
  covariates <- spec$covariates
  states     <- vapply(spec$transitions, `[[`, character(1), "to")
  states     <- unique(c(vapply(spec$transitions, `[[`, character(1), "from"), states))
  out <- lapply(spec$transitions, function(tr) {
    c(list(from = tr$from, to = tr$to),
      classify_hazard(tr$formula, covariates, states, tr$cumulative))
  })
  names(out) <- vapply(spec$transitions, function(tr) paste0(tr$from, "->", tr$to),
    character(1))
  out
}
