#' Specify one transition of an event-history process
#'
#' A transition is the triple (origin state, target state, log-hazard). The
#' log-hazard is given as a one-sided formula whose right-hand side is evaluated
#' on the interval-expanded data, so it may use covariates of `data` as well as
#' the time scales and history features that the simulator provides (see
#' [time_scales]).
#'
#' A hazard may also carry a cumulative effect of a time-dependent covariate,
#' given after a `|` in the formula; see [fcumu()] and `vignette("cumulative-effects")`.
#' Because the effect belongs to the transition rather than to the process, the
#' transitions of a multi-state model may carry different exposures, different
#' lag-lead windows, or none at all.
#'
#' @param from Origin state, a single string or number.
#' @param to Target state, a single string or number.
#' @param formula One-sided formula for the log-hazard of this transition, e.g.
#'   `~ log(0.1) + 0.3 * x + 0.05 * t_sojourn`. A cumulative effect is added
#'   after a `|`, e.g.
#'   `~ log(0.1) + 0.3 * x | fcumu(t, tz, z.tz, f_xyz = f, ll_fun = ll)`.
#'
#' @return An object of class `pexp_transition`.
#' @seealso [sim_pexp_msm()], [time_scales], [fcumu()]
#' @examples
#' transition(0, 1, ~ log(0.5) + 0.2 * x)
#'
#' # with a cumulative effect of an exposure
#' ll <- function(t, tz) t >= tz
#' f <- function(t, tz, z) z * exp(-(t - tz))
#' transition(0, 1, ~ log(0.5) | fcumu(t, tz, z.tz, f_xyz = f, ll_fun = ll))
#' @export
transition <- function(from, to, formula) {
  assert_scalar(from)
  assert_scalar(to)
  assert_formula(formula)
  if (length(formula) != 2L) {
    stop("`formula` must be one-sided, e.g. ~ log(0.1) + 0.3 * x.", call. = FALSE)
  }
  from <- as.character(from)
  to   <- as.character(to)
  if (identical(from, to)) {
    stop("A transition must change the state: `from` and `to` are both '", from, "'.",
      call. = FALSE)
  }
  parts <- split_hazard_formula(formula)
  cumu  <- parse_cumulative(parts$cumu, environment(formula))
  structure(list(from = from, to = to, formula = formula, lp = parts$lp,
    cumulative = cumu), class = "pexp_transition")
}

#' @export
format.pexp_transition <- function(x, ...) {
  out <- paste0(x$from, " -> ", x$to, ": ", deparse1(x$lp))
  if (length(x$cumulative)) {
    out <- paste0(out, " | ",
      paste(vapply(x$cumulative, format, character(1)), collapse = " + "))
  }
  out
}

#' @export
print.pexp_transition <- function(x, ...) {
  cat("<pexp_transition> ", format(x), "\n", sep = "")
  invisible(x)
}

# Bring the different ways of specifying a process into one internal form: a
# list of pexp_transition objects. Accepts a single formula (single event), a
# list of formulas (competing risks, names become target states) and a list of
# transitions (multi state).
as_transitions <- function(x, origin = "0") {
  if (inherits(x, "formula")) {
    return(list(transition(origin, "1", x)))
  }
  if (inherits(x, "pexp_transition")) {
    return(list(x))
  }
  assert_list(x, min.len = 1L, .var.name = "transitions")
  if (all(vapply(x, inherits, logical(1), "pexp_transition"))) {
    return(x)
  }
  if (all(vapply(x, inherits, logical(1), "formula"))) {
    targets <- names(x)
    if (is.null(targets) || any(!nzchar(targets))) {
      targets <- as.character(seq_along(x))
    }
    return(Map(transition, from = origin, to = targets, formula = x))
  }
  # list(list(from =, to =, formula =), ...), as used in some simulation scripts
  lapply(x, function(tr) {
    if (inherits(tr, "pexp_transition")) return(tr)
    assert_list(tr, min.len = 3L)
    from <- if (!is.null(tr$from)) tr$from else tr[[1L]]
    to   <- if (!is.null(tr$to)) tr$to else tr[[2L]]
    form <- if (!is.null(tr$formula)) tr$formula else tr[[3L]]
    transition(from, to, form)
  })
}

# States that can be left, states that cannot, and the transitions by origin.
transition_structure <- function(trans) {
  from <- vapply(trans, `[[`, character(1), "from")
  to   <- vapply(trans, `[[`, character(1), "to")
  dup  <- duplicated(paste0(from, "->", to))
  if (any(dup)) {
    stop("Duplicated transition(s): ",
      paste(unique(paste0(from, "->", to)[dup]), collapse = ", "), ".", call. = FALSE)
  }
  states <- unique(c(from, to))
  list(
    from = from,
    to = to,
    states = states,
    transient = unique(from),
    absorbing = setdiff(states, unique(from)),
    by_origin = split(seq_along(trans), factor(from, levels = unique(from)))
  )
}

# Reject state names that no transition mentions. A typo here would otherwise be
# silent: the name simply never matches a state, so the argument has no effect.
check_states <- function(x, states, what) {
  unknown <- setdiff(x, states)
  if (length(unknown)) {
    stop("`", what, "` names state(s) that no transition mentions: ",
      paste(unknown, collapse = ", "), ".\nKnown states: ",
      paste(states, collapse = ", "), ".", call. = FALSE)
  }
  invisible(x)
}
