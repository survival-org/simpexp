# ---- regeneration from a simulated object ----------------------------------

# The arguments the caller actually wrote, evaluated in the caller's frame.
# `match.call()` fills in the names of positional arguments, so this returns a
# named list of exactly the overrides that were supplied; `first` is the formal
# that holds the object itself and is dropped.
caller_args <- function(call, env, first) {
  a <- as.list(call)[-1L]
  a <- a[setdiff(names(a), c("", first))]
  lapply(a, eval, envir = env)
}

# Check new `data` against a stored specification, in addition to the checks
# `sim_event_history()` makes on any input: the covariates the hazards were
# written in terms of have to be there, or the formulas fail later with
# "object not found".
check_regen_data <- function(data, spec) {
  assert_data_frame(data, min.rows = 1L)
  used <- unique(unlist(lapply(classify_spec(spec), `[[`, "covariates")))
  missing <- setdiff(used, names(data))
  if (length(missing)) {
    stop("`data` is missing covariate(s) the hazards use: ",
      paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  # New subjects need their own exposure profiles: a cumulative effect is a
  # function of the subject's exposure, and there is nothing in the stored
  # specification that could invent one for a subject it has never seen. The
  # columns are required rather than guessed at; see `?add_tdc`.
  cumu_vars <- unique(unlist(lapply(spec$transitions, function(tr)
    unlist(lapply(tr$cumulative, `[[`, "vars"), use.names = FALSE))))
  missing_z <- setdiff(cumu_vars, names(data))
  if (length(missing_z)) {
    stop("`data` is missing the exposure column(s) a cumulative effect needs: ",
      paste(missing_z, collapse = ", "), ".\nAdd them with `add_tdc()` before ",
      "simulating from new subjects.", call. = FALSE)
  }
  invisible(data)
}

# Draw a new realisation from the specification stored in `object`.
regenerate_sim <- function(object, overrides = list()) {
  spec <- attr(object, "simpexp")
  if (is.null(spec)) {
    stop("This object has lost its `\"simpexp\"` attribute, so there is no ",
      "specification to simulate from; see `?sim_df`.", call. = FALSE)
  }
  args <- list(
    trans            = spec$transitions,
    data             = spec$data,
    cut              = spec$cut,
    origin           = spec$origin,
    terminal_states  = spec$terminal_states,
    censoring_states = spec$censoring_states,
    max_transitions  = spec$max_transitions,
    keep_history     = spec$keep_history)
  unknown <- setdiff(names(overrides), setdiff(names(args), "trans"))
  if (length(unknown)) {
    stop("Cannot override `", paste(unknown, collapse = "`, `"),
      "` when simulating from an existing object. Overridable: ",
      paste0("`", setdiff(names(args), "trans"), "`", collapse = ", "),
      ".", call. = FALSE)
  }
  if (!is.null(overrides$data)) check_regen_data(overrides$data, spec)
  args[names(overrides)] <- overrides

  out <- do.call(sim_event_history, args)
  # The object stands for the whole pipeline that produced it, so censoring
  # added after the fact is added again, step by step: with a rate or a function
  # it is redrawn, with given times it is reapplied by `id`, which only fits data
  # with the same subjects.
  # Objects censored before steps were recorded as a list hold a single step
  # with named fields; treat it as a list of one.
  steps <- spec$censoring
  if (!is.null(names(steps))) steps <- list(steps)
  for (cens in steps) {
    out <- if (is.null(cens$times)) {
      add_censoring(out, rate = cens$rate,
        keep_censoring_time = cens$keep_censoring_time)
    } else {
      add_censoring(out, times = cens$times,
        keep_censoring_time = cens$keep_censoring_time)
    }
  }
  out
}

#' Simulate again from a simulated object
#'
#' Draws new realisations from the specification stored in a `sim_df`, as
#' [sim_pexp()] does when it is given such an object, with `nsim` and `seed` as
#' in [stats::simulate()].
#'
#' @param object A `sim_df`, see [sim_df].
#' @param nsim Number of realisations to draw. With `nsim = 1` the realisation
#'   itself is returned, otherwise a list of them.
#' @param seed Passed to [set.seed()] before drawing; the previous RNG state is
#'   restored afterwards. The seed used is attached as the attribute `"seed"`.
#' @param ... Arguments of the stored specification to override, as for
#'   [sim_pexp()].
#'
#' @return A `sim_df`, or a list of them when `nsim > 1`.
#' @seealso [sim_df], [sim_pexp()]
#' @examples
#' sim <- sim_pexp(~ log(0.2) + 0.3 * x, data.frame(x = rnorm(100)),
#'   cut = seq(0, 10, by = 0.5))
#' reps <- simulate(sim, nsim = 3, seed = 1)
#' vapply(reps, function(d) mean(d$status), numeric(1))
#' @export
simulate.sim_df <- function(object, nsim = 1, seed = NULL, ...) {
  assert_int(nsim, lower = 1L)
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) runif(1L)
  if (is.null(seed)) {
    state <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    state <- structure(seed, kind = as.list(RNGkind()))
  }
  overrides <- list(...)
  out <- lapply(seq_len(nsim), function(i) regenerate_sim(object, overrides))
  if (nsim == 1L) out <- out[[1L]]
  attr(out, "seed") <- state
  out
}
