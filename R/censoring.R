#' Censor simulated event histories
#'
#' The simulation itself censors administratively at the end of the time grid.
#' `add_censoring()` adds censoring that happens earlier: it cuts every
#' trajectory at its censoring time, shortens the episode that contains it and
#' drops everything after it.
#'
#' Censoring that depends on covariates or on the state of the process does not
#' need this function, and cannot be produced by it: the censoring time has to
#' be drawn in competition with the event rather than from a distribution that
#' knows nothing about the subject. Give it its own hazard instead -- for a
#' single event a second cause in [sim_pexp_cr()], for a multi-state process a
#' further transition -- and name it in `censoring_states`, so that entering it
#' is reported as censoring rather than as an event. That is the natural way to
#' express dependent censoring -- \emph{dependent} in the sense of covariates,
#' not of the unobserved future.
#'
#' @param data Simulated event histories, as returned by [sim_pexp()],
#'   [sim_pexp_cr()] or [sim_pexp_msm()].
#' @param times Either a numeric vector of censoring times, named by `id` or in
#'   the order of the subjects in `data`, or a function of the number of subjects
#'   returning such a vector. Defaults to exponential censoring times, see
#'   `rate`. When the result is simulated from again, a function is called
#'   again, whereas the times in a vector are reused for the same `id`s.
#' @param rate Rate of the exponential censoring distribution, used when
#'   `times` is not given.
#' @param keep_censoring_time Append the censoring time of each subject as the
#'   column `censoring_time`.
#'
#' @return `data` with trajectories cut at the censoring times. Episodes that
#'   contain the censoring time get `status = 0`, `to = NA` and `tstop` equal to
#'   the censoring time; later episodes are removed. Subjects censored before
#'   their first episode begins drop out entirely.
#'
#' @examples
#' df  <- data.frame(x = rnorm(100))
#' sim <- sim_pexp(~ log(0.2) + 0.3 * x, df, cut = seq(0, 10, by = 0.1))
#' add_censoring(sim, rate = 0.1) |> head()
#'
#' # fixed end of follow-up per subject, e.g. staggered study entry
#' add_censoring(sim, times = runif(100, 2, 10)) |> head()
#' @export
add_censoring <- function(data, times = NULL, rate = 0.1,
                          keep_censoring_time = FALSE) {
  assert_data_frame(data, min.rows = 1L)
  ids <- unique(data$id)
  generator <- if (is.function(times)) times else NULL
  drawn <- is.null(times)
  if (!is.null(generator)) times <- generator(length(ids))
  if (drawn) {
    assert_number(rate, lower = 0)
    times <- rexp(length(ids), rate)
  }
  named <- !is.null(names(times))
  assert_numeric(times, len = if (named) NULL else length(ids), any.missing = FALSE,
    lower = 0)
  # Given times are recorded by `id`: when simulating again, an earlier censoring
  # step may leave other subjects, and matching by position would mix them up.
  given <- if (named) times else stats::setNames(times, ids)
  if (named) {
    times <- times[match(as.character(ids), names(times))]
    if (anyNA(times)) stop("`times` must be named by every `id` in `data`.", call. = FALSE)
  }
  cens <- times[match(data$id, ids)]

  keep <- data$tstart < cens
  out  <- data[keep, , drop = FALSE]
  cens <- cens[keep]
  censored <- out$tstop > cens
  out$tstop[censored]  <- cens[censored]
  out$status[censored] <- 0L
  out$to[censored]     <- NA
  out$transition[censored] <- NA
  if ("censoring_time" %in% names(out)) {
    # kept in an earlier step: the earlier of the two times applies
    out$censoring_time <- pmin(out$censoring_time, cens)
  } else if (keep_censoring_time) {
    out$censoring_time <- cens
  }
  rownames(out) <- NULL
  # Record the step, so that summary() can report it and regeneration from the
  # object is not silently a regeneration of the uncensored process. Steps are
  # appended, because censoring can be added more than once, and a function is
  # recorded as such, so that regeneration draws new times from it.
  if (!is.null(attr(out, "simpexp"))) {
    step <- list(
      rate = if (drawn) rate else NULL,
      times = if (drawn) NULL else if (is.null(generator)) given else generator,
      keep_censoring_time = keep_censoring_time)
    attr(out, "simpexp")$censoring <- c(attr(out, "simpexp")$censoring, list(step))
  }
  out
}
