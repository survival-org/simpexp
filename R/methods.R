#' Simulated event histories
#'
#' `sim_pexp()` and its variants return a data frame of class `sim_df` that
#' carries the specification it was simulated from in the attribute
#' `"simpexp"`. That makes the object self-describing: `summary()` reports what
#' the hazards depend on, and handing it back to [sim_pexp()] draws a new
#' realisation from the same data-generating process.
#'
#' The attribute holds the [transition()] objects with their formulas, the time
#' grid, the origin, the terminal and censoring states, `max_transitions`,
#' `keep_history`, the per-subject input `data`, the names of the covariates,
#' and -- after [add_censoring()] -- what was used to censor.
#'
#' @section Attribute survival:
#' Row subsetting (`x[i, ]`, `head()`) and `rbind()` keep the attribute, so an
#' object stays self-describing through the usual manipulations. Selecting
#' columns drops it, which includes `x[, j, drop = FALSE]` and `subset()`,
#' because those build a new frame from the columns they keep. The data are
#' unaffected; only `summary()` and regeneration stop working, and `print()`
#' falls back to printing a plain data frame.
#'
#' @section Formula environments:
#' The formulas are stored as they were written, environments included. That is
#' deliberate: `~ log(rates[interval])` finds `rates` in the environment the
#' formula was created in, and stripping the environments would break exactly
#' the hazards that idiom is for. The cost is that whatever else is reachable
#' from that environment stays alive as long as the simulated object does, so a
#' specification written inside a function that also holds a large object keeps
#' that object in memory.
#'
#' @param x,object A `sim_df`, as returned by [sim_pexp()], [sim_pexp_cr()] or
#'   [sim_pexp_msm()].
#' @param n Number of episodes to show.
#' @param ... Passed on to the underlying print methods.
#'
#' @return `print()` returns `x` invisibly. `summary()` returns an object of
#'   class `summary.sim_df` with components `subjects`, `episodes`, `states`,
#'   `cut`, `transitions` (realised counts), `outcomes` (events and censoring
#'   by source), `clock` and `classification`.
#'
#' @examples
#' sim <- sim_pexp_msm(
#'   list(
#'     transition("healthy", "ill",  ~ log(0.4) + 0.3 * x),
#'     transition("ill", "dead",     ~ log(0.1) + 0.2 * t_sojourn),
#'     transition("healthy", "lost", ~ log(0.05))),
#'   data.frame(x = rnorm(200)), cut = seq(0, 10, by = 0.5),
#'   censoring_states = "lost")
#' sim
#' summary(sim)
#' @name sim_df
NULL

#' @rdname sim_df
#' @export
print.sim_df <- function(x, n = 6L, ...) {
  spec <- attr(x, "simpexp")
  if (is.null(spec)) {
    print(as.data.frame(x), ...)
    return(invisible(x))
  }
  cut <- spec$cut
  # Dimensions of the object in hand, in the register of a dimension rather
  # than of a description: rows are episodes, so they need no label. The
  # subject count is deliberately not here -- it would be the count of the
  # printed rows, which after any subsetting is not the count anyone means. It
  # belongs in summary(), which is not applied to a subset.
  cat(sprintf("# A sim_df: %d \u00d7 %d\n", nrow(x), ncol(x)))
  # The specification is intrinsic structure: it stays true under subsetting,
  # so unlike the dimensions it is not recomputed from the rows in hand.
  cat(sprintf("# states: %s  |  transitions: %d  |  grid: [%s, %s], %d intervals\n",
    paste(levels(x$from), collapse = ", "), length(spec$transitions),
    format(cut[1L]), format(cut[length(cut)]), length(cut) - 1L))
  if (length(spec$censoring_states)) {
    cat(sprintf("# censoring states: %s\n",
      paste(spec$censoring_states, collapse = ", ")))
  }
  print(utils::head(as.data.frame(x), n), ...)
  if (nrow(x) > n) cat(sprintf("# %d more episodes\n", nrow(x) - n))
  invisible(x)
}

#' @rdname sim_df
#' @export
summary.sim_df <- function(object, ...) {
  spec <- attr(object, "simpexp")
  if (is.null(spec)) {
    stop("This object has lost its `\"simpexp\"` attribute, so there is no ",
      "specification to summarise; see `?sim_df`.", call. = FALSE)
  }
  cls <- classify_spec(spec)
  is_cens <- vapply(cls, function(z) z$to %in% spec$censoring_states, logical(1))

  realised <- table(object$transition)
  events   <- sum(object$status == 1L)
  by_state <- vapply(spec$censoring_states, function(st)
    sum(!is.na(object$to) & object$to == st), integer(1))
  names(by_state) <- spec$censoring_states
  horizon  <- sum(is.na(object$to) & object$tstop >= spec$cut[length(spec$cut)])
  added    <- if (is.null(spec$censoring)) 0L else
    sum(object$status == 0L) - sum(by_state) - horizon

  structure(list(
    subjects = length(unique(object$id)),
    episodes = nrow(object),
    states   = levels(object$from),
    cut      = spec$cut,
    transitions = realised,
    outcomes = list(events = events, horizon = horizon,
      censoring_states = by_state, add_censoring = max(added, 0L)),
    censoring = spec$censoring,
    clock = process_clock(cls[!is_cens]),
    classification = cls,
    is_censoring = is_cens),
    class = "summary.sim_df")
}

#' @rdname sim_df
#' @export
print.summary.sim_df <- function(x, ...) {
  cat(sprintf("Simulated event histories: %d subjects, %d episodes\n",
    x$subjects, x$episodes))
  cat(sprintf("States: %s\n", paste(x$states, collapse = ", ")))
  cat(sprintf("Time grid: [%s, %s] in %d intervals\n",
    format(x$cut[1L]), format(x$cut[length(x$cut)]), length(x$cut) - 1L))

  cat("\nRealised transitions\n")
  tb <- x$transitions
  for (i in seq_along(tb)) {
    cat(sprintf("  %-28s %6d%s\n", names(tb)[i], tb[[i]],
      if (isTRUE(x$is_censoring[names(tb)[i]])) "   (censoring)" else ""))
  }

  o <- x$outcomes
  labels <- c("events", "censored at the end of the grid")
  values <- c(o$events, o$horizon)
  if (length(o$censoring_states)) {
    labels <- c(labels, paste0("censored into '", names(o$censoring_states), "'"))
    values <- c(values, unname(o$censoring_states))
  }
  if (o$add_censoring > 0L) {
    how <- paste(vapply(x$censoring, function(step)
      if (!is.null(step$rate)) paste0("rate ", format(step$rate)) else
        if (is.function(step$times)) "times from a function" else "given times",
      character(1)), collapse = ", ")
    labels <- c(labels, paste0("censored by add_censoring() (", how, ")"))
    values <- c(values, o$add_censoring)
  }
  cat("\nOutcomes\n")
  cat(paste0("  ", formatC(labels, width = -max(nchar(labels))), " ",
    formatC(values, width = 6), "\n"), sep = "")

  cat(sprintf("\nEvent transitions are %s.\n", x$clock))
  cat("What each hazard depends on:\n")
  for (nm in names(x$classification)) {
    z <- x$classification[[nm]]
    detail <- c(
      if (length(z$covariates)) paste0("covariates: ", paste(z$covariates, collapse = ", ")),
      if (length(z$time)) paste0("time scales: ", paste(z$time, collapse = ", ")),
      if (length(z$history)) paste0("history: ", paste(z$history, collapse = ", ")),
      if (length(z$other)) paste0("from the formula's environment: ",
        paste(z$other, collapse = ", ")))
    cat(trimws(sprintf("  %-28s %-11s %s", nm, z$dependence,
      paste(detail, collapse = "; ")), which = "right"), "\n", sep = "")
  }
  cat("\nRead as what the hazards were written in terms of, not as a claim\n",
    "about informativeness: this simulator draws each trajectory from its own\n",
    "covariates and history, so it cannot make censoring depend on the\n",
    "unobserved residual lifetime, and it cannot produce type II censoring,\n",
    "which needs a stopping rule across subjects.\n", sep = "")
  invisible(x)
}
