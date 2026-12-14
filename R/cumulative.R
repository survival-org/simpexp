#' Specify a cumulative effect of a time-dependent covariate
#'
#' A cumulative effect lets the whole history of an exposure act on the hazard
#' at time `t`, rather than only its current value. `fcumu()` names the exposure
#' and the two functions that define the effect, and is used in the second part
#' of a hazard formula, after `|`:
#'
#' ```
#' transition("healthy", "ill",
#'   ~ log(0.1) + 0.3 * x | fcumu(t, tz, z.tz, f_xyz = f, ll_fun = ll))
#' ```
#'
#' The term contributes
#' \deqn{\sum_{t_z \in \mathcal{T}(t)} \Delta(t_z)\, f(t, t_z, z(t_z))}
#' to the log-hazard of its transition, where the lag-lead window
#' \eqn{\mathcal{T}(t) = \{t_z : \mathrm{ll\_fun}(t, t_z)\}} says which exposure
#' times are allowed to act at `t`, and \eqn{\Delta(t_z)} are the spacings of
#' the exposure grid, so that the sum approximates the integral over exposure
#' time. This is the general form `f(t, t_z, z)`: the effect of an exposure may
#' depend on when it is evaluated, on when it happened, and on its value, all
#' three at once.
#'
#' @param ... The exposure, given as the bare names `t`, the exposure-time
#'   column and the exposure-value column, in that order, e.g.
#'   `fcumu(t, tz, z.tz, ...)`. `t` is dropped, as in the hazard formula it is
#'   not a column but the time scale the hazard is evaluated on. The two
#'   remaining names must be list columns of `data`, as created by [add_tdc()].
#' @param f_xyz A function `f_xyz(t, tz, z)` of the three arguments, vectorised
#'   over them, returning the contribution of one exposure time.
#' @param ll_fun A function `ll_fun(t, tz)` returning `TRUE` where an exposure
#'   at `tz` may affect the hazard at `t`, e.g. `function(t, tz) t >= tz` for
#'   "everything in the past", or `function(t, tz) t - 2 >= tz` for an effect
#'   that needs two time units to set in.
#'
#' @return A list of class `pexp_cumu`, to be used inside a hazard formula.
#' @seealso [add_tdc()], [transition()], `vignette("cumulative-effects")`
#' @examples
#' ll <- function(t, tz) t >= tz
#' f <- function(t, tz, z) z * exp(-(t - tz))
#' fcumu(t, tz, z.tz, f_xyz = f, ll_fun = ll)
#' @export
fcumu <- function(..., f_xyz, ll_fun) {
  vars <- vapply(as.list(substitute(list(...)))[-1L], deparse1, character(1))
  vars <- vars[vars != "t"]
  if (length(vars) != 2L) {
    stop("`fcumu()` needs the exposure time and the exposure value, e.g. ",
      "fcumu(t, tz, z.tz, f_xyz = , ll_fun = ).", call. = FALSE)
  }
  assert_function(f_xyz)
  assert_function(ll_fun)
  structure(list(vars = vars, f_xyz = f_xyz, ll_fun = ll_fun),
    class = "pexp_cumu")
}

#' @export
format.pexp_cumu <- function(x, ...) {
  paste0("fcumu(t, ", x$vars[1L], ", ", x$vars[2L], ")")
}

#' @export
print.pexp_cumu <- function(x, ...) {
  cat("<pexp_cumu> ", format(x), "\n", sep = "")
  invisible(x)
}

# ---- parsing ---------------------------------------------------------------

# Split a hazard formula into its linear-predictor part and its cumulative
# part. The two are separated by a top-level `|`, as in pammtools:
#
#   ~ log(0.1) + 0.3 * x | fcumu(t, tz, z.tz, f_xyz = f, ll_fun = ll)
#
# Only an unparenthesised `|` at the top of the right-hand side separates them,
# so a logical `|` inside the linear predictor -- which has to be parenthesised
# to be used in arithmetic anyway, e.g. `0.5 * (x > 1 | y < 2)` -- is left
# alone. `Formula::Formula()` would do the same job; base R does it in three
# lines, and the package has no other use for the dependency.
split_hazard_formula <- function(formula) {
  rhs <- formula[[length(formula)]]
  if (is.call(rhs) && identical(rhs[[1L]], quote(`|`))) {
    list(lp = rhs[[2L]], cumu = rhs[[3L]])
  } else {
    list(lp = rhs, cumu = NULL)
  }
}

# The summands of a `+` expression, as a list of expressions. Walking the tree
# is what keeps a long cumulative part intact: deparsing it and splitting the
# text again breaks terms across lines, which silently turns the second term's
# first argument into `+tz2`.
flatten_plus <- function(e) {
  if (is.call(e) && identical(e[[1L]], quote(`+`)) && length(e) == 3L) {
    c(flatten_plus(e[[2L]]), flatten_plus(e[[3L]]))
  } else {
    list(e)
  }
}

# Evaluate the `fcumu()` terms of the cumulative part into `pexp_cumu` objects.
# Each term is checked to be a call to `fcumu()` before it is evaluated, so
# that something else there is reported as what it is rather than failing
# somewhere inside the evaluation of an expression that was never meant to be
# one. They are evaluated in the formula's environment, where the user's
# `f_xyz` and `ll_fun` live.
parse_cumulative <- function(cumu, env) {
  if (is.null(cumu)) return(list())
  terms <- flatten_plus(cumu)
  out <- lapply(terms, function(e) {
    if (!(is.call(e) && identical(e[[1L]], quote(fcumu)))) {
      stop("The part of a hazard formula after `|` must be a sum of ",
        "`fcumu()` terms; got `", deparse1(e), "`.", call. = FALSE)
    }
    term <- eval(e, envir = env)
    if (!inherits(term, "pexp_cumu")) {
      stop("`", deparse1(e), "` did not evaluate to an `fcumu()` term.",
        call. = FALSE)
    }
    term
  })
  names(out) <- vapply(terms, deparse1, character(1))
  out
}

# ---- evaluation ------------------------------------------------------------

# The cumulative contribution of one `fcumu()` term, for every subject and
# every interval of the grid: a matrix with one row per row of `data` and one
# column per interval, so that `m[row, interval]` is the term's contribution to
# the log-hazard in that interval.
#
# The hazard of an interval is evaluated at its END in this package (`t` is an
# alias of `tend`, see `?time_scales`), where pammtools evaluates it at the
# start. The lag-lead window is therefore applied at `tend` as well, so that
# window, hazard and the time point a model would estimate them at all agree.
#
# `delta` are the spacings of the exposure grid and weight the sum, so that it
# approximates the integral over exposure time. They are computed on the whole
# exposure grid before the window is applied, as in pammtools, and the first
# exposure time is given the mean spacing because it has no predecessor.
cumu_matrix <- function(term, data, cut) {
  tz_var <- term$vars[1L]
  z_var  <- term$vars[2L]
  for (v in c(tz_var, z_var)) {
    if (!(v %in% names(data))) {
      stop("`data` has no column `", v, "`, which ", format(term),
        " needs; see `?add_tdc`.", call. = FALSE)
    }
  }
  tz_all <- data[[tz_var]]
  z_all  <- data[[z_var]]
  if (!is.list(tz_all) || !is.list(z_all)) {
    stop("`", tz_var, "` and `", z_var, "` must be list columns, one exposure ",
      "profile per subject; see `?add_tdc`.", call. = FALSE)
  }
  t_end <- cut[-1L]
  out <- matrix(0, nrow = nrow(data), ncol = length(t_end))
  for (i in seq_len(nrow(data))) {
    tz <- as.numeric(tz_all[[i]])
    z  <- as.numeric(z_all[[i]])
    if (length(tz) != length(z)) {
      stop("Subject ", i, " has ", length(tz), " exposure time(s) but ",
        length(z), " exposure value(s).", call. = FALSE)
    }
    d <- abs(diff(tz))
    delta <- if (length(d) == 0L) rep.int(1, length(tz)) else c(mean(d), d)
    for (j in seq_along(t_end)) {
      tj <- t_end[j]
      in_ll <- as.logical(term$ll_fun(tj, tz))
      if (!any(in_ll, na.rm = TRUE)) next
      in_ll[is.na(in_ll)] <- FALSE
      out[i, j] <- sum(delta[in_ll] *
          term$f_xyz(rep.int(tj, sum(in_ll)), tz[in_ll], z[in_ll]))
    }
  }
  out
}

# The total cumulative contribution of a transition, as one matrix. Terms that
# appear in several transitions are computed once and reused: the matrix
# depends only on the term and on the grid, not on the transition it sits in.
cumu_matrices <- function(trans, data, cut) {
  cache <- list()
  lapply(trans, function(tr) {
    if (!length(tr$cumulative)) return(NULL)
    total <- NULL
    for (nm in names(tr$cumulative)) {
      if (is.null(cache[[nm]])) {
        cache[[nm]] <<- cumu_matrix(tr$cumulative[[nm]], data, cut)
      }
      total <- if (is.null(total)) cache[[nm]] else total + cache[[nm]]
    }
    total
  })
}
