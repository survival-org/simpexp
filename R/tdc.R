#' Add an exposure profile to a data set
#'
#' Attaches a time-dependent covariate to a data set in subject format: one
#' column holding the exposure times and one holding the exposure values, both
#' list columns with one profile per subject. The result is the `data` a
#' cumulative effect is simulated from, see [fcumu()].
#'
#' The exposure times may start before follow-up. A profile observed at
#' `tz = -5:5` with a lag-lead window of `t >= tz` lets exposures from before
#' the origin of the process act on the hazard, which is how a history that
#' reaches back beyond the study is expressed.
#'
#' @param data A data frame with one row per subject.
#' @param tz Exposure times, a numeric vector. The same grid is used for every
#'   subject; the name of the column is taken from the expression passed here,
#'   so `add_tdc(df, tz1, rng)` creates `tz1` and `z.tz1`.
#' @param rng_fun A function of one argument `nz`, the number of exposure
#'   times, returning that many exposure values. Called once per subject, so
#'   each subject gets its own profile.
#' @param name Name of the exposure-time column, and with `z.` prefixed the
#'   name of the exposure-value column. Needed for a second exposure, where
#'   `tz` is already taken: `add_tdc(df, tz = 0:19, rng, name = "tz2")` creates
#'   `tz2` and `z.tz2`.
#' @param ... Not used.
#'
#' @return `data` with the two list columns added.
#' @seealso [fcumu()], `vignette("cumulative-effects")`
#' @examples
#' df <- data.frame(id = 1:3, x = rnorm(3))
#' df <- add_tdc(df, tz = 0:5, rng_fun = function(nz) rnorm(nz))
#' str(df$z.tz)
#'
#' # a second exposure needs a name of its own
#' df <- add_tdc(df, tz = 0:5, rng_fun = function(nz) rnorm(nz), name = "tz2")
#' names(df)
#' @export
add_tdc <- function(data, tz, rng_fun, name = NULL, ...) {
  assert_data_frame(data, min.rows = 1L)
  assert_function(rng_fun)
  name_tz <- if (is.null(name)) deparse1(substitute(tz)) else name
  assert_string(name_tz, min.chars = 1L, .var.name = "name")
  # `add_tdc(df, tz = 0:5)` names the column after the argument rather than
  # after the expression, which would otherwise be the unreadable "0:5". A
  # second exposure cannot be named that way, since the argument is still `tz`,
  # so `name` is there to say it.
  if (!grepl("^[A-Za-z.][A-Za-z0-9._]*$", name_tz)) {
    if (!is.null(name)) {
      stop("`name` must be a syntactic column name; got \"", name_tz, "\".",
        call. = FALSE)
    }
    name_tz <- "tz"
  }
  tz <- as.numeric(tz)
  assert_numeric(tz, min.len = 1L, any.missing = FALSE, finite = TRUE,
    .var.name = "tz")
  n <- nrow(data)
  z <- lapply(seq_len(n), function(i) {
    zi <- as.numeric(rng_fun(nz = length(tz)))
    if (length(zi) != length(tz)) {
      stop("`rng_fun` returned ", length(zi), " value(s) for ", length(tz),
        " exposure time(s).", call. = FALSE)
    }
    zi
  })
  data[[name_tz]] <- rep(list(tz), n)
  data[[paste0("z.", name_tz)]] <- z
  data
}
