# Simulated event histories

[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
and its variants return a data frame of class `sim_df` that carries the
specification it was simulated from in the attribute `"simpexp"`.
[`summary()`](https://rdrr.io/r/base/summary.html) uses it to report
what the hazards depend on, and passing the object to
[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
draws a new realisation from the stored specification.

## Usage

``` r
# S3 method for class 'sim_df'
print(x, n = 6L, ...)

# S3 method for class 'sim_df'
summary(object, ...)

# S3 method for class 'summary.sim_df'
print(x, ...)
```

## Arguments

- x, object:

  A `sim_df`, as returned by
  [`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md),
  [`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  or
  [`sim_pexp_msm()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md).

- n:

  Number of episodes to show.

- ...:

  Passed on to the underlying print methods.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.sim_df` with components `subjects`, `episodes`, `states`,
`cut`, `transitions` (realised counts), `outcomes` (events and censoring
by source), `clock` and `classification`.

## Details

The attribute holds the
[`transition()`](https://survival-org.github.io/simpexp/reference/transition.md)
objects with their formulas, the time grid, the origin, the terminal and
censoring states, `max_transitions`, `keep_history`, the per-subject
input `data`, the names of the covariates, and what was used to censor
in
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md),
if anything.

## Attribute survival

Row subsetting (`x[i, ]`, [`head()`](https://rdrr.io/r/utils/head.html))
and [`rbind()`](https://rdrr.io/r/base/cbind.html) keep the attribute;
[`rbind()`](https://rdrr.io/r/base/cbind.html) keeps that of its first
argument. Selecting columns drops it, and so does
[`subset()`](https://rdrr.io/r/base/subset.html), even if it only
selects rows. The data are unaffected, but
[`summary()`](https://rdrr.io/r/base/summary.html) and simulating again
then give an error, and [`print()`](https://rdrr.io/r/base/print.html)
prints a plain data frame.

## Formula environments

The formulas are stored with their environments, because a formula such
as `~ log(rates[interval])` looks up `rates` in the environment in which
it was created. If `rates` is changed there later, simulating again uses
the new values. Everything else in that environment also stays in memory
as long as the simulated object exists, for example a large object in
the function that created the formula.

## Examples

``` r
sim <- sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.4) + 0.3 * x),
    transition("ill", "dead",     ~ log(0.1) + 0.2 * t_sojourn),
    transition("healthy", "lost", ~ log(0.05))),
  data.frame(x = rnorm(200)), cut = seq(0, 10, by = 0.5),
  censoring_states = "lost")
sim
#> # A sim_df: 380 × 9
#> # states: healthy, ill, dead, lost  |  transitions: 3  |  grid: [0, 10], 20 intervals
#> # censoring states: lost
#>   id episode    from   to    tstart      tstop status   transition          x
#> 1  1       1 healthy  ill 0.0000000  0.9359535      1 healthy->ill -1.4726915
#> 2  1       2     ill dead 0.9359535  7.0066261      1    ill->dead -1.4726915
#> 3  2       1 healthy  ill 0.0000000  3.6132522      1 healthy->ill  0.1236927
#> 4  2       2     ill <NA> 3.6132522 10.0000000      0         <NA>  0.1236927
#> 5  3       1 healthy  ill 0.0000000  5.7104378      1 healthy->ill -1.0955924
#> 6  3       2     ill <NA> 5.7104378 10.0000000      0         <NA> -1.0955924
#> # 374 more episodes
summary(sim)
#> Simulated event histories: 200 subjects, 380 episodes
#> States: healthy, ill, dead, lost
#> Time grid: [0, 10] in 20 intervals
#> 
#> Realised transitions
#>   healthy->ill                    180
#>   ill->dead                       153
#>   healthy->lost                    17   (censoring)
#> 
#> Outcomes
#>   events                             333
#>   censored at the end of the grid     30
#>   censored into 'lost'                17
#> 
#> Event transitions are semi-Markov.
#> What each hazard depends on:
#>   healthy->ill                 covariates  covariates: x
#>   ill->dead                    history     time scales: t_sojourn
#>   healthy->lost                nothing
#> 
#> Read as what the hazards were written in terms of, not as a claim
#> about informativeness: this simulator draws each trajectory from its own
#> covariates and history, so it cannot make censoring depend on the
#> unobserved residual lifetime, and it cannot produce type II censoring,
#> which needs a stopping rule across subjects.
```
