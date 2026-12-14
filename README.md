
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# simpexp

Simulate single-event, competing-risks and multi-state event histories
from hazards that are **piecewise constant on a time grid**.

The package is built for **time-dependency**: effects that change over
follow-up, and event histories whose hazards depend on what happened
earlier. Each transition is specified by a formula for its log-hazard,
which is evaluated on the intervals of the grid, where time is a column
of the data like any covariate. A non-proportional effect is therefore
written as an interaction of time with a covariate, in the same formula
as every other term.

Because the hazards are piecewise constant, waiting times are drawn
exactly by inverting the cumulative hazard in closed form, and the
realised transition is drawn with probabilities proportional to the
transition-specific hazards in the interval in which the event falls.
The grid is part of the model: a hazard that varies quickly needs a fine
grid.

``` r
# install.packages("pak")
pak::pak("survival-org/simpexp")
```

## Examples

For a single event, `sim_pexp()` takes one formula for the log-hazard.
The formula is ordinary R code, and `t` is the end of the current
interval of `cut`. Here the baseline hazard increases over time, `x` has
a non-linear effect, and the treatment effect declines and changes sign
at *t* = 6:

``` r
library(simpexp)

df  <- data.frame(x = rnorm(500), trt = rbinom(500, 1, 0.5))
cut <- seq(0, 10, by = 0.1)

sim <- sim_pexp(~ log(0.1) + 0.05 * t + 0.8 * sin(x) + (0.9 - 0.15 * t) * trt,
                df, cut = cut)
head(sim, 3)
#> # A sim_df: 3 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from   to tstart     tstop status transition           x trt
#> 1  1       1    0 <NA>      0 10.000000      0       <NA> -1.74356290   0
#> 2  2       1    0    1      0  1.481605      1       0->1  0.01410579   0
#> 3  3       1    0    1      0  7.019867      1       0->1 -2.21181698   0
```

Competing risks (`sim_pexp_cr()`) and multi-state processes
(`sim_pexp_msm()`) take one such formula per transition. `sim_pexp_cr()`
expects a named list with one formula per cause, `sim_pexp_msm()` a list
of `transition(from, to, formula)`. States may recur, and a hazard may
also depend on the time spent in the current state or on the earlier
history:

``` r
msm_sim <- sim_pexp_msm(
  list(
    transition("healthy", "ill",     ~ log(0.4) + 0.3 * x),
    transition("healthy", "dead",    ~ log(0.02)),
    transition("ill",     "healthy", ~ log(0.8) - 0.25 * t_sojourn),
    transition("ill",     "dead",    ~ log(0.05) + 0.15 * t_sojourn)
  ),
  df, cut = cut)
table(msm_sim$transition, useNA = "ifany")
#> 
#>  healthy->ill healthy->dead  ill->healthy     ill->dead          <NA> 
#>          1095            50           850            94           356
```

[Getting
started](https://survival-org.github.io/simpexp/articles/simpexp.html)
goes from a single event to a multi-state process step by step,
including stratified baselines, time-dependent covariates and competing
risks.

## One output format

All three interfaces return the same long format, one row per episode:

| id  | episode | from | to  | tstart | tstop | status | transition | …   |
|-----|---------|------|-----|--------|-------|--------|------------|-----|

`status = 0` marks a censored episode. `to` is missing if follow-up
ended or `add_censoring()` cut the episode, and names the state if the
process entered one declared as censoring.

## Markov, semi-Markov, non-Markov

The time and history variables used in the hazard formulas determine
which case applies:

| variable           | meaning                                             | process     |
|--------------------|-----------------------------------------------------|-------------|
| `t` (= `tend`)     | time since the origin                               | Markov      |
| `t_sojourn`        | time in the current state                           | semi-Markov |
| `t_entry`          | time the current state was entered                  | non-Markov  |
| `n_visits_<state>` | visits to a state so far, including the current one | non-Markov  |
| `t_total_<state>`  | time spent in a state before the current episode    | non-Markov  |
| `n_transitions`    | transitions so far                                  | non-Markov  |
| `interval`         | index of the current interval of `cut`              | Markov      |

``` r
# the hazard of dying rises with the number of illness episodes, including the current one
transition("ill", "dead", ~ log(0.02) + 0.5 * n_visits_ill)
```

`keep_history = TRUE` returns `t_entry` and the history features
(`n_visits_<state>`, `t_total_<state>`, `n_transitions`) with the
episodes. In a simulation study they can serve as oracle features.

## Censoring

Follow-up ends at the last value of `cut` (administrative censoring).
`add_censoring()` applies earlier censoring times after the simulation:

``` r
add_censoring(sim, rate = 0.1) |> (\(d) mean(d$status))()
#> [1] 0.566
add_censoring(sim, times = runif(500, 2, 10)) |> (\(d) mean(d$status))()
#> [1] 0.592
```

Censoring that depends on covariates or on the state of the process can
be simulated as part of the process, as a cause or transition that
competes with the others. For a single event this takes one extra
formula:

``` r
dep <- sim_pexp_cr(list(event = ~ log(0.15) + 0.8 * x,
                        lost  = ~ log(0.10) + 0.9 * x),
                   df, cut = cut, censoring_states = "lost")
table(to = dep$to, status = dep$status, useNA = "ifany")
#>        status
#> to        0   1
#>   0       0   0
#>   event   0 248
#>   lost  183   0
#>   <NA>   69   0
```

## Cumulative effects

A hazard may also depend on the *whole history* of an exposure rather
than on its current value. Such a cumulative part goes after a `|` in
the formula, in the general form `f(t, t_z, z)`: the contribution of an
exposure may depend on when the hazard is evaluated, on when the
exposure happened, and on how large it was. `add_tdc()` attaches the
exposure profiles to the subjects, `ll_fun` is the lag-lead window:

``` r
df_z <- add_tdc(df, tz = 0:9, rng_fun = function(nz) rnorm(nz))

cumu_sim <- sim_pexp(
  ~ log(0.1) + 0.3 * x |
    fcumu(t, tz, z.tz, f_xyz = function(t, tz, z) 2 * dnorm(t - tz, 0, 3) * z,
          ll_fun = function(t, tz) t >= tz),
  df_z, cut = cut)
mean(cumu_sim$status)
#> [1] 0.652
```

The effect belongs to a transition, so the transitions of a multi-state
process may carry different exposures, different lag-lead windows, or
none.

## Validation

The article [*Validation against other
simulators*](https://survival-org.github.io/simpexp/articles/validation.html)
compares **simpexp** with independent implementations and, where
available, closed-form results for these cases:

| case                                    | reference                                          |
|-----------------------------------------|----------------------------------------------------|
| single event, piecewise constant hazard | `msm::rpexp`                                       |
| single event, Weibull hazard            | `simsurv` (inversion of the continuous hazard)     |
| competing risks                         | closed-form probabilities, latent failure times    |
| multi-state, Markov                     | `msm::sim.msm`, with an `msm` model fitted to both |
| multi-state, semi-Markov                | `gems`                                             |

## Fitting back what was simulated

The hazards are specified under the same convention under which
piecewise exponential additive models are fitted (constant on
`(tstart, tend]`, evaluated at `tend`), so a correctly specified model
fitted to the simulated data estimates the specified coefficients. The
article [*Specifying
hazards*](https://survival-org.github.io/simpexp/articles/hazards.html)
shows how: expand the episodes into intervals and fit a Poisson model
with log exposure as offset.

## Documentation

- [Getting
  started](https://survival-org.github.io/simpexp/articles/simpexp.html)
  – from a single event to a multi-state process in six steps.
- [Specifying
  hazards](https://survival-org.github.io/simpexp/articles/hazards.html)
  – non-linear effects, time-varying effects, stratification and
  time-dependent covariates, each fitted back.
- [Time scales: Markov, semi-Markov,
  non-Markov](https://survival-org.github.io/simpexp/articles/time-scales.html)
  – which time and history variables a multi-state hazard may depend on.
- [Censoring](https://survival-org.github.io/simpexp/articles/censoring.html)
  – administrative, random and dependent censoring, for a single event
  and for a multi-state process.
- [Cumulative
  effects](https://survival-org.github.io/simpexp/articles/cumulative-effects.html)
  – hazards that depend on the whole history of an exposure, checked
  against the definition.
- [Validation against other
  simulators](https://survival-org.github.io/simpexp/articles/validation.html)
- [Function
  reference](https://survival-org.github.io/simpexp/reference/)

## Relation to pammtools

The simulation functions of
[pammtools](https://github.com/adibender/pammtools) are the origin of
this package. This package is developed independently of them: it shares
no code and no dependency in either direction, so simulation and model
fitting are no longer tied to each other. pammtools keeps its own
`sim_pexp()` for now.
