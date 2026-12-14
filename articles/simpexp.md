# Getting started

``` r

library(simpexp)
```

## Piecewise constant hazards

If a hazard is constant on the intervals of a grid, its cumulative
hazard is piecewise linear, so waiting times can be drawn exactly by
inverting it in closed form. When several transitions compete, their
hazards are constant within the interval in which the event falls, so
the realised transition can be drawn with probabilities proportional to
them.

The grid is therefore part of the model rather than a numerical tuning
parameter, and a hazard that varies quickly needs a fine grid. Piecewise
exponential additive models can be fitted on the same grid, so that the
simulated and the estimated coefficients refer to the same quantities.

## From a single event to a multi-state process

Everything is specified by a one-sided formula for the **log**-hazard.
This article starts with one event and one episode per subject and
extends that case in steps:

1.  time to a single event,
2.  non-linear covariate effects,
3.  time-varying effects and stratification,
4.  time-dependent covariates,
5.  competing risks,
6.  multi-state processes.

Steps 1 to 4 use
[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
and differ in the hazard formula;
[`vignette("hazards")`](https://survival-org.github.io/simpexp/articles/hazards.md)
covers steps 2 to 4 in more detail. Steps 5 and 6 add further
transitions and use
[`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
and
[`sim_pexp_msm()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md).

## 1. Time to a single event

``` r

df  <- data.frame(x = rnorm(500), trt = rbinom(500, 1, 0.5))
cut <- seq(0, 10, by = 0.1)

sim <- sim_pexp(~ log(0.1) + 0.05 * t + 0.7 * trt - 0.3 * x, df, cut = cut)
head(sim)
#> # A sim_df: 6 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from   to tstart      tstop status transition           x trt
#> 1  1       1    0 <NA>      0 10.0000000      0       <NA> -0.91804941   1
#> 2  2       1    0    1      0  0.1656644      1       0->1  0.73987621   1
#> 3  3       1    0    1      0  8.7447251      1       0->1  0.87236005   0
#> 4  4       1    0    1      0  6.6065062      1       0->1 -0.03432841   0
#> 5  5       1    0    1      0  1.3145779      1       0->1  1.27357501   1
#> 6  6       1    0    1      0  0.5269736      1       0->1 -1.09479437   1
```

The output is always in the same long format: one row per episode, with
`tstart`, `tstop`, `from`, `to`, `status` and the covariates of the
input data. `status = 0` marks a censored episode, and `to` is then `NA`
unless the process entered a state or cause declared as censoring, which
`to` names (see
[`vignette("censoring")`](https://survival-org.github.io/simpexp/articles/censoring.md)).
With a single event there is one episode per subject.

``` r

mean(sim$status)
#> [1] 0.806
```

In the formula, `t` is the end of the current interval of `cut`, so
`0.05 * t` makes the baseline hazard increase from interval to interval.
A hazard can also be given as one value per interval, using `interval`,
the index of the current interval of `cut`:

``` r

rates <- c(0.05, 0.2, 0.35, 0.2, 0.1)
sim_pexp(~ log(rates[interval]) + 0.5 * trt, df, cut = c(0, 1, 2, 4, 7, 10)) |>
  head(3)
#> # A sim_df: 3 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 5 intervals
#>   id episode from to tstart    tstop status transition          x trt
#> 1  1       1    0  1      0 1.296862      1       0->1 -0.9180494   1
#> 2  2       1    0  1      0 2.556285      1       0->1  0.7398762   1
#> 3  3       1    0  1      0 3.170560      1       0->1  0.8723600   0
```

## 2. Non-linear covariate effects

The right-hand side is ordinary R code, evaluated on the
interval-expanded data. A non-linear effect is therefore written as a
non-linear function:

``` r

sim_pexp(~ log(0.1) + 0.8 * sin(x) - 0.2 * x^2, df, cut = cut) |>
  (\(d) mean(d$status))()
#> [1] 0.566
```

## 3. Time-varying effects and stratification

An effect that changes over follow-up is an interaction with a time
scale, and a stratified baseline is a lookup by group and interval
index:

``` r

# a treatment effect that declines and changes sign at t = 6
sim_pexp(~ log(0.1) + (0.9 - 0.15 * t) * trt, df, cut = cut) |>
  (\(d) mean(d$status))()
#> [1] 0.648

# one baseline per stratum, with no form imposed across strata
strata_rates <- rbind(a = c(0.05, 0.10, 0.18, 0.10, 0.05),
                      b = c(0.20, 0.15, 0.10, 0.15, 0.20))
dfs <- data.frame(grp = factor(sample(c("a", "b"), 500, TRUE)))
sim_pexp(~ log(strata_rates[cbind(grp, interval)]), dfs,
  cut = c(0, 1, 2, 4, 7, 10)) |> head(3)
#> # A sim_df: 3 × 9
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 5 intervals
#>   id episode from   to tstart      tstop status transition grp
#> 1  1       1    0 <NA>      0 10.0000000      0       <NA>   b
#> 2  2       1    0    1      0  0.6349139      1       0->1   b
#> 3  3       1    0    1      0  0.6781275      1       0->1   b
```

## 4. Time-dependent covariates

A covariate that changes value during follow-up is read inside the
formula, by subject and interval. The hazard is evaluated once per
interval, so the covariate is treated as constant within the intervals
of `cut`:

``` r

z <- matrix(rnorm(500 * 100), nrow = 500)   # one value per subject and interval
sim_pexp(~ log(0.1) + 0.6 * z[cbind(id, interval)],
  transform(df, id = seq_len(nrow(df))), cut = cut) |> head(3)
#> # A sim_df: 3 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from   to tstart      tstop status transition          x trt
#> 1  1       1    0    1      0  4.1410691      1       0->1 -0.9180494   1
#> 2  2       1    0    1      0  0.5119496      1       0->1  0.7398762   1
#> 3  3       1    0 <NA>      0 10.0000000      0       <NA>  0.8723600   0
```

[`vignette("hazards")`](https://survival-org.github.io/simpexp/articles/hazards.md)
fits models to data simulated as in steps 2 to 4 and compares the
estimates with the specification.

## 5. Competing risks

One formula per cause; the names become the cause labels.

``` r

cr <- sim_pexp_cr(
  list(relapse = ~ log(0.1) + 0.5 * trt,
       death   = ~ log(0.03) - 0.2 * x),
  df, cut = cut)
table(cr$to, useNA = "ifany")
#> 
#>       0 relapse   death    <NA> 
#>       0     306      85     109
```

Here `to` is `NA` for the administratively censored subjects, which are
those with `status == 0`. A cause that represents loss to follow-up is
named in `censoring_states`; it then also ends the episode with
`status = 0`, and `to` still names it. Each cause has its own formula,
so the hazard specifications of steps 2 to 4 can be used for each cause
separately.

## 6. Multi-state processes

A transition is the triple (origin, target, log-hazard). States may
recur: the engine keeps drawing until every subject has reached a
terminal state, been censored, or run out of follow-up.

``` r

msm_sim <- sim_pexp_msm(
  list(
    transition("healthy", "ill",     ~ log(0.4) + 0.3 * x),
    transition("healthy", "dead",    ~ log(0.02)),
    transition("ill",     "healthy", ~ log(0.8)),
    transition("ill",     "dead",    ~ log(0.05) + 0.15 * t_sojourn)
  ),
  df, cut = cut)

print(msm_sim, n = 8)
#> # A sim_df: 2767 × 10
#> # states: healthy, ill, dead  |  transitions: 4  |  grid: [0, 10], 100 intervals
#>   id episode    from      to   tstart    tstop status   transition          x
#> 1  1       1 healthy     ill 0.000000 3.876428      1 healthy->ill -0.9180494
#> 2  1       2     ill healthy 3.876428 4.247255      1 ill->healthy -0.9180494
#> 3  1       3 healthy     ill 4.247255 4.308378      1 healthy->ill -0.9180494
#> 4  1       4     ill healthy 4.308378 4.846710      1 ill->healthy -0.9180494
#> 5  1       5 healthy     ill 4.846710 5.849701      1 healthy->ill -0.9180494
#> 6  1       6     ill    dead 5.849701 6.400372      1    ill->dead -0.9180494
#> 7  2       1 healthy     ill 0.000000 2.615587      1 healthy->ill  0.7398762
#> 8  2       2     ill healthy 2.615587 3.348788      1 ill->healthy  0.7398762
#>   trt
#> 1   1
#> 2   1
#> 3   1
#> 4   1
#> 5   1
#> 6   1
#> 7   1
#> 8   1
#> # 2759 more episodes
table(msm_sim$transition, useNA = "ifany")
#> 
#>  healthy->ill healthy->dead  ill->healthy     ill->dead          <NA> 
#>          1233            51          1034            75           374
```

States that have no outgoing transition are terminal by default (`dead`
here); `terminal_states` overrides that.

``` r

# number of visits to `ill`, among subjects with at least one
table(table(msm_sim$id[msm_sim$to == "ill" & !is.na(msm_sim$to)]))
#> 
#>   1   2   3   4   5   6   7 
#> 109 134 109  64  33  11   6
```

In a multi-state process a hazard can depend on time since the origin,
on time since entering the current state, or on the earlier history.
Hazards that use only `t` give a Markov process, `t_sojourn` gives a
semi-Markov process, and the history features give a non-Markov process;
see
[`vignette("time-scales")`](https://survival-org.github.io/simpexp/articles/time-scales.md).

## Starting elsewhere, starting later

Two optional columns of `data` control where a subject starts: `from`
gives the initial state and `t_entry` the time at which it was entered.
The first interval of such a subject starts at its entry time, so
entering in the middle of an interval is handled exactly rather than
rounded to the grid.

``` r

staggered <- data.frame(
  id      = 1:6,
  x       = 0,
  from    = c("healthy", "healthy", "ill", "ill", "ill", "healthy"),
  t_entry = c(0, 0, 1.37, 2.5, 4, 0))

sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.4)),
    transition("ill",     "dead", ~ log(0.2))),
  staggered, cut = seq(0, 10, by = 0.5)) |>
  subset(select = c(id, episode, from, to, tstart, tstop, status))
#>   id episode    from   to    tstart      tstop status
#> 1  1       1 healthy  ill 0.0000000  0.9377647      1
#> 2  1       2     ill dead 0.9377647  6.1209664      1
#> 3  2       1 healthy  ill 0.0000000  7.4959438      1
#> 4  2       2     ill <NA> 7.4959438 10.0000000      0
#> 5  3       1     ill <NA> 1.3700000 10.0000000      0
#> 6  4       1     ill dead 2.5000000  7.0708690      1
#> 7  5       1     ill dead 4.0000000  4.9538144      1
#> 8  6       1 healthy  ill 0.0000000  1.2008717      1
#> 9  6       2     ill dead 1.2008717  5.1647041      1
```

## Fitting what was simulated

The grid used for simulation can also be used for estimation. Expand the
episodes into intervals and fit a Poisson model with the log of the time
at risk in each interval as offset; the coefficients then estimate the
ones in the simulation formula.

``` r

truth <- c(intercept = log(0.2), trt = 0.7, x = -0.3)
dat   <- data.frame(x = rnorm(3000), trt = rbinom(3000, 1, 0.5))
sim   <- sim_pexp(~ log(0.2) + 0.7 * trt - 0.3 * x, dat, cut = seq(0, 10, by = 0.5))

# one row per subject and interval at risk; assumes that all episodes start at 0
expand <- function(sim, cut) {
  lo <- cut[-length(cut)]; hi <- cut[-1L]
  do.call(rbind, lapply(seq_along(lo), function(j) {
    at_risk <- sim$tstop > lo[j]
    d <- sim[at_risk, , drop = FALSE]
    d$offset <- log(pmin(d$tstop, hi[j]) - lo[j])
    d$event  <- as.integer(d$status == 1L & d$tstop <= hi[j])
    d$j      <- j
    d
  }))
}
ped <- expand(sim, seq(0, 10, by = 0.5))

fit <- glm(event ~ trt + x, offset = offset, family = poisson(), data = ped)
cbind(truth = truth, estimate = coef(fit), confint.default(fit))
#>               truth   estimate      2.5 %     97.5 %
#> intercept -1.609438 -1.5771279 -1.6322772 -1.5219786
#> trt        0.700000  0.6558184  0.5809045  0.7307323
#> x         -0.300000 -0.2675829 -0.3057959 -0.2293699
```

A constant baseline hazard was simulated, so no baseline term is needed
here. With a time-varying baseline, add `factor(j)` or a smooth function
of the interval ends to the model; the latter is a piecewise exponential
additive model.

## Inspecting and repeating a simulation

The returned object carries the specification it was simulated from.
[`print()`](https://rdrr.io/r/base/print.html) shows a short header and
the first episodes:

``` r

msm_sim
#> # A sim_df: 2767 × 10
#> # states: healthy, ill, dead  |  transitions: 4  |  grid: [0, 10], 100 intervals
#>   id episode    from      to   tstart    tstop status   transition          x
#> 1  1       1 healthy     ill 0.000000 3.876428      1 healthy->ill -0.9180494
#> 2  1       2     ill healthy 3.876428 4.247255      1 ill->healthy -0.9180494
#> 3  1       3 healthy     ill 4.247255 4.308378      1 healthy->ill -0.9180494
#> 4  1       4     ill healthy 4.308378 4.846710      1 ill->healthy -0.9180494
#> 5  1       5 healthy     ill 4.846710 5.849701      1 healthy->ill -0.9180494
#> 6  1       6     ill    dead 5.849701 6.400372      1    ill->dead -0.9180494
#>   trt
#> 1   1
#> 2   1
#> 3   1
#> 4   1
#> 5   1
#> 6   1
#> # 2761 more episodes
```

[`summary()`](https://rdrr.io/r/base/summary.html) reports the realised
transitions, how the episodes ended, and which time scales, covariates
and history features appear in each hazard formula:

``` r

summary(msm_sim)
#> Simulated event histories: 500 subjects, 2767 episodes
#> States: healthy, ill, dead
#> Time grid: [0, 10] in 100 intervals
#> 
#> Realised transitions
#>   healthy->ill                   1233
#>   healthy->dead                    51
#>   ill->healthy                   1034
#>   ill->dead                        75
#> 
#> Outcomes
#>   events                            2393
#>   censored at the end of the grid    374
#> 
#> Event transitions are semi-Markov.
#> What each hazard depends on:
#>   healthy->ill                 covariates  covariates: x
#>   healthy->dead                nothing
#>   ill->healthy                 nothing
#>   ill->dead                    history     time scales: t_sojourn
#> 
#> Read as what the hazards were written in terms of, not as a claim
#> about informativeness: this simulator draws each trajectory from its own
#> covariates and history, so it cannot make censoring depend on the
#> unobserved residual lifetime, and it cannot produce type II censoring,
#> which needs a stopping rule across subjects.
```

Passing the object back to
[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
draws a new realisation from the stored specification, with the same
subjects or with new ones:

``` r

set.seed(1)
mean(sim_pexp(sim)$status)
#> [1] 0.903
mean(sim_pexp(sim, data = data.frame(x = rnorm(2000), trt = 1))$status)
#> [1] 0.971
```

Other arguments given in the call, such as `keep_history = TRUE`,
replace the stored values. Changing `cut` can also change the hazards if
a formula uses `t` or another time scale, and a lookup such as
`rates[interval]` has to match the new grid.
`simulate(sim, nsim = 10, seed = 1)` does the same through the standard
generic and returns a list of realisations.

## Where to go next

- [`vignette("hazards")`](https://survival-org.github.io/simpexp/articles/hazards.md)
  – non-linear effects, time-varying effects, stratification and
  time-dependent covariates for a single event, each fitted back.
- [`vignette("time-scales")`](https://survival-org.github.io/simpexp/articles/time-scales.md)
  – which time scale a hazard may depend on, and how that decides
  whether a multi-state process is Markov, semi-Markov or non-Markov.
- [`vignette("censoring")`](https://survival-org.github.io/simpexp/articles/censoring.md)
  – administrative, random and dependent censoring, for a single event
  and for a multi-state process.
- [`vignette("validation")`](https://survival-org.github.io/simpexp/articles/validation.md)
  – the same data-generating process simulated with **simpexp** and with
  other packages, and the same model fitted to both.
