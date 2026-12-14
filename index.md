# simpexp

Simulate single-event, competing-risks and multi-state event histories
from hazards that are **piecewise constant on a time grid**.

The reason to simulate this way is **time-dependency**: effects that
change over follow-up rather than staying proportional, and event
histories that remember what happened earlier instead of being Markov.
What makes that natural here is a **flexible formula interface** for the
data-generating process, together with the fact that on the interval
grid the hazards live on, time is just another covariate in the data. A
non-proportional effect is therefore written as an interaction of time
with a covariate, in the same formula and alongside every other term –
there is no special-purpose argument for it and no separate machinery
behind it. The articles climb towards that one step at a time, adding a
single kind of complexity at each step.

Each transition is specified by a formula for its log-hazard. Because
the hazards are piecewise constant by construction, waiting times are
drawn by inverting the cumulative hazard in closed form, and the
realised transition is drawn with probabilities proportional to the
transition-specific hazards inside the interval in which the event
falls. No quadrature, no interpolated inverse, no rejection sampling –
the grid is part of the model, not a tuning parameter.

``` r

# install.packages("pak")
pak::pak("survival-org/simpexp")
```

## One step at a time

Everything below is one formula for a log-hazard, evaluated on the grid.
Each example adds exactly one idea to the one before it, so the way up
from a single event to a multi-state process is a sequence of small
edits to a formula – not a sequence of different interfaces.

``` r

library(simpexp)

df  <- data.frame(x = rnorm(500), trt = rbinom(500, 1, 0.5))
cut <- seq(0, 10, by = 0.1)
```

### 1. Time to a single event

A constant baseline, a linear covariate effect, a hazard rising over
time.

``` r

sim <- sim_pexp(~ log(0.1) + 0.05 * t + 0.7 * trt - 0.3 * x, df, cut = cut)
head(sim, 3)
#> # A sim_df: 3 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from to tstart    tstop status transition           x trt
#> 1  1       1    0  1      0 5.069200      1       0->1 -1.74356290   0
#> 2  2       1    0  1      0 1.503952      1       0->1  0.01410579   0
#> 3  3       1    0  1      0 2.160038      1       0->1 -2.21181698   0
```

### 2. Non-linear covariate effects

The formula is ordinary R, so a non-linear effect is written as a
non-linear function. Nothing about the simulation changes.

``` r

sim_pexp(~ log(0.1) + 0.8 * sin(x) - 0.2 * x^2, df, cut = cut) |>
  (\(d) mean(d$status))()
#> [1] 0.556
```

### 3. Time-varying effects and stratification

An effect that changes over time is an interaction with `t`; a
stratified baseline is a lookup by group and interval index.

``` r

# the treatment effect wears off
sim_pexp(~ log(0.1) + (0.9 - 0.15 * t) * trt, df, cut = cut) |> head(2)
#> # A sim_df: 2 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from   to tstart     tstop status transition           x trt
#> 1  1       1    0    1      0  2.537641      1       0->1 -1.74356290   0
#> 2  2       1    0 <NA>      0 10.000000      0       <NA>  0.01410579   0

# one baseline per stratum, given as rates rather than a closed form
rates <- rbind(a = c(0.05, 0.10, 0.18, 0.10, 0.05),
               b = c(0.20, 0.15, 0.10, 0.15, 0.20))
strata <- data.frame(grp = factor(sample(c("a", "b"), 500, TRUE)))
sim_pexp(~ log(rates[cbind(grp, interval)]), strata,
         cut = c(0, 1, 2, 4, 7, 10)) |> head(2)
#> # A sim_df: 2 × 9
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 5 intervals
#>   id episode from   to tstart      tstop status transition grp
#> 1  1       1    0    1      0  0.7232588      1       0->1   b
#> 2  2       1    0 <NA>      0 10.0000000      0       <NA>   a
```

### 4. Time-dependent covariates

A covariate that changes over follow-up is read inside the formula, by
subject and interval. The hazard is evaluated once per interval, which
is exactly where such a covariate is constant.

``` r

dose <- matrix(rnorm(500 * 100), nrow = 500)   # one value per subject and interval
sim_pexp(~ log(0.1) + 0.6 * dose[cbind(id, interval)],
         transform(df, id = seq_len(nrow(df))), cut = cut) |> head(2)
#> # A sim_df: 2 × 10
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from   to tstart     tstop status transition           x trt
#> 1  1       1    0    1      0  1.459767      1       0->1 -1.74356290   0
#> 2  2       1    0 <NA>      0 10.000000      0       <NA>  0.01410579   0
```

### 5. Competing risks

One formula per cause; the names become the cause labels.

``` r

cr <- sim_pexp_cr(list(relapse = ~ log(0.1) + 0.5 * trt,
                       death   = ~ log(0.03) - 0.2 * x), df, cut = cut)
table(cr$to, useNA = "ifany")
#> 
#>       0 relapse   death    <NA> 
#>       0     339      55     106
```

### 6. Multi-state processes

A transition is the triple (origin, target, log-hazard). States may
recur, and a hazard may look back at the history of the process.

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
#>          1047            58           821            87           355
```

## One output format

All three interfaces return the same long format, one row per episode:

| id  | episode | from | to  | tstart | tstop | status | transition | …   |
|-----|---------|------|-----|--------|-------|--------|------------|-----|

`status = 0` marks an episode that ended without an event. Either
follow-up ran out, and then `to` is missing, or the process entered a
state declared as censoring, and then `to` names it.

## Markov, semi-Markov, non-Markov

What a hazard may depend on is what distinguishes the three cases, and
it is simply a matter of which variable the formula uses:

| variable           | meaning                                | process     |
|--------------------|----------------------------------------|-------------|
| `t` (= `tend`)     | time since the origin                  | Markov      |
| `t_sojourn`        | time in the current state              | semi-Markov |
| `t_entry`          | time the current state was entered     | non-Markov  |
| `n_visits_<state>` | visits to a state so far               | non-Markov  |
| `t_total_<state>`  | time spent in a state so far           | non-Markov  |
| `n_transitions`    | transitions so far                     | non-Markov  |
| `interval`         | index of the current interval of `cut` | —           |

``` r

# the hazard of dying rises with every previous illness episode
transition("ill", "dead", ~ log(0.02) + 0.5 * n_visits_ill)
```

`keep_history = TRUE` returns these features with the episodes. They are
the ground truth of the process, which makes them the oracle features of
a simulation study.

## Censoring

Follow-up ends at the last value of `cut`, which censors
administratively. Anything earlier is added afterwards:

``` r

add_censoring(sim, rate = 0.1) |> (\(d) mean(d$status))()
#> [1] 0.588
add_censoring(sim, times = runif(500, 2, 10)) |> (\(d) mean(d$status))()
#> [1] 0.626
```

Censoring that depends on covariates or on the state of the process is
better expressed as part of the process itself – a cause, or a
transition, competing with the others. For a single event that is one
extra formula:

``` r

dep <- sim_pexp_cr(list(event = ~ log(0.15) + 0.8 * x,
                        lost  = ~ log(0.10) + 0.9 * x),
                   df, cut = cut, censoring_states = "lost")
table(to = dep$to, status = dep$status, useNA = "ifany")
#>        status
#> to        0   1
#>   0       0   0
#>   event   0 264
#>   lost  161   0
#>   <NA>   75   0
```

## Validation

Every claim above is checked against something independent. The article
[*Validation against other
simulators*](https://survival-org.github.io/simpexp/articles/validation.html)
implements the same data-generating process in **simpexp** and in
another package, fits one and the same model to both samples, and
compares the estimates with each other and with the closed form where
one exists:

| case | reference |
|----|----|
| single event, piecewise constant hazard | [`msm::rpexp`](https://chjackson.github.io/msm/reference/pexp.html) |
| single event, Weibull hazard | `simsurv` (inversion of the continuous hazard) |
| competing risks | closed-form probabilities, latent failure times |
| multi-state, Markov | [`msm::sim.msm`](https://chjackson.github.io/msm/reference/sim.msm.html), with an `msm` model fitted to both |
| multi-state, semi-Markov | `gems` |

## Fitting back what was simulated

The hazards are specified under the same convention under which
piecewise exponential additive models are fitted – constant on
`(tstart, tend]`, evaluated at `tend` – so a model fitted to the
simulated data estimates the quantity that was specified.
`tests/testthat/test-roundtrip.R` does exactly that: expand the episodes
into intervals, fit a Poisson model with log exposure as offset, and
recover the coefficients.

## Documentation

- [Getting
  started](https://survival-org.github.io/simpexp/articles/simpexp.html)
  – the six steps above, at length.
- [Specifying
  hazards](https://survival-org.github.io/simpexp/articles/hazards.html)
  – non-linear effects, time-varying effects, stratification and
  time-dependent covariates, each fitted back.
- [Time scales: Markov, semi-Markov,
  non-Markov](https://survival-org.github.io/simpexp/articles/time-scales.html)
  – what a multi-state hazard may look back at.
- [Censoring](https://survival-org.github.io/simpexp/articles/censoring.html)
  – administrative, random and dependent censoring, for a single event
  and for a multi-state process.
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
[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
for now.
