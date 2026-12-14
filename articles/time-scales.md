# Time scales: Markov, semi-Markov, non-Markov

``` r

library(simpexp)
```

This article is about the time scales of multi-state processes, the last
step in
[`vignette("simpexp")`](https://survival-org.github.io/simpexp/articles/simpexp.md).
If all subjects start at time 0 and have a single episode, time since
the origin and time in the current state are the same. In a multi-state
process they differ once a subject has left the initial state, and the
time scales and history features used in the hazards determine whether
the process is Markov, semi-Markov or non-Markov.

## What a formula may depend on

The right-hand side of a transition formula is evaluated on the
interval-expanded data. Besides the covariates of `data`, the simulator
provides the variables listed in
[`?time_scales`](https://survival-org.github.io/simpexp/reference/time_scales.md).
Which of them a hazard uses decides the probabilistic structure of the
process – nothing else does:

| variable | meaning | resulting process |
|----|----|----|
| `t` (`= tend`) | time since the origin of the process | Markov |
| `t_sojourn` | time already spent in the current state | semi-Markov |
| `t_entry` | time at which the current state was entered | non-Markov |
| `n_visits_<state>` | visits to `<state>` so far, including the current one | non-Markov |
| `t_total_<state>` | time spent in `<state>` before the current episode | non-Markov |
| `n_transitions` | transitions made so far | non-Markov |
| `interval` | index of the current interval of `cut` | Markov |

There is no switch to set: writing `t_sojourn` into a formula *is* the
specification of a semi-Markov process.

## Markov: the clock never resets

``` r

df <- data.frame(id = 1:2000)

markov <- sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.3)),
    transition("ill", "healthy",  ~ log(0.5)),
    transition("ill", "dead",     ~ log(0.05) + 0.1 * t)),
  df, cut = seq(0, 20, by = 0.1))
```

The hazard of dying while ill grows with time since the origin,
identically for a subject who has just fallen ill and for one who has
been ill for years.

## Semi-Markov: the clock resets on entry

``` r

semi <- sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.3)),
    transition("ill", "healthy",  ~ log(0.5)),
    transition("ill", "dead",     ~ log(0.05) + 0.4 * t_sojourn)),
  df, cut = seq(0, 20, by = 0.1))
```

Now the hazard depends on how long the current episode of illness has
lasted. The two processes differ only in the hazard of dying while
ill. These are the observed durations of the illness episodes:

``` r

soj <- function(s) {
  e <- s[s$from == "ill", ]
  e$tstop - e$tstart
}
rbind(markov = summary(soj(markov)), `semi-Markov` = summary(soj(semi)))
#>                     Min.   1st Qu.   Median     Mean  3rd Qu.     Max.
#> markov      0.0001061092 0.4324054 1.066274 1.513517 2.132567 12.16489
#> semi-Markov 0.0003750519 0.4750897 1.151195 1.533443 2.207250  8.73657
```

The semi-Markov hazard of dying rises steeply within an episode, so very
long episodes are rarer than in the Markov process. The longest observed
episode lasts 8.7 instead of 12.2.

### Grid width and `t_sojourn`

`t_sojourn` is evaluated at the end of the current interval of `cut`,
and the intervals do not start anew when a state is entered. The
simulation is exact for the resulting step function. As an approximation
of a hazard that changes continuously with the time in the state, it has
an error that depends on the grid width and on where in an interval the
state was entered. If the total hazard of leaving a state increases with
`t_sojourn`, the simulated sojourn times are too short on average.

Here is the probability of staying in the state for longer than
`horizon`, for subjects who enter at a grid point and inside an
interval:

``` r

horizon <- 3; entries <- c(0, 0.33)
p_stay <- function(by, entry, n = 20000) {
  s <- sim_pexp(~ log(0.05) + 0.8 * t_sojourn,
    data.frame(id = seq_len(n), t_entry = entry), cut = seq(0, 5, by = by))
  mean(s$tstop - s$tstart > horizon)
}
widths <- c(1, 0.5, 0.1)
tab <- t(sapply(entries, function(entry) sapply(widths, p_stay, entry = entry)))
dimnames(tab) <- list(paste("entry at", entries), paste("width", widths))
cbind(tab, continuous = exp(-0.05 * (exp(0.8 * horizon) - 1) / 0.8)) |> round(3)
#>               width 1 width 0.5 width 0.1 continuous
#> entry at 0      0.403     0.471     0.512      0.534
#> entry at 0.33   0.379     0.464     0.519      0.534
```

To see whether a grid is fine enough, simulate with half the grid width
and compare the results.

## Non-Markov: history dependence

A process whose hazards look further back than the current state and the
time spent in it is non-Markov. The history features make that a
one-line change.

``` r

relapsing <- sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.3) + 0.25 * n_visits_ill),
    transition("ill", "healthy",  ~ log(0.5)),
    transition("ill", "dead",     ~ log(0.03) + 0.1 * t_total_ill)),
  df, cut = seq(0, 20, by = 0.1), keep_history = TRUE)
```

Each episode of illness increases the hazard of the next one, and the
time spent ill in earlier episodes increases the hazard of dying.
`keep_history = TRUE` returns the feature values the hazards were
evaluated with, which is the ground truth of the data-generating
process:

``` r

head(relapsing[c("id", "episode", "from", "to", "tstart", "tstop",
                 "n_visits_ill", "t_total_ill")], 8)
#>   id episode    from      to      tstart       tstop n_visits_ill t_total_ill
#> 1  1       1 healthy     ill  0.00000000  0.03291322            0    0.000000
#> 2  1       2     ill healthy  0.03291322  1.35733501            1    0.000000
#> 3  1       3 healthy     ill  1.35733501  9.05773957            1    1.324422
#> 4  1       4     ill healthy  9.05773957 13.02852893            2    1.324422
#> 5  1       5 healthy     ill 13.02852893 15.30599610            2    5.295211
#> 6  1       6     ill healthy 15.30599610 15.65012826            3    5.295211
#> 7  1       7 healthy     ill 15.65012826 16.20716247            3    5.639343
#> 8  1       8     ill    dead 16.20716247 17.98380223            4    5.639343
```

The rate of becoming ill, by the number of previous illness episodes,
shows this dependence in the data:

``` r

healthy <- relapsing[relapsing$from == "healthy", ]
healthy$k <- healthy$n_visits_ill
tab <- do.call(rbind, lapply(sort(unique(healthy$k)), function(k) {
  d <- healthy[healthy$k == k, ]
  data.frame(n_visits_ill = k, episodes = nrow(d),
    rate = sum(d$to == "ill", na.rm = TRUE) / sum(d$tstop - d$tstart),
    implied = 0.3 * exp(0.25 * k))
}))
print(tab[tab$episodes > 30, ], digits = 3, row.names = FALSE)
#>  n_visits_ill episodes  rate implied
#>             0     2000 0.304   0.300
#>             1     1868 0.387   0.385
#>             2     1682 0.508   0.495
#>             3     1429 0.631   0.635
#>             4     1067 0.841   0.815
#>             5      747 1.011   1.047
#>             6      451 1.443   1.345
#>             7      257 1.757   1.726
#>             8      125 2.175   2.217
#>             9       57 2.485   2.846
#>            10       32 4.188   3.655
```

The empirical occurrence/exposure rates track `0.3 * exp(0.25 * k)`,
which is what the formula asked for.

## Why oracle features matter

In a simulation study the interesting question is usually whether a
method can *recover* a dependence of this kind from the observed
trajectories. Having the true feature values alongside the data
separates two failure modes: a model that cannot represent the
dependence, and a model that can but does not find it. Fitting with the
oracle features gives the ceiling against which a data-driven model is
measured.

## Where to go next

- [`vignette("censoring")`](https://survival-org.github.io/simpexp/articles/censoring.md)
  – how to simulate censoring that depends on covariates or on the state
  of the process.
- [`vignette("validation")`](https://survival-org.github.io/simpexp/articles/validation.md)
  – a Markov and a semi-Markov process simulated with **simpexp** and
  with `msm` and `gems`, and the same model fitted to both.
