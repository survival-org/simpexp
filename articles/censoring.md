# Censoring

``` r

library(simpexp)
```

This article covers three kinds of censoring: administrative censoring
at the end of the study, random censoring that is independent of the
process, and dependent censoring. Here, *dependent* means that the
censoring hazard depends on covariates or on the state or history of the
process. Estimators that ignore these variables can be biased if the
variables also affect the event hazards.

## Administrative censoring

The last value of `cut` is the end of follow-up. Whoever has not had an
event by then gets `status = 0` and `to = NA`.

``` r

df  <- data.frame(x = rnorm(2000))
sim <- sim_pexp(~ log(0.05) + 0.3 * x, df, cut = seq(0, 10, by = 0.1))
table(status = sim$status)
#> status
#>    0    1 
#> 1191  809
range(sim$tstop[sim$status == 0])
#> [1] 10 10
```

## Independent random censoring

A censoring time that is independent of the process can be drawn
separately and applied to the simulated trajectories.
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
does this: it shortens the episode containing the censoring time and
drops everything after it.

``` r

cens <- add_censoring(sim, rate = 0.15, keep_censoring_time = TRUE)
head(cens[c("id", "tstart", "tstop", "status", "censoring_time")], 5)
#>   id tstart        tstop status censoring_time
#> 1  1      0 2.9104729711      0   2.910473e+00
#> 2  2      0 0.9966957476      0   9.966957e-01
#> 3  3      0 0.0004771062      0   4.771062e-04
#> 4  4      0 5.6387400624      0   5.638740e+00
#> 5  5      0 4.7712454998      1   1.257624e+01
mean(cens$status)
#> [1] 0.2175
```

Censoring times from any other distribution can be passed directly, for
instance for a staggered end of follow-up:

``` r

add_censoring(sim, times = runif(nrow(df), 2, 10)) |> (\(d) mean(d$status))()
#> [1] 0.266
```

In a multi-state process, the episode that contains the censoring time
is shortened and the later episodes of that subject are removed:

``` r

msm_sim <- sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.4)),
    transition("ill", "healthy",  ~ log(0.6)),
    transition("ill", "dead",     ~ log(0.1))),
  data.frame(id = 1:500), cut = seq(0, 20, by = 0.1))

cens_msm <- add_censoring(msm_sim, rate = 0.1)
n_episodes <- function(d) {
  n <- pmin(table(d$id), 7)
  setNames(tabulate(n, 7), c(paste0("n=", 1:6), "n>6"))
}
rbind(`administrative only` = n_episodes(msm_sim),
  `with add_censoring()` = n_episodes(cens_msm))
#>                      n=1 n=2 n=3 n=4 n=5 n=6 n>6
#> administrative only    0  56   1  42  12  62 327
#> with add_censoring()  96  91  65  43  37  43 125
```

## Dependent censoring

With its `rate` argument,
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
draws all censoring times from the same exponential distribution, so
they do not depend on the subject. Censoring times that depend on
baseline covariates can be computed by the user and passed as `times`. A
more general way is to simulate censoring as another cause or transition
that competes with the event: its hazard then has its own formula, which
can also use the current state and the history of the process, and `to`
records which episodes it ended.

The formula shows what the censoring hazard depends on:

| censoring hazard | depends on | censoring is independent of the event process |
|----|----|----|
| `~ log(0.08)` | nothing | yes |
| `~ log(0.08) + 0.05 * t` | time since the origin | yes |
| `~ log(0.08) + 0.5 * x` | covariates | given `x` |
| `~ log(0.08) + 0.3 * n_visits_ill` | the subject’s history | no |

In a multi-state process, the first two rows require the same censoring
hazard in every state; with different hazards, censoring depends on the
state. `t_sojourn` and `t_entry` also depend on the subject’s history,
because they depend on when the current state was entered.
[`summary()`](https://rdrr.io/r/base/summary.html) lists the variables
used in each hazard formula. It looks at one formula at a time, so it
does not detect censoring hazards that differ between states, and it
cannot tell what a lookup such as `z[cbind(id, interval)]` depends on.

For a single event, the event and censoring times are independent given
the covariates used in the formulas. In a multi-state process, the
censoring hazard at any time depends only on the covariates and the
state and history up to that time, not on the future of the process. To
simulate informative censoring, let both hazards depend on a shared
variable and leave that variable out of the analysis. A censoring
transition cannot represent type II censoring, which needs a stopping
rule across subjects.

### A single event

With one event of interest, the process has two causes, the event and
loss to follow-up, and is simulated with
[`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md):

``` r

n    <- 10000
grid <- seq(0, 10, by = 0.1)
dat <- data.frame(id = 1:n, frail = rbinom(n, 1, 0.5))

dep <- sim_pexp_cr(
  list(event = ~ log(0.10) + 1.0 * frail,
       lost  = ~ log(0.08) + 1.2 * frail),
  dat, cut = grid, censoring_states = "lost")
table(to = dep$to, status = dep$status, useNA = "ifany")
#>        status
#> to         0    1
#>   0        0    0
#>   event    0 4813
#>   lost  4356    0
#>   <NA>   831    0
```

For frail subjects, the event hazard is multiplied by `exp(1)` (about
2.7) and the hazard of loss to follow-up by `exp(1.2)` (about 3.3).
Because `lost` is named in `censoring_states`, its episodes get
`status = 0`, like the administratively censored ones. `to`
distinguishes the two: it is `lost` for loss to follow-up and `NA` for
administrative censoring.

``` r

head(dep[c("id", "tstart", "tstop", "to", "status", "frail")], 4)
#>   id tstart    tstop    to status frail
#> 1  1      0 6.022719  lost      0     0
#> 2  2      0 5.667315 event      1     0
#> 3  3      0 0.573474  lost      0     0
#> 4  4      0 1.063589  lost      0     1
c(events = mean(dep$status), administrative = mean(is.na(dep$to)))
#>         events administrative 
#>         0.4813         0.0831
```

Both hazards are constant within each group, so the occurrence/exposure
rates per group estimate them:

``` r

oe <- function(d, cause) sum(d$to == cause, na.rm = TRUE) / sum(d$tstop - d$tstart)
do.call(rbind, lapply(0:1, function(k) {
  e <- dep[dep$frail == k, ]
  data.frame(frail = k,
    event = oe(e, "event"), event_truth = 0.10 * exp(1.0 * k),
    lost  = oe(e, "lost"),  lost_truth  = 0.08 * exp(1.2 * k))
})) |> print(digits = 3, row.names = FALSE)
#>  frail event event_truth  lost lost_truth
#>      0 0.101       0.100 0.081      0.080
#>      1 0.274       0.272 0.276      0.266
```

This censoring biases the marginal Kaplan-Meier estimator. Frail
subjects are censored earlier, so the risk set contains too many
low-risk subjects and the estimated survival curve is biased upwards.
For comparison, the same event process is simulated with independent
censoring whose rate is the mean of the subjects’ dropout hazards:

``` r

library(survival)

indep <- add_censoring(sim_pexp(~ log(0.10) + 1.0 * frail, dat, cut = grid),
  rate = 0.08 * mean(exp(1.2 * dat$frail)))

S_true <- function(t) mean(exp(-0.10 * exp(1.0 * dat$frail) * t))
tt     <- c(1, 2, 4, 6)
km_d   <- summary(survfit(Surv(tstop, status) ~ 1, data = dep), times = tt)
km_i   <- summary(survfit(Surv(tstop, status) ~ 1, data = indep), times = tt)

round(cbind(t = tt, truth = sapply(tt, S_true),
  dependent = km_d$surv, se = km_d$std.err,
  independent = km_i$surv, se = km_i$std.err), 4)
#>      t  truth dependent     se independent     se
#> [1,] 1 0.8342    0.8362 0.0039      0.8332 0.0039
#> [2,] 2 0.7009    0.7147 0.0049      0.7011 0.0050
#> [3,] 4 0.5055    0.5323 0.0059      0.4996 0.0061
#> [4,] 6 0.3741    0.4153 0.0063      0.3615 0.0065
```

In units of the standard error, the deviations from the truth are:

``` r

z <- rbind(
  dependent   = (km_d$surv - sapply(tt, S_true)) / km_d$std.err,
  independent = (km_i$surv - sapply(tt, S_true)) / km_i$std.err)
round(`colnames<-`(z, paste0("t=", tt)), 2)
#>               t=1  t=2   t=4   t=6
#> dependent    0.51 2.81  4.53  6.54
#> independent -0.25 0.03 -0.98 -1.94
```

Under dependent censoring they grow over time and reach 6.5 standard
errors at *t* = 6; under independent censoring the largest absolute
deviation is 1.9 standard errors.

Censoring depends on the event process only through `frail`, so it is
independent within each group, and the Kaplan-Meier estimator stratified
by `frail` is close to the true survival function of each group.
Averaging the two curves with the group proportions as weights would
give an estimate of marginal survival.

``` r

km_g <- survfit(Surv(tstop, status) ~ frail, data = dep)
s    <- summary(km_g, times = c(2, 4, 6))
data.frame(strata = s$strata, t = s$time, km = round(s$surv, 4),
  truth = round(exp(-0.10 * exp(1.0 * rep(0:1, each = 3)) * s$time), 4)) |>
  print(row.names = FALSE)
#>   strata t     km  truth
#>  frail=0 2 0.8202 0.8187
#>  frail=0 4 0.6682 0.6703
#>  frail=0 6 0.5443 0.5488
#>  frail=1 2 0.5844 0.5806
#>  frail=1 4 0.3321 0.3371
#>  frail=1 6 0.1987 0.1957
```

### A multi-state process

In a multi-state process, censoring is a transition that competes with
the other transitions out of the current state. Its hazard may therefore
depend on the state as well as on covariates:

``` r

dep_msm <- sim_pexp_msm(
  list(
    transition("healthy", "ill",     ~ log(0.3)),
    transition("healthy", "dropout", ~ log(0.08) + 0.5 * x),
    transition("ill",     "dead",    ~ log(0.15)),
    transition("ill",     "dropout", ~ log(0.20) + 0.5 * x)),
  data.frame(id = 1:3000, x = rnorm(3000)),
  cut = seq(0, 10, by = 0.1),
  censoring_states = "dropout")

table(dep_msm$to, useNA = "ifany")
#> 
#> healthy     ill dropout    dead    <NA> 
#>       0    2308    1777     922     301
```

For a given `x`, the dropout hazard is 2.5 times as high while ill as
while healthy. The observed dropout rates also differ between the
states:

``` r

drop_rate <- function(d, state) {
  e <- d[d$from == state, ]
  sum(e$to == "dropout", na.rm = TRUE) / sum(e$tstop - e$tstart)
}
observed <- c(healthy = drop_rate(dep_msm, "healthy"), ill = drop_rate(dep_msm, "ill"))
observed
#>    healthy        ill 
#> 0.08322408 0.19449570
```

An occurrence/exposure rate weights each subject by its time at risk, so
here it estimates the baseline rate times the *exposure-weighted* mean
of `exp(0.5 * x)`. Subjects with larger `x` tend to drop out earlier, so
they are less likely to reach `ill` and contribute less time at risk,
and this mean is smaller than the mean over the baseline distribution of
`x`:

``` r

ew <- function(d, state) {
  e <- d[d$from == state, ]
  sum(exp(0.5 * e$x) * (e$tstop - e$tstart)) / sum(e$tstop - e$tstart)
}
expected <- rbind(
  `exposure-weighted` = c(healthy = 0.08, ill = 0.20) *
    c(ew(dep_msm, "healthy"), ew(dep_msm, "ill")),
  `baseline distribution` = c(healthy = 0.08, ill = 0.20) * exp(0.5^2 / 2))
expected
#>                          healthy       ill
#> exposure-weighted     0.08675304 0.1978212
#> baseline distribution 0.09065188 0.2266297
```

The observed rates differ from the exposure-weighted row by at most
4.1%, while the mean over the baseline distribution is 15% above the
exposure-weighted value for `ill`.

Both `dropout` and `dead` end the trajectory. Entering `dropout` gives
`status = 0` because it is named in `censoring_states`; entering `dead`
gives `status = 1`:

``` r

table(to = dep_msm$to, status = dep_msm$status, useNA = "ifany")
#>          status
#> to           0    1
#>   healthy    0    0
#>   ill        0 2308
#>   dropout 1777    0
#>   dead       0  922
#>   <NA>     301    0
```

[`summary()`](https://rdrr.io/r/base/summary.html) reports the realised
transitions, the sources of censoring, and what each hazard depends on:

``` r

summary(dep_msm)
#> Simulated event histories: 3000 subjects, 5308 episodes
#> States: healthy, ill, dropout, dead
#> Time grid: [0, 10] in 100 intervals
#> 
#> Realised transitions
#>   healthy->ill                   2308
#>   healthy->dropout                641   (censoring)
#>   ill->dead                       922
#>   ill->dropout                   1136   (censoring)
#> 
#> Outcomes
#>   events                            3230
#>   censored at the end of the grid    301
#>   censored into 'dropout'           1777
#> 
#> Event transitions are Markov.
#> What each hazard depends on:
#>   healthy->ill                 nothing
#>   healthy->dropout             covariates  covariates: x
#>   ill->dead                    nothing
#>   ill->dropout                 covariates  covariates: x
#> 
#> Read as what the hazards were written in terms of, not as a claim
#> about informativeness: this simulator draws each trajectory from its own
#> covariates and history, so it cannot make censoring depend on the
#> unobserved residual lifetime, and it cannot produce type II censoring,
#> which needs a stopping rule across subjects.
```

## Which one to use

- Administrative censoring: set the last value of `cut` to the end of
  follow-up.
- Independent random censoring: use
  [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md).
- Censoring that depends on covariates, state or history: add a cause or
  transition and name it in `censoring_states`.
