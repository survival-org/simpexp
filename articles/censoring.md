# Censoring

``` r

library(simpexp)
```

There are three kinds of censoring, and they are three different things,
not three settings of one option. Administrative censoring is a property
of the study window, independent random censoring is a second, unrelated
clock, and dependent censoring is part of the process that generates the
data. Only the third one changes what a correct estimator has to do,
which is why it is the one worth getting right in a simulation.

## Administrative censoring happens by itself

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

## Random censoring: cut the trajectories afterwards

If the censoring time is independent of everything in the process,
drawing it separately and cutting the trajectories is correct and
simple. That is what
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
does: it shortens the episode containing the censoring time and drops
everything after it.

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

Any distribution will do – pass the times directly, for instance for a
staggered end of follow-up:

``` r

add_censoring(sim, times = runif(nrow(df), 2, 10)) |> (\(d) mean(d$status))()
#> [1] 0.266
```

On a multi-state process the cut falls wherever the censoring time
lands, and the later episodes of that subject disappear:

``` r

msm_sim <- sim_pexp_msm(
  list(
    transition("healthy", "ill",  ~ log(0.4)),
    transition("ill", "healthy",  ~ log(0.6)),
    transition("ill", "dead",     ~ log(0.1))),
  data.frame(id = 1:500), cut = seq(0, 20, by = 0.1))

cens_msm <- add_censoring(msm_sim, rate = 0.1)
n_episodes <- function(d) {
  tb <- table(factor(table(d$id), levels = 1:6))
  setNames(as.integer(tb), paste0("n=", 1:6))
}
rbind(uncensored = n_episodes(msm_sim), censored = n_episodes(cens_msm))
#>            n=1 n=2 n=3 n=4 n=5 n=6
#> uncensored   0  56   1  42  12  62
#> censored    96  91  65  43  37  43
```

## Dependent censoring belongs in the process

If the censoring hazard depends on covariates or on the state of the
process, cutting afterwards is the wrong construction.
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
draws the censoring time from a distribution that knows nothing about
the subject, so no argument to it can produce a censoring time that
competes with the event: competition is a property of the hazards, not
of the marginal distribution of the times. The right construction is to
let censoring be what it is – another cause, drawn in competition with
the event.

Whether that censoring is benign or not is a property of the
**formula**, not of the row it produces. There is no label on an episode
that could say it, because a censoring state with a constant hazard,
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
with an exponential rate, and the end of the grid are the same thing
statistically. What can be read off a formula is which of the names the
simulator provides it uses, and that gives four cases:

| censoring hazard | depends on | consequence |
|----|----|----|
| `~ log(0.08)` | nothing | censoring is independent of everything |
| `~ log(0.08) + 0.05 * t` | time only | still independent of the subject |
| `~ log(0.08) + 0.5 * x` | covariates | dependent, and `x` is observed |
| `~ log(0.08) + 0.3 * n_visits_ill` | the subject’s own history | dependent on the path so far |

[`summary()`](https://rdrr.io/r/base/summary.html) reports this split
for every transition of a simulated object, so the classification does
not have to be kept in one’s head. Note what the last two cases are not:
this simulator draws each trajectory from that subject’s own covariates
and history, so it cannot make censoring depend on the unobserved
residual lifetime, and it cannot produce type II censoring, which needs
a stopping rule across subjects.

### A single event

With one event of interest, the process has two causes: the event and
loss to follow-up. That is
[`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
with a second formula, and the dependence on covariates goes into it
exactly as it would into any other hazard.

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

Frail subjects are twice as likely to have the event and three times as
likely to disappear before it. Naming `lost` in `censoring_states` is
what says that reaching it is not an event: those episodes come out with
`status = 0`, like the administratively censored ones. `to` still names
the cause, so the two kinds of censoring stay distinguishable – `lost`
for the ones the process censored, `NA` for the ones that ran out of
follow-up:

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
rates per group are the specification read back off the data:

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

What makes this worth simulating is that it breaks an estimator that
independent censoring leaves alone. The frail subjects leave early, so
the risk set drifts towards the low-risk group and a marginal
Kaplan-Meier curve is biased upwards. Replacing the dependent censoring
by independent censoring of the same average strength removes the bias,
and the event process is identical in both:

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

Read it against the standard errors. Expressed as deviations from the
truth in units of the standard error, the independent case fluctuates
around zero, while the dependent case drifts away monotonically and
reaches several standard errors by `t = 6`:

``` r

z <- rbind(
  dependent   = (km_d$surv - sapply(tt, S_true)) / km_d$std.err,
  independent = (km_i$surv - sapply(tt, S_true)) / km_i$std.err)
round(`colnames<-`(z, paste0("t=", tt)), 2)
#>               t=1  t=2   t=4   t=6
#> dependent    0.51 2.81  4.53  6.54
#> independent -0.25 0.03 -0.98 -1.94
```

The bias is not a defect of Kaplan-Meier, it is the price of ignoring
`frail`. Conditioning on it is enough to repair the estimate, because
the censoring is dependent only through that covariate:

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

That is the pair of comparisons a simulation study of dependent
censoring needs: one sample where the censoring mechanism is benign, one
where it is not, and the same event process underneath both.

### A multi-state process

The construction generalises without a new idea: censoring is a
transition like any other, competing with the transitions out of
whichever state the subject currently occupies. Its hazard may therefore
depend on the state as well as on covariates, which is what makes the
multi-state case more than a relabelling.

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

The censoring time now comes out of the process: it is more than twice
as likely while ill, and it depends on `x`. That dependence is visible
in the data:

``` r

drop_rate <- function(d, state) {
  e <- d[d$from == state, ]
  sum(e$to == "dropout", na.rm = TRUE) / sum(e$tstop - e$tstart)
}
c(healthy = drop_rate(dep_msm, "healthy"), ill = drop_rate(dep_msm, "ill"))
#>    healthy        ill 
#> 0.08322408 0.19449570
```

What those rates are is worth being careful about. An
occurrence/exposure rate weights each subject by the time it
contributes, so it estimates the *exposure-weighted* mean of
`exp(0.5 * x)`, not the mean over subjects. Under dependent censoring
the two differ, and in a direction the mechanism dictates: the subjects
with the largest `x` drop out first, so they contribute least exposure
and the observed rate sits below the average over subjects.

``` r

ew <- function(d, state) {
  e <- d[d$from == state, ]
  sum(exp(0.5 * e$x) * (e$tstop - e$tstart)) / sum(e$tstop - e$tstart)
}
rbind(
  `exposure-weighted` = c(healthy = 0.08, ill = 0.20) *
    c(ew(dep_msm, "healthy"), ew(dep_msm, "ill")),
  `averaged over subjects` = c(healthy = 0.08, ill = 0.20) * exp(0.5^2 / 2))
#>                           healthy       ill
#> exposure-weighted      0.08675304 0.1978212
#> averaged over subjects 0.09065188 0.2266297
```

The exposure-weighted column is the one the observed rates follow, to
within a few percent, while the average over subjects overstates the
`ill` rate by roughly 15%. That gap is the same selection that bent the
Kaplan-Meier estimate in the single-event case, showing up here in a
descriptive statistic.

`censoring_states` is what distinguishes `dropout` from an ordinary
absorbing state. Both end the trajectory, but only the censoring state
ends it without an event, and `dead` – a terminal state that was not
declared as censoring – keeps `status = 1`:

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

[`summary()`](https://rdrr.io/r/base/summary.html) puts the pieces
together – what was realised, where the censoring came from, and what
each hazard depends on:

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

- **administrative** – set the end of `cut`; nothing else to do.
- **independent random** –
  [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md).
- **depends on covariates or state** – a further cause or transition,
  named in `censoring_states`.

Only the third kind changes what a correct estimator must do, which is
exactly why it should not be faked by the first two.
