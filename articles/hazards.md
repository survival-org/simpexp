# Specifying hazards

``` r

library(simpexp)
```

[`vignette("simpexp")`](https://survival-org.github.io/simpexp/articles/simpexp.md)
builds a process up from a single event to a multi-state model. This
article stays on the first rung of that ladder – one event, one episode
per subject – and works through what the *hazard* of that event may look
like. The four shapes below are the ones that applied models are
actually made of: a non-linear covariate effect, an effect that changes
over follow-up, a baseline that differs between strata, and a covariate
that changes value during follow-up.

None of them is a feature of the simulator. The right-hand side of the
formula is evaluated as ordinary R code on the interval-expanded data –
one row per subject and interval of `cut`, with the covariates of `data`
and the variables of
[`?time_scales`](https://survival-org.github.io/simpexp/reference/time_scales.md)
in scope – and whatever that expression returns is taken as the
log-hazard on that interval. So the question is never “does simpexp
support this”, it is “can I write it down as a function of the columns
that are in scope”.

## Fitting back, as the check

Every section below ends by estimating what was simulated. The hazards
are piecewise constant on the intervals of `cut` and are evaluated at
the right-hand end of each interval, which is the convention under which
piecewise exponential additive models are fitted, so the model and the
specification refer to the same quantity. The expansion is the same in
all four cases and is worth defining once.

``` r

# one row per subject and interval still at risk, with log exposure as offset
ped <- function(sim, cut) {
  lo <- cut[-length(cut)]
  hi <- cut[-1L]
  do.call(rbind, lapply(seq_along(lo), function(j) {
    d <- sim[sim$tstop > lo[j], , drop = FALSE]
    d$tend       <- hi[j]
    d$interval   <- j
    d$offset     <- log(pmin(d$tstop, hi[j]) - lo[j])
    d$ped_status <- as.integer(d$status == 1L & d$tstop <= hi[j])
    d
  }))
}
```

## 1. Non-linear covariate effects

A non-linear effect is written as a non-linear function of the
covariate. There is nothing to declare and nothing to switch on.

``` r

cut <- seq(0, 10, by = 0.5)
f   <- function(x) 0.8 * sin(x)

df  <- data.frame(x = runif(3000, -3, 3))
sim <- sim_pexp(~ log(0.08) + f(x), df, cut = cut)
mean(sim$status)
#> [1] 0.5666667
```

A smooth term recovers `f` up to the additive constant that a centred
smooth cannot identify, so truth and estimate are compared after
centring both.

``` r

library(mgcv)
p   <- ped(sim, cut)
fit <- gam(ped_status ~ s(x), offset = offset, family = poisson(), data = p)

x0  <- seq(-3, 3, length.out = 200)
est <- predict(fit, data.frame(x = x0, offset = 0))
plot(x0, est - mean(est), type = "l", lwd = 2, col = "steelblue",
  xlab = "x", ylab = "centred log-hazard contribution")
lines(x0, f(x0) - mean(f(x0)), lwd = 2, lty = 2)
legend("topright", c("estimated", "truth"), lwd = 2, lty = c(1, 2),
  col = c("steelblue", "black"), bty = "n")
```

![Estimated smooth effect of x against the simulated
truth](hazards_files/figure-html/unnamed-chunk-4-1.png)

The same holds for a covariate that enters through a basis rather than a
closed form; the formula may call any function that is visible from the
environment in which it was written.

## 2. Time-varying effects

An effect that changes over follow-up is an interaction with a time
scale. Here the treatment effect starts at `0.9` and wears off, crossing
zero at `t = 6`:

``` r

dft <- data.frame(trt = rbinom(4000, 1, 0.5))
tvc <- sim_pexp(~ log(0.1) + 0.1 * t + (0.9 - 0.15 * t) * trt, dft, cut = cut)
mean(tvc$status)
#> [1] 0.8385
```

Note which time scale is used. `t` is an alias of `tend`, the end of the
current interval, so the effect is the one that a model evaluating the
hazard at interval ends will estimate. Fitting a smooth interaction
gives it back:

``` r

pt  <- ped(tvc, cut)
ftv <- gam(ped_status ~ s(tend) + s(tend, by = trt), offset = offset,
  family = poisson(), data = pt)

nd  <- data.frame(tend = c(1, 3, 5, 7, 9), trt = 1, offset = 0)
X   <- predict(ftv, nd, type = "lpmatrix")
j   <- grepl("trt", colnames(X))
cbind(t = nd$tend, truth = 0.9 - 0.15 * nd$tend,
  estimate = drop(X[, j] %*% coef(ftv)[j]))
#>   t truth   estimate
#> 1 1  0.75  0.7925594
#> 2 3  0.45  0.4649351
#> 3 5  0.15  0.1373339
#> 4 7 -0.15 -0.1902492
#> 5 9 -0.45 -0.5178159
```

## 3. Stratification

A stratified baseline is a baseline hazard per group, with no functional
form imposed across groups. `interval` is the index of the current
interval of `cut`, so a matrix of rates indexed by group and interval
*is* the specification – no closed form is needed at all.

``` r

cut_s <- seq(0, 10, by = 1)
rates <- rbind(
  a = c(0.05, 0.07, 0.10, 0.14, 0.18, 0.18, 0.14, 0.10, 0.07, 0.05),
  b = c(0.25, 0.20, 0.15, 0.10, 0.07, 0.07, 0.10, 0.15, 0.20, 0.25))

dfs <- data.frame(grp = factor(sample(c("a", "b"), 6000, TRUE)))
str <- sim_pexp(~ log(rates[cbind(grp, interval)]), dfs, cut = cut_s)
table(str$grp, str$status)
#>    
#>        0    1
#>   a  995 2008
#>   b  589 2408
```

The rows of `rates` are matched by the integer codes of the factor, so
the order of its levels is the order of the rows. Occurrence/exposure
rates per group and interval are the non-parametric estimate of exactly
what went in:

``` r

ps  <- ped(str, cut_s)
obs <- with(ps, tapply(ped_status, list(grp, interval), sum) /
                tapply(exp(offset), list(grp, interval), sum))
round(rbind(`a truth` = rates["a", ], `a estimate` = obs["a", ]), 3)
#>                1     2     3     4     5     6    7     8     9    10
#> a truth    0.050 0.070 0.100 0.140 0.180 0.180 0.14 0.100 0.070 0.050
#> a estimate 0.057 0.066 0.096 0.139 0.185 0.188 0.15 0.103 0.077 0.043
round(rbind(`b truth` = rates["b", ], `b estimate` = obs["b", ]), 3)
#>               1     2     3     4     5     6     7     8     9    10
#> b truth    0.25 0.200 0.150 0.100 0.070 0.070 0.100 0.150 0.200 0.250
#> b estimate 0.26 0.209 0.154 0.104 0.074 0.063 0.093 0.159 0.233 0.275
```

The two baselines cross, which no proportional-hazards specification
between the groups could produce. That is the point of stratifying
rather than adding a group main effect.

## 4. Time-dependent covariates

A covariate whose value changes during follow-up is read inside the
formula, by subject and interval. The hazard is evaluated once per
interval, and a piecewise constant covariate on the same grid is
constant exactly there, so the two line up without approximation.

``` r

cut_z <- seq(0, 10, by = 1)
n     <- 3000
z     <- matrix(rnorm(n * (length(cut_z) - 1L)), nrow = n)   # subject x interval

dfz <- data.frame(id = seq_len(n))
tdc <- sim_pexp(~ log(0.15) + 0.8 * z[cbind(id, interval)], dfz, cut = cut_z)
mean(tdc$status)
#> [1] 0.8483333
```

`id` is the subject identifier of `data`, added by the simulator when
`data` has no such column; supplying it explicitly, as here, is what
makes the row index of `z` meaningful. To fit the effect back, the same
lookup reconstructs the covariate on the expanded data:

``` r

pz    <- ped(tdc, cut_z)
pz$z  <- z[cbind(pz$id, pz$interval)]
fz    <- glm(ped_status ~ z, offset = offset, family = poisson(), data = pz)
cbind(truth = c(log(0.15), 0.8), estimate = coef(fz), confint.default(fz))
#>                truth  estimate      2.5 %     97.5 %
#> (Intercept) -1.89712 -1.906944 -1.9540885 -1.8597992
#> z            0.80000  0.783096  0.7430477  0.8231443
```

A covariate given as a function of time rather than as a table is
written the same way:

``` r

dose  <- function(t) pmin(t, 4) / 4            # ramps up, then plateaus
sim_pexp(~ log(0.05) + 1.2 * dose(t), data.frame(id = 1:500), cut = cut_z) |>
  (\(d) mean(d$status))()
#> [1] 0.74
```

Two things are worth keeping in mind. The covariate is only ever seen at
the resolution of `cut`, so a covariate that moves faster than the grid
needs a finer grid – the grid is part of the model. And a covariate
whose future values depend on the process itself is no longer an
external covariate; expressing that dependence is what the history
features of
[`vignette("time-scales")`](https://survival-org.github.io/simpexp/articles/time-scales.md)
are for.

## Where to go next

- [`vignette("simpexp")`](https://survival-org.github.io/simpexp/articles/simpexp.md)
  – the ladder from a single event to a multi-state process.
- [`vignette("time-scales")`](https://survival-org.github.io/simpexp/articles/time-scales.md)
  – which time scale a hazard may look back at, and how that decides
  whether a multi-state process is Markov, semi-Markov or non-Markov.
- [`vignette("censoring")`](https://survival-org.github.io/simpexp/articles/censoring.md)
  – administrative, random and dependent censoring.
- [`vignette("validation")`](https://survival-org.github.io/simpexp/articles/validation.md)
  – the same specifications simulated with other packages and fitted
  with the same model.
