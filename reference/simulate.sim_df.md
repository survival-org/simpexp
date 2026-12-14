# Simulate from a fitted specification

The standard generic for drawing new realisations, equivalent to handing
the object back to
[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
but following the convention of
[`stats::simulate()`](https://rdrr.io/r/stats/simulate.html) for `nsim`
and `seed`.

## Usage

``` r
# S3 method for class 'sim_df'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object:

  A `sim_df`, see
  [sim_df](https://survival-org.github.io/simpexp/reference/sim_df.md).

- nsim:

  Number of realisations to draw. With `nsim = 1` the realisation itself
  is returned, otherwise a list of them.

- seed:

  Passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  drawing; the previous RNG state is restored afterwards. The seed used
  is attached as the attribute `"seed"`.

- ...:

  Arguments of the stored specification to override, as for
  [`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md).

## Value

A `sim_df`, or a list of them when `nsim > 1`.

## See also

[sim_df](https://survival-org.github.io/simpexp/reference/sim_df.md),
[`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)

## Examples

``` r
sim <- sim_pexp(~ log(0.2) + 0.3 * x, data.frame(x = rnorm(100)),
  cut = seq(0, 10, by = 0.5))
reps <- simulate(sim, nsim = 3, seed = 1)
vapply(reps, function(d) mean(d$status), numeric(1))
#> [1] 0.85 0.87 0.88
```
