# Simulate event histories from piecewise exponential hazards

`sim_pexp()` simulates single-event data, `sim_pexp_cr()` competing
risks and `sim_pexp_msm()` general multi-state processes, including
recurrent states. All three share one engine and one output format; they
differ only in how the process is specified.

## Usage

``` r
sim_pexp(formula, data, cut, origin = "0", keep_history = FALSE)

sim_pexp_cr(
  formulas,
  data,
  cut,
  origin = "0",
  censoring_states = character(),
  keep_history = FALSE
)

sim_pexp_msm(
  transitions,
  data,
  cut,
  terminal_states = NULL,
  censoring_states = character(),
  max_transitions = 100L,
  keep_history = FALSE
)
```

## Arguments

- formula:

  One-sided formula for the log-hazard (single event), or a `sim_df` to
  simulate from again.

- data:

  A data frame of subjects, one row each. A column `id` is added if
  absent. Optional columns `from` (initial state) and `t_entry` (time of
  entry into that state) allow starting subjects in different states or
  at different times.

- cut:

  Time grid on which the hazards are piecewise constant. Must start at
  0; its last value is the end of follow-up and therefore the time of
  administrative censoring.

- origin:

  Label of the initial state (single event and competing risks).

- keep_history:

  Append the history features that the hazards were evaluated with (see
  [time_scales](https://survival-org.github.io/simpexp/reference/time_scales.md))
  to the returned episodes. They are the ground truth of the
  data-generating process and are what a model would have to recover, so
  they are useful as oracle features in a simulation study.

- formulas:

  A list of one-sided formulas, one per competing cause. Names are used
  as the cause labels, otherwise causes are numbered. May also be a
  `sim_df`, as for `formula`.

- censoring_states:

  States that end a trajectory with `status = 0`, i.e. that encode
  censoring as a competing event. This is how censoring that depends on
  covariates or on the state of the process is expressed; see
  [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
  for censoring applied after the fact. `to` still names the state that
  was entered, which is what tells several censoring states apart and
  what distinguishes a censoring state from an ordinary terminal state;
  `to = NA` keeps its meaning of follow-up having run out. Available for
  competing risks and multi-state processes. `sim_pexp()` has no such
  argument: one formula is one target state, so there would be nothing
  for a censoring state to compete with. Names are checked against the
  states of the transitions, as for `terminal_states`.

- transitions:

  A list of
  [`transition()`](https://survival-org.github.io/simpexp/reference/transition.md)
  objects, or of `list(from, to, formula)`. May also be a `sim_df`, as
  for `formula`.

- terminal_states:

  States that end a trajectory. Defaults to all states that have no
  outgoing transition. Every name must be a state that some transition
  mentions; a name that matches none is an error rather than a silently
  ineffective argument.

- max_transitions:

  Guard against processes that never reach a terminal state; a warning
  is issued if it is hit.

## Value

A data frame with one row per episode and the columns `id`, `episode`,
`from`, `to`, `tstart`, `tstop`, `status`, `transition`, plus the
columns of `data`. `status = 0` marks an episode that ended without a
transition, i.e. censoring, and then `to` is `NA`.

## Details

Hazards are piecewise constant on the grid `cut`, which makes the
simulation exact: waiting times are drawn by inverting the cumulative
hazard in closed form, and when several transitions compete, the
realised one is drawn with probabilities proportional to the
transition-specific hazards within the interval in which the event
falls. The grid is therefore part of the model, not a numerical tuning
parameter: a hazard that varies quickly needs a fine grid to be
represented faithfully.

## Simulating again from a simulated object

The returned object carries its own specification (see
[sim_df](https://survival-org.github.io/simpexp/reference/sim_df.md)),
so passing it back in place of the process draws a new realisation from
the same data-generating process: `sim_pexp(sim)` keeps the same
subjects and redraws their histories, and `sim_pexp(sim, data = new_df)`
applies the same hazards to new subjects, checked against the covariates
the hazards use. Any further argument written in the call replaces the
stored one, so a scenario can be varied –
`sim_pexp(sim, cut = finer_grid)` – without rebuilding it; the process
itself is not overridable this way. Censoring added by
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
is part of what was recorded and is applied again.

All three functions accept such an object and all three hand it to the
same regenerator, so an object from `sim_pexp_msm()` passed to
`sim_pexp()` still regenerates the full multi-state process.
[`simulate()`](https://rdrr.io/r/stats/simulate.html) is the same
operation under the standard generic, with `nsim` and `seed`.

## See also

[sim_df](https://survival-org.github.io/simpexp/reference/sim_df.md) for
the returned object, its [`print()`](https://rdrr.io/r/base/print.html)
and [`summary()`](https://rdrr.io/r/base/summary.html) methods and the
specification it carries,
[time_scales](https://survival-org.github.io/simpexp/reference/time_scales.md)
for what a hazard formula may depend on,
[`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
for censoring that is not administrative.

## Examples

``` r
df <- data.frame(x = rnorm(50))

# single event, hazard increasing in time
sim_pexp(~ log(0.1) + 0.05 * t + 0.3 * x, df, cut = seq(0, 10, by = 0.1)) |> head()
#> # A sim_df: 6 × 9
#> # states: 0, 1  |  transitions: 1  |  grid: [0, 10], 100 intervals
#>   id episode from   to tstart     tstop status transition           x
#> 1  1       1    0    1      0  2.068375      1       0->1  1.45391292
#> 2  2       1    0    1      0  4.619975      1       0->1 -0.08591198
#> 3  3       1    0    1      0  3.213689      1       0->1 -0.61756875
#> 4  4       1    0 <NA>      0 10.000000      0       <NA> -0.21826025
#> 5  5       1    0 <NA>      0 10.000000      0       <NA> -1.32600521
#> 6  6       1    0    1      0  1.959184      1       0->1 -2.36220890

# competing risks
sim_pexp_cr(list(relapse = ~ log(0.1) + 0.3 * x, death = ~ log(0.05)),
  df, cut = seq(0, 10, by = 0.1)) |> head()
#> # A sim_df: 6 × 9
#> # states: 0, relapse, death  |  transitions: 2  |  grid: [0, 10], 100 intervals
#>   id episode from      to tstart       tstop status transition           x
#> 1  1       1    0 relapse      0  2.43332321      1 0->relapse  1.45391292
#> 2  2       1    0 relapse      0  4.38024771      1 0->relapse -0.08591198
#> 3  3       1    0   death      0  0.08938149      1   0->death -0.61756875
#> 4  4       1    0    <NA>      0 10.00000000      0       <NA> -0.21826025
#> 5  5       1    0   death      0  6.41159345      1   0->death -1.32600521
#> 6  6       1    0   death      0  3.54551243      1   0->death -2.36220890

# illness-death with recovery; the hazard of dying while ill grows with the
# time already spent being ill, which makes the process non-Markov
sim_pexp_msm(
  list(
    transition("healthy", "ill",     ~ log(0.4) + 0.3 * x),
    transition("healthy", "dead",    ~ log(0.02)),
    transition("ill",     "healthy", ~ log(0.8) - 0.25 * t_sojourn),
    transition("ill",     "dead",    ~ log(0.05) + 0.15 * t_sojourn)
  ),
  df, cut = seq(0, 10, by = 0.1)) |> head()
#> # A sim_df: 6 × 9
#> # states: healthy, ill, dead  |  transitions: 4  |  grid: [0, 10], 100 intervals
#>   id episode    from      to   tstart     tstop status   transition           x
#> 1  1       1 healthy     ill 0.000000  3.637809      1 healthy->ill  1.45391292
#> 2  1       2     ill healthy 3.637809  9.088027      1 ill->healthy  1.45391292
#> 3  1       3 healthy    <NA> 9.088027 10.000000      0         <NA>  1.45391292
#> 4  2       1 healthy     ill 0.000000  2.350541      1 healthy->ill -0.08591198
#> 5  2       2     ill healthy 2.350541  2.781645      1 ill->healthy -0.08591198
#> 6  2       3 healthy     ill 2.781645  4.106350      1 healthy->ill -0.08591198
```
