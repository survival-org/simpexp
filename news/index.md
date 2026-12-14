# Changelog

## simpexp 0.0.0.9000

- First version.
  [`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md),
  [`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  and
  [`sim_pexp_msm()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  simulate single-event, competing-risks and multi-state histories from
  hazards that are piecewise constant on a time grid,
  [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
  adds censoring on top.
- The hazard of each transition is given as a formula and may use the
  time scales and history features the simulator maintains, so Markov,
  semi-Markov and history-dependent processes are all expressed the same
  way. The index of the current interval is available as `interval`, so
  a hazard given as one rate per interval needs no closed form.
- Five vignettes: getting started, specifying hazards, time scales,
  censoring, and a validation study against `msm`, `simsurv` and `gems`.
- An episode that enters a state named in `censoring_states` now gets
  `status = 0`, as documented; it used to get `status = 1`, which made
  every downstream use of `status` as an event indicator count censoring
  as an event and inflate estimated hazards. `to` is unchanged and still
  names the state, so several censoring states remain distinguishable
  and `to = NA` still means that follow-up ran out. `status == 0`
  therefore no longer implies that `to` is missing.
- The returned object carries the specification it was simulated from in
  the attribute `"simpexp"`: the transitions with their formulas, the
  time grid, the origin, the terminal and censoring states,
  `max_transitions`, `keep_history`, the per-subject input data, and
  what
  [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
  used. Row subsetting and
  [`rbind()`](https://rdrr.io/r/base/cbind.html) keep it; selecting
  columns drops it.
- [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
  can be called repeatedly, and every step is applied again when
  simulating from the result. Given times are reused by `id`, and
  `times` given as a function is called again.
- [`summary()`](https://rdrr.io/r/base/summary.html) reports a hazard
  that uses `t_sojourn` or `t_entry` as depending on the subject’s
  history.
- A subject may enter exactly at a value of `cut` when a hazard uses,
  for example, `log(t_sojourn)`; this used to be an error.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for the
  result. [`print()`](https://rdrr.io/r/base/print.html) is compact at
  any size; [`summary()`](https://rdrr.io/r/base/summary.html) reports
  the realised transitions, the events and censoring by source, and –
  read off the formulas with
  [`all.vars()`](https://rdrr.io/r/base/allnames.html) – whether the
  process is Markov, semi-Markov or non-Markov and what each hazard
  depends on (nothing, time, covariates, or the subject’s own history).
- Passing a simulated object back to
  [`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md),
  [`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  or
  [`sim_pexp_msm()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  draws a new realisation from the stored specification, with the same
  subjects or with new ones via `data`; any other argument written in
  the call replaces the stored one.
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) is the same
  operation under the standard generic, with `nsim` and `seed`.
- [`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  gains `censoring_states`, so a competing cause can stand for loss to
  follow-up.
  [`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  has no such argument: one formula is one target state, leaving nothing
  for a censoring state to compete with.
- `terminal_states` and `censoring_states` are checked against the
  states the transitions mention. A misspelled name used to match no
  state and leave the argument without effect, which is the failure mode
  the `status` fix above removes, in a quieter form.
