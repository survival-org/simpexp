# simpexp 0.0.0.9000

* First version. `sim_pexp()`, `sim_pexp_cr()` and `sim_pexp_msm()` simulate
  single-event, competing-risks and multi-state histories from hazards that are
  piecewise constant on a time grid, `add_censoring()` adds censoring on top.
* The hazard of each transition is given as a formula and may use the time
  scales and history features the simulator maintains, so Markov, semi-Markov
  and history-dependent processes are all expressed the same way. The index of
  the current interval is available as `interval`, so a hazard given as one
  rate per interval needs no closed form.
* Six vignettes: getting started, specifying hazards, time scales, censoring,
  cumulative effects, and a validation study against `msm`, `simsurv` and
  `gems`.
* An episode that enters a state named in `censoring_states` now gets
  `status = 0`, as documented; it used to get `status = 1`, so analyses that
  used `status` as an event indicator counted censoring as an event. `to` is
  unchanged and still names the state, so several censoring states remain
  distinguishable. `status == 0` therefore no longer implies that `to` is
  missing.
* The returned object carries the specification it was simulated from in the
  attribute `"simpexp"`: the transitions with their formulas, the time grid,
  the origin, the terminal and censoring states, `max_transitions`,
  `keep_history`, the per-subject input data, and what `add_censoring()` used.
  Row subsetting and `rbind()` keep it; selecting columns drops it.
* `add_censoring()` can be called repeatedly, and every step is applied again
  when simulating from the result. Given times are reused by `id`, and `times`
  given as a function is called again.
* Objects censored with an earlier development version, which recorded a
  single censoring step, can still be simulated from again.
* `summary()` reports a hazard that uses `t_sojourn` or `t_entry` as depending on
  the subject's history.
* A subject may enter exactly at a value of `cut` when a hazard uses, for
  example, `log(t_sojourn)`; this used to be an error.
* `print()` and `summary()` methods for the result. `print()` is compact at any
  size; `summary()` reports the realised transitions and the events and
  censoring by source. From the variable names in the formulas it also reports
  whether the event transitions are Markov, semi-Markov or non-Markov and
  whether each hazard uses time, covariates or the subject's history.
* Passing a simulated object back to `sim_pexp()`, `sim_pexp_cr()` or
  `sim_pexp_msm()` draws a new realisation from the stored specification, with
  the same subjects or with new ones via `data`; any other argument written in
  the call replaces the stored one. `simulate()` is the same operation under the
  standard generic, with `nsim` and `seed`.
* `sim_pexp_cr()` gains `censoring_states`, so a competing cause can stand for
  loss to follow-up. `sim_pexp()` has no such argument because it simulates a
  single target state.
* `terminal_states` and `censoring_states` are checked against the states the
  transitions mention, and an unknown name is an error. It used to be ignored
  silently.
* Hazards can carry a cumulative effect of a time-dependent covariate, given
  after a `|` in the formula as a sum of `fcumu()` terms and supporting the
  general form `f(t, t_z, z)`; `add_tdc()` builds the exposure profiles. The
  effect belongs to a transition, so the transitions of a multi-state process
  may carry different exposures, different lag-lead windows, or none, and
  single event and competing risks inherit it. Ported from pammtools, with two
  differences: the lag-lead window is applied at the interval's end, where this
  package evaluates a hazard, and exposure profiles stay out of the simulated
  columns.
