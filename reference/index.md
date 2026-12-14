# Package index

## Simulate

The three interfaces to the simulation engine. They differ only in how
the process is specified; the output format is the same.

- [`sim_pexp()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  [`sim_pexp_cr()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  [`sim_pexp_msm()`](https://survival-org.github.io/simpexp/reference/sim_pexp.md)
  : Simulate event histories from piecewise exponential hazards

## Specify

Building blocks of a process specification: a transition, and the
variables a hazard formula may depend on.

- [`transition()`](https://survival-org.github.io/simpexp/reference/transition.md)
  : Specify one transition of an event-history process
- [`time_scales`](https://survival-org.github.io/simpexp/reference/time_scales.md)
  : Time scales and history features available in a hazard formula

## Censor

- [`add_censoring()`](https://survival-org.github.io/simpexp/reference/add_censoring.md)
  : Censor simulated event histories

## Inspect and simulate again

The returned object carries the specification it was simulated from, so
it can describe itself and be simulated from again.

- [`print(`*`<sim_df>`*`)`](https://survival-org.github.io/simpexp/reference/sim_df.md)
  [`summary(`*`<sim_df>`*`)`](https://survival-org.github.io/simpexp/reference/sim_df.md)
  [`print(`*`<summary.sim_df>`*`)`](https://survival-org.github.io/simpexp/reference/sim_df.md)
  : Simulated event histories
- [`simulate(`*`<sim_df>`*`)`](https://survival-org.github.io/simpexp/reference/simulate.sim_df.md)
  : Simulate from a fitted specification

## Package

- [`simpexp`](https://survival-org.github.io/simpexp/reference/simpexp-package.md)
  [`simpexp-package`](https://survival-org.github.io/simpexp/reference/simpexp-package.md)
  : simpexp: Simulate Event Histories from Piecewise Exponential Hazards
