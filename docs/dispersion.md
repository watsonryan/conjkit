<!--
@file dispersion.md
@brief Discrete free-drift response and full fleet re-screening for impulse alternatives.
@author Watson
-->

# Discrete impulse study

`dispersion::scan(plan, candidates, deviations)` adds discrete impulses to
one protected object's linear free-drift trajectory and screens each
execution against the full fixed fleet. Use a baseline that excludes
the impulse under study. If the input already includes the maneuver,
screen the supplied trajectory directly with [`rescreen::scan`](rescreen.md)
for linear motion or [orbital re-screening](orbital_rescreen.md) for
ephemerides, moving shapes, repeated visits and reconstruction checks.

Include `<conjkit/dispersion.hpp>` and link `conjkit::dispersion`.
Results use the [replacement comparison](rescreen.md) format.

## Inputs and scope

Use increasing seconds from one common origin, positions in meters and
inertial velocities in meters per second. Each original fleet slab supplies
its own starting state or an explicit gap. Keep each model discontinuity
on the original grid.

A candidate specifies a unique nonzero scenario ID, a closed timing
window, a nominal ignition time within it and a three-component inertial
velocity increment. At least one candidate is required. A deviation
specifies its own unique ID, its parent candidate ID, an actual ignition
epoch and an additive velocity error. The applied increment is the sum
of the candidate increment and the error. The signed low part is preserved
in `Path::delta_v_residual_mps` when the rounded sum loses precision.
To model a missed burn, set the error to the negative of the candidate
increment.

All windows must fit in the plan. An ignition must be strictly inside the
plan horizon to supply both a preceding and a following slab. Either
endpoint of the allowed timing window is valid if it satisfies this
condition. Reversed or nonfinite windows, invalid times, nonfinite
increments, unknown parents and duplicate IDs invalidate the entire study.

The caller selects **discrete** executions. A timing window constrains the
inputs and adds grid boundaries. It does not generate all possible
timings, assign probabilities or bound untried cases.

## Constructed motion

The study inserts every window endpoint and every actual ignition into one
common sorted grid. `source_slabs` maps each split slab to its original arc.
For every track the state at a new edge is evaluated directly from that
original arc with constant velocity. The next independent arc starts with
its own state. The code never interpolates across a data gap or blends two
one-sided states.

Let t be a split slab's lower time, τ the applied ignition time and Δv the
applied increment. Retain the original motion on the closed slab ending at
τ. On each subsequent slab, beginning with the one starting at τ, apply

- p′(t) = p(t) + (t − τ) Δv
- v′(t) = v(t) + Δv

The nominal position p(t) and velocity v(t) come from the current
independent source arc. The free-drift perturbation persists across
source boundaries. `Path::before` records the preceding slab's right
limit. `Path::after` records the new starting state. These can have
different nominal positions or velocities at an existing model change.
Each side is screened on its own closed slab.

If the preceding burn state or any required post-burn arc is missing,
invalid or produces a nonfinite drift, the generated response stops.
`Path::failure` records the first unavailable post-burn slab and reason.
All subsequent slots remain gaps even when later nominal states exist.
Independent pre-burn gaps remain visible on their own slabs. Secondary
gaps remain local to their source arcs and never remove the object.

## Inspect the output

`original_nominal` preserves the original unsplit index results.
`comparison.nominal` uses the shared split grid. `paths` and
`comparison.variants` contain candidates first and deviations second,
each in caller order. Inspect interruption records and coverage counts
alongside contact geometry. Comparisons use the common split nominal
result. Every new hit refers to one pair and split slab. A shared
endpoint can be retained by both incident slabs.

## Numerical coverage

The unsplit index uses the [fleet](../screening/include/conjkit/fleet.hpp) binary64 differences. On the
shared split grid, the comparison directly subtracts the two original
source states before drifting their relative position. It applies each
burn to that relative motion, keeping both parts of the increment.
`Path::states`, `before` and `after` are rounded absolute diagnostics.
Re-screening those arrays separately can lose a close contact at a large
inertial offset.

For a zero impulse on a fully covered arc the split scenario and the
split nominal use the same bounded relative state. Newly inserted
boundaries can change the number of rows covering one physical visit.
Differences from the unsplit record can also arise because its binary64
comparisons omit the split study's explicit arithmetic enclosure.
Preserve both results and investigate any change in established contact.
Do not treat an unavailable response after a burn as an outside result.

The split comparison carries absolute error bounds on each coordinate.
FastTwoSum recovers the signed residual of a finite addition. Fused
multiply-add drift accounts for input, velocity and elapsed-time errors,
plus an adjacent-number allowance whenever exact evaluation cannot be
established. Velocity uncertainty times the upper duration bounds its
effect anywhere on the slab. The time enclosure includes both the exact
edge difference and the rounded endpoint used by the source model.

For component errors Eᵢ and positive half-widths or semi-axes aᵢ, form
an upward bound on m = Σ Eᵢ/aᵢ. This bounds the normalized displacement in
both Euclidean and maximum norms. A proven miss with dimensions enlarged
by a factor of 1 + m over the upper duration proves exclusion. A proven
hit with dimensions reduced by 1 − m over the lower duration proves
contact. The reduced shape must be positive. All other cases remain
unresolved or explicitly faulted. Exact arithmetic uses a single
[linear test](screen.md). When bounds are needed, the returned contact
window uses the outer test and the closest-time window conservatively
covers the entire slab. Point estimates describe the rounded relative
line. These numerical bounds cover the supplied binary64 inputs, with
no allowance for navigation, timestamp acquisition or force-model errors.

The shared comparison tests every pair-slab and reuses unchanged pre-burn
results. Its coverage has zero pruned rows. Host storage grows with the
split grid, the number of generated primary states, and retained results.
Allocation exceptions propagate. `tests/dispersion.cpp` checks exact
translated crossings, epoch shifts, additional splits, zero burns,
velocity residuals, unavailable data and arithmetic faults.

Free drift omits orbital perturbation dynamics, feedback, finite burn
duration, execution statistics and spacecraft constraints. Use externally
propagated variants with `conjkit::rescreen` when those effects matter.
No maneuver authority or clearance follows from this study.
