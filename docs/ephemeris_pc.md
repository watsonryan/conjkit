<!--
@file ephemeris_pc.md
@brief Expected entries on a merged inertial ephemeris time grid.
@author Watson
-->

# Entry rates from two ephemerides

[`ephemeris_pc::evaluate`](../probability/orbital/ephemeris_pc.cpp)
integrates the expected rate of inward crossings
between two inertial trajectories. Supply both sets of states, epochs and
covariances. Inspect `total` for whole-window results and `omitted` for
gaps or screened tails. For contact times without a Gaussian error model,
use [geometric analysis](ephemeris.md).

Choose the covariance model from the error information on both paths.
Every source bracket needs a covariance at each end. A supplied 6×6
matrix with explicit zero velocity blocks still declares a full state.

| C++ options | [CLI model](advanced_pc.md#expected-inward-entries) | Covariance between samples |
| --- | --- | --- |
| `Transport::sampled` (default) | `full-state` | 6×6, cubic position covariance consistent with supplied derivatives |
| `Transport::position_only` | `position-only` | 3×3, linear position covariance with deterministic conditional velocity |
| `Transport::sampled` with `Options::orbital` set | `cara` | 6×6, two-body covariance transport with interpolated mean states |
| `Transport::ballistic` | C++ only | 6×6, constant random velocity error |

Link `conjkit::ephemeris_pc` and include
[ephemeris_pc.hpp](../probability/include/conjkit/ephemeris_pc.hpp).

```cpp
#include <conjkit/ephemeris_pc.hpp>
#include <array>

namespace ep = conjkit::ephemeris_pc;
using namespace std::chrono_literals;
constexpr auto axes = conjkit::encounter::Frame::gcrf;
constexpr conjkit::Covariance3 p{{{.5,0,0}, {0,.5,0}, {0,0,.5}}};
constexpr conjkit::Instant start{0}, end{2'000'000'000};
const std::array first{
    ep::Sample{start, {{7e6,0,0}, {0,0,0}}, p},
    ep::Sample{end,   {{7e6,0,0}, {0,0,0}}, p}};
const std::array second{
    ep::Sample{start, {{7e6-1,0,0}, {1,0,0}}, p},
    ep::Sample{end,   {{7e6+1,0,0}, {1,0,0}}, p}};
const auto window = conjkit::TcaWindow::between(start, end);
const auto result = ep::evaluate(
    {1, axes, first}, {2, axes, second}, *window, 1.,
    conjkit::encounter::Independent{},
    {.max_spacing=2s, .integration={.max_step_s=.25},
     .transport=ep::Transport::position_only});
```

Check the outer `std::expected` and `result->total`. Here one interval
gives about 0.22258568 expected inward entries. By default `pc` is empty.

## Coverage

* Use distinct nonzero keys, one GCRF or EME2000 frame, strictly increasing
  TAI nanoseconds and finite states. Position covariance must be symmetric
  positive definite at used knots, except that [orbital CARA conditioning](#orbital-interpolation-and-screening)
  accepts singular modes in a positive semidefinite 6×6 covariance.
  Check original steps against `max_spacing` before clipping. The limit
  must satisfy \(0<h\le2^{53}\) ns.
* Merge interior knots with both window endpoints. Every positive-duration
  segment gets a record, including unsupported tails. The evaluator
  never extrapolates. `gap_before` blocks interpolation from the preceding knot. History
  times are seconds from segment start.
* Structural faults, including `max_intervals` exhaustion, invalidate
  the report. Segment failures retain status and any integration fault.
  `covered_nc` sums successful counts. Any unavailable segment or
  incompatible ledger transition leaves `total` empty. The segment count
  times the [per-segment limits](rates.md) bounds total integration work.
* `Status::missing_covariance` identifies a missing position marginal.
  `Status::missing_velocity_covariance` identifies a 3×3 input to a
  full-state model. `Status::unexpected_velocity_covariance` identifies a
  6×6 input to the position-only model. `Segment::covariance_mismatch`
  flags which objects conflict with the requested model, primary first.

## Position-only error model

Set `Options::transport = Transport::position_only`. Supply
`Sample::position_m2` and leave `Sample::velocity` absent on direct
tracks. On a ledger, supply `Covariance3` at every used covariance knot.
Both objects still need nominal trajectories. The [sampled model](../probability/orbital/ephemeris_sampled.cpp)
subtracts the primary mean from the secondary mean using the interpolation profile of
each state bracket. It interpolates each inertial position covariance
linearly on its own time grid and adds the independent marginals to
obtain the relative covariance \(A(t)\).

For the relative position error \(e\), the assumed model
\(\dot e=\tfrac12\dot A A^{-1}e\) gives covariance derivative \(\dot A\),
velocity-position cross covariance \(B=\dot A/2\) and zero dispersion
of relative velocity given relative position. The slope uses the full duration of each original
covariance bracket, even on a clipped window. Both endpoint marginals must
be positive definite. Each segment takes its own one-sided knot derivative.
Other processes with the same sampled covariance can give different rates.
Combining this model with `Options::orbital` returns `Error::invalid_options`.

## Full-state covariance

Sampled, ballistic and orbital calculations require `Sample::velocity`
at both endpoints of each used covariance bracket on both tracks. For
ledger inputs supply `Covariance6`. The cross block uses velocity rows
and position columns. Missing blocks make affected intervals unavailable,
even if absent on both tracks. All models assume independent objects
in one inertial frame.

For the default full-state model write \(A=\operatorname{Cov}(x,x)\),
\(B=\operatorname{Cov}(v,x)\) and \(C=\operatorname{Cov}(v,v)\) for each
object's position and velocity errors. A differentiable trajectory
requires \(\dot A=B+B^T\). With source step \(h\) seconds, normalized
time \(u\in[0,1]\), and \(D_i=B_i+B_i^T\), define

\[
\begin{aligned}
E &= (A_1-A_0)/h-(D_0+D_1)/2,\\
A(u) &= A_0+h\left[u D_0+\tfrac12 u^2(D_1-D_0)+u^2(3-2u)E\right],\\
B(u) &= (1-u)B_0+uB_1+3u(1-u)E,\\
C(u) &= (1-u)C_0+uC_1.
\end{aligned}
\]

This cubic matches endpoint covariances and derivatives. Skew \(B\)
interpolates linearly. It preserves ballistic errors with constant random
velocity and stationary errors with constant covariance and skew \(B\).
In exact arithmetic, inserting a knot sampled from the polynomial leaves
each restriction unchanged. Other observations change the model.

For constant random velocity and no process noise use
`Options::transport = Transport::ballistic`. Measure SI seconds from
the original left knot even after clipping.

\[
  A=A_0+t(B_0+B_0^T)+t^2 C_0,\quad B=B_0+t C_0,\quad C=C_0 .
\]

Require full covariances, identical endpoint \(C\) and orbital mode off.
At \(t=h\) allow each \(A,B\) entry 32 binary64 epsilons times the sum
of absolute right-hand terms. A conflict gives
`Status::inconsistent_transport`. This tolerance gives no physical
error bound. Neither sampled nor OEM inputs accept arbitrary transitions
or process noise histories.

**Sampled and ballistic transport.** Each object's full covariance must be
positive semidefinite with positive-definite \(A\) throughout the
**original** interval, including clipped portions. Cubic Bernstein
controls establish the same conditions on all convex combinations.
Interval LDLᵀ requires three positive position pivots, nonnegative
residual velocity pivots and an exactly zero remaining column for
any zero pivot.

Use round-to-nearest binary64 with gradual underflow. The hull includes
ideal and stored coefficients, integer-nanosecond duration converted to
SI and, for ballistic transport, its degree-elevated polynomial.
Elementary operations expand endpoints one representable step except
exact identities. Subdivision and elimination round outward.

* A proved negative midpoint pivot or nonpositive midpoint position
  pivot gives `Status::invalid_interpolant`.
* Inconclusive controls trigger de Casteljau bisection. Default limits
  are 4,095 splits per original bracket per merged segment and depth 32.
  `max_covariance_splits=0` permits only a root hull check. Insufficient
  precision or budget gives `Status::unresolved_interpolant`.

This proof covers covariance polynomials only. Individual rates still
require [conditioning checks](rates.md).

The kinematic identity and positivity admit a Gaussian trajectory model.
Let \(L L^T=C-BA^{-1}B^T\). For independent initial errors \(x\) with
covariance \(A_0\) and a standard normal auxiliary vector \(z\), the
linear system \(\dot x=BA^{-1}x+Lz\), \(\dot z=-L^TA^{-1}x\) preserves
\(\operatorname{Cov}(x,z)=0\) and \(\operatorname{Cov}(z,z)=I\).
Its position and velocity have the specified covariance blocks. The
integrator uses their conditional Gaussian flux directly. The resulting
entry count depends on this interpolation assumption and on the
quadrature accuracy. It gives no bound on errors in the source products.

[Independent checks](../tests/ephemeris_pc.cpp) use relative per-axis
\(A=1-t+0.251t^2\), \(B=-0.5+0.251t\), \(C=0.251\). Unit-sphere occupancy
grows by 0.538061849452 in one second, a lower limit for inward entries.
The tests compare ballistic integrals on equal and unequal grids and
check that inward minus time-reversed entries equals occupancy change.
For centered isotropic contraction from 2 m to 1 m deviation, every
entrant stays inside. Entry probability equals the Maxwell radial CDF
increase at the hard-body radius.

The [slow-pass regression](../tests/advanced_pc_cli.py) uses a 5 m radius,
30 m miss, 1 m/s relative speed and 10 m relative position standard
deviation per axis. Over the 10 s centered window, the expected count is
0.00061705108 with explicit zero velocity error and 0.00161558615 with
independent 1 m/s velocity errors per axis on each object. The test integrates
time and azimuth analytically and checks the remaining latitude integral
against the CLI at 10⁻⁹ relative tolerance. With velocity blocks omitted,
the default model reports no count.

## OEM input

Parse two distinct, inertial, frame-matched `io::Oem` products with
`io::parse_provider_oem_kvn` or `io::parse_provider_oem_xml` to retain full
covariances. Pin `io::OffsetTable` for UTC-to-TAI conversion. Link
`conjkit::oem_ephemeris_pc` and include `<conjkit/io/ephemeris_pc.hpp>` for
the two-product overload. Without a window it uses positive-duration overlap
of usable spans at revision 1. `conjkit::ephemeris_pc` itself takes sampled
tracks or a normalized ledger and reads no message format.

For explicit revisions, tails or splits, normalize once. Pass the same
`trajectory::Ledger` to `ephemeris::contacts` and `ephemeris_pc::evaluate`.
Match `max_spacing` between normalization and entry-rate options.
The report retains the ledger identity and the status of each segment's
geometry and covariance. Ledger arcs identify the source segment, support
indices, degree and physical velocities. Clipping
preserves gaps and original covariance brackets independently of state
knots. It creates no covariance observations.

With `Options::orbital` unset, the evaluator uses cubic Hermite when the
OEM specifies Hermite degree 3 or omits the interpolation method. Linear
and degree-1 Lagrange use secant velocities with one-sided knot values.
Unsupported profiles give `Status::unsupported_interpolation`. A degree
without a method invalidates the product.

The following example selects five-knot orbital interpolation. It requires
OEMs without an interpolation declaration.

```cpp
#include <conjkit/io/ephemeris_pc.hpp>

namespace ep = conjkit::ephemeris_pc;
std::expected<ep::Report, ep::Error>
analyze(const conjkit::io::Oem& a, const conjkit::io::Oem& b,
        conjkit::io::OffsetTable table) {
    ep::Options options{};
    options.max_spacing = std::chrono::seconds{60};
    options.max_intervals = 10000;
    options.integration.max_step_s = .1;
    options.integration.surface.max_order = 128;
    options.orbital = ep::Orbital{};
    return ep::evaluate(a, b, table, 20., conjkit::encounter::Independent{},
                        options, 101, 102);
}
```

## Orbital interpolation and screening

For elliptic orbits `Options::orbital` uses two five-knot stencils per
object, centered on consecutive source knots and shifted within one
continuous run near edges. After subtracting a local tangent, interpolate
positions with five-point Hermite and velocities with Lagrange. Transport
each endpoint's full covariance through the two-body equinoctial
transition back to Cartesian coordinates at the requested time. Blend
with linear time weights. [Hall peak overlap](hall.md) supplies the local
relative Gaussian for inward flux.

Each continuous arc needs at least five original state and covariance
pairs at matching epochs **within each object**. Grids may differ between
objects. Asynchronous anchors or any OEM interpolation declaration,
including Hermite degree 3, give `Status::unsupported_interpolation`.
Clipping the requested window retains up to three original neighbors on
each side of its boundary brackets. Inserted ledger edges cannot supply
anchors. Too few connected knots leave the segment unavailable even when
the inner samples look remote. The Cartesian kinematic and knot-insertion
checks do not cover this approximation.

**Time screening.** Require four complete stencils, including finite outer
states. `Orbital::tail_sigma` defaults to 12. Zero disables screening and
may require more work. Relative chord, endpoint velocities and covariance
traces suggest omissions. Near approach, inverse position covariance and
velocity estimate timing with radius padding.

At a source epoch the time search reads the original covariance. Between
epochs, [StateCovInterp](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/Utils/StateCovInterpolation/StateCovInterp.m)
selects five-point Lagrange covariance interpolation when all nine entries
of the first knot's velocity covariance block sum to exactly zero.
Otherwise it blends two transported covariances. Adjacent stencils can
make different choices.
`Report::search` counts these decisions. The rate integral always uses
the transported brackets, as in [EphPc](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/EphemerisPc/src/EphPc.m#L1846-L1909).

`Orbital::conditioning` defaults to `rates::Conditioning::cara`. It
checks each 6×6 source covariance for positive semidefiniteness and
transports square roots to preserve singular modes. The [position
eigenvalue floor](rates.md#orbital-ephemeris-covariance) is
`(1e-4 × radius_m)²` m². For nonpositive
conditional variance in a surface-normal direction, use the inward
component of nominal relative velocity, bounded below by zero.
`Report::remediation` records the minimum eigenvalue, the floor, how many
eigenvalues changed and how many angular evaluations used this limit.
Repeated evaluations of a matrix count separately. The source covariances
stay unchanged. Select `strict` to require the unmodified covariance.

Before omitting a segment or tail, outward intervals enclose the five-knot
Hermite positions. Each blend lies between its endpoint estimates. Every
omitted subinterval must pass at least one separation check.

* Box distance exceeds radius plus twice the cutoff times the larger
  endpoint trace-based standard deviation.
* Separation projected along miss or velocity exceeds the corresponding
  covariance and radius padding.

Inconclusive boxes subdivide to depth 24 with at most 256 splits per
omission. Any remaining uncertainty sends the entire segment to [orbital integration](../probability/orbital/ephemeris_orbital.cpp)
with original work limits. Endpoint distance alone can miss a [quartic
return](../tests/ephemeris_pc.cpp) from 200 m to zero and back with zero
endpoint radial speed. Even a 4 m transverse shift past a 3 m body
retains nonzero flux.

### Reviewing time coverage

Inspect `Report::evaluated` and `Report::omitted` relative to each segment's
exact TAI origin. For partial screening the first and last `history` nodes
give the retained window. `screened=true` means a modeled zero, without
quadrature convergence. Even partial cutoffs leave `quality.omitted_upper`
absent. Bounds cover nominal positions at the chosen margin only. Time-varying
covariance, Gaussian tail mass and additional approaches on poorly sampled
orbits lack a truncation guarantee. Try wider windows and denser samples.

With `Orbital::diagnostics`, each final mesh node also receives four
rate evaluations from the unblended endpoint combinations. The integrals
of pointwise minima and maxima across these four and the adopted rate
describe sensitivity to interpolation. The spread uses the sample
standard deviation of the four unblended rates. Each interval combines
the root sum of squared quadrature-weighted spreads with a floor given
by the rate-weighted relative spread times the interval count. The
report takes the root sum of squared interval values. This numerical
diagnostic depends on the grid and differs from collision credibility
and Monte Carlo confidence limits.

## Interpreting the report

A pair already overlapping at the start can stay inside the sphere for
the whole window with zero entries. For full coverage, the
[report](../probability/orbital/ephemeris_report.cpp) gives rate nodes,
cumulative counts and clipped upper estimates in `curve`. Simpson
panel totals are preserved. Intermediate partial integrals are clipped
within each panel for monotonicity.

| Assumption | Interpretation |
|---|---|
| Expected entries \(N_i\) alone | `total->pc_upper` evaluates \(\min(1,\sum N_i)\) for any entry under the model. No certified quadrature bound. |
| `single_entry_per_segment` | Each segment probability equals \(N_i\). The union is at least \(\max_i N_i\) without independence. Omit if any count exceeds one. |
| `single_entry_per_passage` | Positive rate maxima separated by minima define `passages` independently of OEM knots. For passage masses ≤1, `pc_lower` is the greatest mass. `pc_independent` assumes independent passages for \(1-\prod_i(1-N_i)\), compared with CARA PcMax. |
| `integration.probability` | Applies to individual histories and the entire window. Single entry here is stronger than one per segment. |

Pass a verified [`bfmc::Product`](bfmc.md) and complete report to
`compare` with matching ordered archive IDs, window and combined radius.
Trial frequencies and one-sided limits remain separate. Initial occupancy
can cause hits without entry. The interface accepts independent fixed-size
trial minima. Internal CARA simulation archives are unsupported.

## Seven-epoch crossing

Run `python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc" --crossing`
with the pinned source and Octave. The [probe](../validation/crossing_probe.m)
uses a 30 m transverse miss, 100 m/s relative speed, 5 m combined radius,
isotropic position variances of 36 and 64 m², independent objects and
zero position–velocity covariance. Knots at 0, 2, 4, 5, 6, 8 and 10 s span
the requested 1–9 s interval. Closest approach is at 5 s.

| Expected inward entries | Zero velocity variance | 10⁻⁶ m²/s² per axis per object |
|---|---:|---:|
| CARA default time and angular grids | 0.00170211256815 | 0.00170211315616 |
| CARA rates on 161 uniform times over 4–6 s | 0.00169951026182 | 0.00169951084859 |
| Same times, Gauss quadrature on each hemisphere | 0.00169973487832 | 0.00169973488646 |
| Conjkit orbital transport | 0.00169973447975 | 0.00169973448506 |
| Conjkit kinematic transport | 0.00169976729446 | 0.00169976729486 |

The uniform grid spans ten standard deviations of along-track error
on each side of the center. For zero velocity variance the change in time
quadrature and limits reduces the reference count by 0.15289%. Splitting
at the zero of the inward speed and changing angular quadrature increases
that count by 0.01322%. The orbital count agrees with the resulting
reference within 0.000024% in both cases. The kinematic zero-variance
case also agrees with the independent Gaussian disk integral. These
comparisons isolate quadrature and transport choices on this crossing.
They do not establish the accuracy of either transport model on other paths.

## Reproducing the high-speed orbital example

Set paths as in [validation](../validation/README.md). The
[comparison](../validation/ephemeris_reference.py) reads both pinned
HighRelVelLEO OEMs (2,969 states and covariances each). Use the provider
reader, TAI − UTC = 37 s for the 2022 fixture, 20 m radius and single
entry per passage. Refinement changes cutoff 12σ to 18σ, initial step
0.1 to 0.05 s and relative angular and time tolerances to \(10^{-8}\).
Require \(10^{-8}\) relative agreement for count, largest passage and
independent union, \(10^{-5}\) for grid-dependent extrema and spread.

```sh
python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc" --check refinement
python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc" --check published
python3 -B validation/ephemeris_reference.py "$CARA" "$b/test_ephemeris_pc" --octave --check refinement
```

**All six refined native values miss the published three-significant-digit
targets.** The default [comparison](../validation/ephemeris_reference.py)
requires both native refinement and agreement with the published targets.
The optional [Octave probe](../validation/ephemeris_probe.m) independently
decodes synchronized epochs in elapsed seconds and runs the pinned
`EphPc` sources in temporary storage. A scalar Student t CDF via
regularized incomplete beta supplies the Welch test. The source default
must pass all six published assertions.

For this day only, a temporary entry point calls the original `calc_Ncdot`
at 81 uniform nodes over 1.4 s per distinct positive initial peak
above \(10^{-15}\) s⁻¹. Peaks must be a minute apart. No native peak
times enter the comparison. The independent study requires native and
uniform-grid results within \(10^{-3}\) relative.

| Quantity | Refined native | Source default | Source uniform grid | Relative difference vs uniform grid |
|---|---:|---:|---:|---:|
| Expected entries | 0.0002558358919 | 0.0002577307724 | 0.0002558358366 | 2.16e-7 |
| Independent union | 0.0002558118952 | 0.0002577063932 | 0.0002558118399 | 2.16e-7 |
| Largest passage | 8.791485801e-5 | 8.821068763e-5 | 8.791493667e-5 | 8.95e-7 |
| Minimum-rate integral | 0.0002553432798 | 0.0002571853196 | 0.0002552972657 | 1.80e-4 |
| Maximum-rate integral | 0.0002562372406 | 0.0002581802886 | 0.0002562796396 | 1.65e-4 |
| Interpolation spread | 2.354246480e-7 | 2.383190648e-7 | 2.353476119e-7 | 3.27e-4 |

The native count changed \(6.95\times10^{-13}\) relative on refinement.
Changing the source time grid and quadrature reduced the native count
difference from about 0.74% to \(2.16\times10^{-7}\) relative. The
uniform grid retains the source angular quadrature, overlap iteration
and interpolation. The remaining differences in grids, integration and
passage definitions limit what this pair can establish.

## Sources

The reference implementation is [EphemerisPc](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/EphemerisPc/EphemerisPc.m) in the pinned CARA
release, which cites the method as follows.

- Hall, D. T., "Ephemeris-Based Satellite Collision Rates and Probabilities,"
  Journal of Spacecraft and Rockets, Vol. 62, No. 4, pp. 1152-1169, 2025,
  https://doi.org/10.2514/1.A36227
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_2025_Ephemeris-Based_Satellite_Collision_Rates_and_Probabilities.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
