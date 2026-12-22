<!--
@file hall.md
@brief Two-body encounter geometry and Hall time-reduced and integrated counts.
@author Watson
-->

# Hall expected entries

Hall estimates the number of inward crossings under two-body motion.
Use `two_dimensional` for a local approximation around one density peak.
Use `three_dimensional` to integrate rates over a finite window that can
include several peaks. Both report an expected count, which can exceed one.
For an entry count along supplied trajectories, use
[ephemeris integration](ephemeris_pc.md).

Link `conjkit::probability` and include [hall.hpp](../probability/include/conjkit/hall.hpp).
Supply SI states at one epoch near conjunction. Rotate both position and
velocity into a common inertial frame. Order Cartesian covariance as
\(x,y,z,v_x,v_y,v_z\). Cross covariance uses primary rows and secondary
columns. Zero (default) assumes independence.

```cpp
#include <conjkit/hall.hpp>
#include <cmath>
#include <cstdio>

namespace h = conjkit::hall;
int main() {
    h::Encounter e{};
    const double speed = std::sqrt(e.mu_m3_s2 / 7e6);
    e.primary   = {{7e6, 0, 0}, {0,  speed, 0}};
    e.secondary = {{7e6, 0, 0}, {0, -speed, 0}};
    for (int i = 0; i < 6; ++i) {
        const double variance = i < 3 ? 50. : 1e-5;
        e.primary_covariance[i][i] = variance;
        e.secondary_covariance[i][i] = variance;
    }
    e.radius_m = 5.;
    const auto applicability = h::assess(e);
    const auto reduced = h::two_dimensional(e);
    const auto integrated = h::three_dimensional(e);
    if (!applicability || !reduced || !integrated) return 1;
    std::printf("Expected entries, 2D %.8g, 3D %.8g\n",
                reduced->evidence.nc, integrated->evidence.nc);
}
```

These circular orbits intersect at the epoch.
With 10 m relative position deviation per axis, both counts approach the
straight-line disk mass `-std::expm1(-0.125)` ≈ 0.1175031.

`evidence.nc` is the expected entry count. `evidence.pc_upper` applies
`min(1, nc)` to that estimate. A probability in `evidence.pc` requires
an explicit [entry assumption](rates.md#what-the-count-means). Account
for initial occupancy separately in finite windows.

## Orbital geometry

Both orbits must be bound and nonradial. Gravity defaults to Earth's
parameter in m³/s². The joint 12-dimensional Cartesian covariance,
including the cross block, must be positive semidefinite. Hall leaves the
epoch element covariances unchanged.

By default, `Options::conditioning` is `rates::Conditioning::cara`.
For combined radius \(R\) in meters, the [overlap calculation](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Utils/PeakOverlapPos.m#L224-L241)
uses a floor of \((10^{-4}R)^2\) m² on each independent object's position
eigenvalues. The sum of the two inverse position covariances has a separate
floor of \(10^{-12}(10^{-4}R)^2\) m⁻² after conversion from CARA's kilometer
units. Correlated objects retain the [joint overlap calculation](../probability/orbital/hall_overlap.cpp).
Flooring cannot guarantee convergence. In the [overlap regression](../tests/hall.cpp),
a 10 km combined radius and position variances of 10¹³ m² on all axes
of both objects give `Error::overlap`.

The [density peak](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Utils/PeakOverlapMD2.m#L37-L49)
and [3D flux](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m#L878-L896)
apply the position floor to the relative covariance before inversion.
Inspect `remediation` for accumulated changes across evaluations and
`plane_covariance` for the separate projected disk calculation. Set
`conditioning` to `rates::Conditioning::strict` to require positive
definite position covariances without flooring.

When a directional velocity variance is nonpositive, the CARA limit
retains only inward drift. [The 2D reduction](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc2D_Hall.m#L1349-L1364)
uses the conditional velocity at that surface point.
[The 3D integral](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m#L1814-L1848)
uses the mean relative velocity. `nonpositive_directions` counts these
evaluations, including repeated angular refinements.

Equinoctial coordinates use mean motion, two eccentricity components,
two tilts and mean longitude. A second pole covers retrograde orbits.
Kepler propagation uses implicit anomaly derivatives and forward state
derivatives. The propagated Jacobian times the inverse epoch Jacobian
transports all six dimensions.

The Gaussian model is local. At time \(t\), write \(u\) for the current
displacement in standardized joint-error coordinates, \(x(u)\) for the
relative Cartesian state and \(D\) for its Jacobian. The expansion has
intercept \(x(u)-Du\) and covariance \(DD^T\). With \(r\) the position
part of the intercept and \(J\) the first three rows of \(D\), the
least-norm displacement making the linearized positions coincide is

\[
    u_{\rm next} = -J^T(JJ^T)^{-1}r .
\]

`overlap` iterates this step with the joint error model. Slow progress
triggers a bounded tangent-space Newton correction using a Hessian
from central differences of analytic Jacobians. Inspect the effective
Gaussian, iteration count and squared Mahalanobis distance.

Shared density errors can move the optimum. See the [three correlated
cases](verification.md#correlated-3d-counts) and [circular control](../tests/hall.cpp).
The solution is local. Investigate other branches and strongly
non-Gaussian tails separately.

## Plane applicability and 2D-Nc

`assess` and `two_dimensional` fit parabolas to −2 log position density
at zero separation, including the log determinant. Both start at the
rectilinear peak. The timing envelope spans ±8.304785425 standard
deviations around both rectilinear and curved centers. Compare duration
and maximum absolute time offset with the shorter orbital period.
[`assess`](../probability/orbital/hall.cpp) caps these ratios at one.
`two_dimensional` reports the ratios without a cap.

`assess` estimates a small-radius log correction from speed, width and
peak density. Its row-sum variance bound gives **no probability bound**.
For centered isotropic errors with \(x=R^2/(2\sigma^2)\), the proxy
\(x e^{-x}\) tends to zero as radius grows while disk mass \(1-e^{-x}\)
tends to one. The selector uses the proxy only for diagnosis.

The reduction refines peak time and fit width. At each outward normal
it expands log density to second order, differentiating precision and
position while freezing conditional inward velocity. Integration over all
real times leaves a surface integral. Its first two time moments yield
`mean_time_s` and `sigma_time_s`. Unresolved peaks or nonpositive sampled
curvature fail explicitly.

| Field | Meaning |
|---|---|
| `reduced_full` | Default [refined angular integral](rates.md) |
| `lebedev` | Degree-11, 50-node positive-weight comparison. Sharp features can fall between nodes. |
| `plane_alternative` | Peak position statistics on the disk normal to conditional velocity at zero separation. Select with `use_plane`. |
| `inaccurate` | Symmetric relative difference between refined and plane results, or the maximum 2 if unavailable |

## 3D-Nc and convergence

[`three_dimensional`](../probability/orbital/hall_integration.cpp) integrates
[inward flux](rates.md#instantaneous-flux) with the full conditional velocity distribution.

* **Default.** Survey between adjacent nominal separation maxima around
  the epoch and rectilinear overlap estimate, with half-period fallback.
  Refine candidate peaks out to twelve estimated widths. Each endpoint
  can seed a search when a narrow return falls before the first interior
  sample. Only in-window knots contribute.
* **`full_window`.** Integrate the entire encounter segment.
* **`rates::Window`.** Use explicit signed SI seconds from the common
  epoch. Windows can contain multiple encounters or split one passage.

Use `three_dimensional_observed` for the search domain, attempted limits
and cost even on failure. Only success establishes evaluated support.
No bound covers omitted time. `work.samples` counts attempted post-survey
time evaluations excluding cache hits. `work.nodes` includes partial
angular rules.

| Diagnostic | Interpretation |
|---|---|
| `refinement_delta` | Sum of absolute nested Simpson panel changes divided by 15. Large changes trigger refinement. On failure, `work.time_delta` is empty if no comparison ran. |
| `samples`, `peaks` | Time-ordered rates and local peak brackets. Inspect angular diagnostics and maximum overlap iterations too. |
| `rate.underflow` | Outside the propagated 40σ envelope, below numerical support or unresolved at normal precision. An all-zero history cannot certify zero. |
| Duration and offset | Interval above about \(2.54\times10^{-6}\) of peak sampled rate, relative to segment |
| Angular concentration | Rate-weighted effective solid-angle fraction. Inaccuracy measures fractional shortfall below 1%. |

Tighten angular and time tolerances over the full physical window for
sensitive cases. Convergence cannot certify all peaks, bound numerical
error or validate the local two-body Gaussian. Exhausted budgets,
invalid covariance and unsupported orbits return errors.

## Independent checks and external comparison

[Offline controls](../tests/hall.cpp) compare the circular variational
solution with Hill–Clohessy–Wiltshire, fast encounters with Rayleigh disk
mass and crossing imbalance with Maxwell occupancy.

With independent object errors, the [direct comparison](../validation/orbital.py)
against the [pinned CARA data](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DataFiles/PcTestCaseCDMs)
met the \(10^{-3}\) relative tolerance for 53/53 integrated counts and
52/53 reduced counts. All 26 selected reductions passed. Row 52 was the
only reduced count outside tolerance. The table gives rounded values.
See the [correlated comparison](verification.md#correlated-3d-counts)
for shared density errors.

| Sheet row | Archived 2D-Nc | Native 2D-Nc | Native 3D-Nc | Interpretation |
|---|---:|---:|---:|---|
| 52 | 1.7980e−11 | 1.3119e−6 | 1.3095e−6 | Timing disagreement triggers integration |
| 53 | 3.9085e−164 | 3.9120e−164 | 1.1530e−5 | A distant peak dominates the integral |
| 54 | 6.4558e−166 | 6.4570e−166 | 1.0100e−5 | A distant peak dominates the integral |

Row 52 has a native peak near +1028 s versus +2599 s rectilinear.
The selector escalates to 3D. Rows 53 and 54 peak near −1514 and
−1506 s and retain time-offset warnings.

### Reproducing the row 52 peak search

Set `CARA` to the [pinned checkout](https://github.com/nasa/CARA_Analysis_Tools/tree/4d1d54e69f8c425084c6b9dba0ff76ed9201badd).
Use Python 3.9+, Git and GNU Octave.

```sh
cmake --preset validation
cmake --build --preset validation --target conjkit_orbital
python3 -B validation/peak_reference.py "$CARA" build/presets/validation/conjkit_orbital
```

The [verifier](../validation/peak_reference.py) stages verified sources
and reads the workbook and row 52 CDM from Git. Native and [Octave](../validation/peak_reference.m)
decode independently. The probe uses the original reader and RTN rotation.
[Pc2D_Hall](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc2D_Hall.m)
allows searches outside the encounter segment. After the default call,
only `MaxRefinements` in the preliminary `UsageViolationPc2D` search
varies. Default 3D in Octave 11.3.0 gives a
±2859.37 s segment with appreciable rate from +946.84 to +1117.52 s.

| Preliminary refinement budget | Preliminary time in s | Refined peak in s | Source 2D-Nc |
|---|---:|---:|---:|
| Default (20) | −4332.41 | −4663.137 | 1.7979294e−11 |
| 2 | +2375.68 | +1027.576 | 1.3119560e−6 |
| 3 | +2279.32 | +1027.576 | 1.3118635e−6 |
| 4 | +2087.79 | +1027.577 | 1.3119669e−6 |
| 5 | −4332.41 | −4663.135 | 1.7984180e−11 |

The fifth refinement sends the search outside the segment. Both remote
reductions match the archive. The three local reductions match native
within \(4.59\times10^{-5}\) relative. The check requires those matches,
pairwise agreement of native, reference and archived integrals at
\(10^{-3}\) relative, and native adoption of the integral.

`peak_check_passed` reports the diagnostic. `workbook_reduced_match`
remains false. Exit 0 means success, 1 disagreement and 2 invalid or
unavailable evidence.

## A large-radius stress case

With a 60 m radius and 1 m/s velocity deviation per component,
[synthetic.cdm](../examples/synthetic.cdm) tests the local coincidence
approximation far from the mean at entry. One Apple Clang run gave
these values. Floating-point evaluation can change sample counts.

| Relative tolerance in surface and time | Time samples | Integrated count |
|---:|---:|---:|
| 1e−6 | 201 | 0.003061542934 |
| 1e−7 | 309 | 0.003061542685 |
| 1e−8 | 501 | 0.003061542662 |

The count at the tightest tolerance is about 0.95% below the rectilinear
disk mass of 0.003090796101.
At +0.004 s, nominal tangential separation −60 m maps to −65.14 m
with variance 23.72 m². Reducing only velocity deviations to 0.01 m/s
gives −60.00 m, 20.00 m² and count 0.003090795923.

Under Octave, [Pc3D_Hall](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m)
failed to converge at 1 m/s and gave 0.003090741389 at 0.01 m/s.
Choosing the better approximation requires independent physical modeling
or adequately resolved sampling.

## Sources

The reference implementations are [Pc2D_Hall](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc2D_Hall.m) and
[Pc3D_Hall](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m) in the pinned CARA release. They cite the method as
follows. The header of Pc3D_Hall lists further references.

- Hall, D. T., "Expected Collision Rates for Tracked Satellites," Journal of
  Spacecraft and Rockets, Vol. 58, No. 3, pp. 715-728, 2021
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_2021_Expected_Collision_Rates_For_Tracked_Satellites.pdf)).
- Hall, D. T., Baars, L. G., and Casali, S. J., "A Multistep Probability of
  Collision Computational Algorithm," AAS 23-398, 2023
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hall_etal_2023_A_Multistep_Probability_of_Collision_Computational_Algorithm.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
