<!--
@file hall_geometry.md
@brief Repeat the independent local rate and count checks on three correlated encounters.
@author Watson
-->

# Correlated 3D Hall checks

With density correlation enabled, Conjkit's integrated counts exceeded
[CARA's counts in Octave](engine.md#gnu-octave-comparison) by 0.29223%
on row 53 and 0.32615% on row 54. Only row 52 met the 0.1% tolerance.
[Changing the expansion point](#separating-time-integration-from-the-expansion-point)
accounts for most of both differences.

Against a [direct nonlinear crossing integral](#direct-nonlinear-crossing-integral),
all three native counts met the same tolerance and all 12 threshold
decisions agreed. That check follows one encounter branch within both
integration windows. The [wider search](#wider-branch-search-and-time-support)
found earlier minima on rows 53 and 54 outside both windows.

Use Python 3.9 or newer with NumPy (tested with 1.26.4). Set `HANDOFF`
and `CARA` as for the full study. Set `STUDY` to the directory containing
`summary.json` and `native-full.json` from `conjkit_verify_octave`.
Set `CAPTURE` to that study's `full` directory. When reusing an earlier
capture, supply the original `full` directory. Keep the report private.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B -m unittest -v validation.test_hall_geometry validation.test_hall_nonlinear validation.test_hall_windows
python3 -B validation/hall_geometry.py --handoff "$HANDOFF" \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --study "$STUDY" \
  --capture "$CAPTURE" > "$STUDY/hall-geometry.json"
python3 -B validation/hall_nonlinear.py --handoff "$HANDOFF" \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --study "$STUDY" \
  --capture "$CAPTURE" > "$STUDY/hall-nonlinear.json"
python3 -B validation/hall_windows.py --handoff "$HANDOFF" \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --study "$STUDY" \
  --capture "$CAPTURE" > "$STUDY/hall-windows.json"
```

The [diagnostic](hall_geometry.py) checks the original messages, workbook,
capture inventory, report digest and worksheet order. Use a trusted source
for the files because a matching digest alone cannot establish their origin.

## Replaying the full rate history

At each of the 735 recorded times, including the 185 samples with zero
reported rate, evaluate the inward flux on the same 5,810 surface
directions. First use the recorded orbital elements at coincidence.
Then independently solve for the coincident positions using the two
separate covariance blocks, as in
[CARA's overlap calculation](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m#L831-L874).
Finally solve with the full joint covariance. All three flux calculations
include the cross covariance. A least-squares solve avoids squaring the
condition number at distant epochs. Any unresolved epoch fails the check.

Use the [original trapezoidal rule](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m#L1336-L1348)
on the nonuniform sample times. The captured rates recover the stored
count within 10⁻¹² relative. The first two reconstructions must each
match that count within 10⁻⁸ relative. The integral of the absolute
rate differences divided by the recorded count must also stay within
10⁻⁸, so that positive and negative errors cannot cancel. For the joint
solve, compare the count on this mesh with C++ at 10⁻³ relative. Each
difference in the table uses the recorded Octave count as its denominator.

| Row | Times | Separate solve vs Octave | Weighted absolute error | Joint solve vs Octave |
| --- | ---: | ---: | ---: | ---: |
| 52 | 246 | −1.25 × 10⁻¹⁰ | 1.22 × 10⁻⁹ | +0.01545% |
| 53 | 244 | −6.18 × 10⁻¹⁰ | 6.22 × 10⁻⁹ | +0.35495% |
| 54 | 245 | −1.06 × 10⁻⁹ | 9.21 × 10⁻⁹ | +0.39462% |

## Separating time integration from the expansion point

1. At the largest recorded rate on each row, hold CARA's expansion point
   fixed. Reconstruct the rate using complex-step derivatives of the
   near-circular Kepler map and the inward normal first moment of a
   conditional Gaussian. Compare it with the captured rate at 10⁻⁸ relative.
2. Solve for the coincident positions using the joint covariance. Integrate
   the resulting rates with shifted Gauss-Hermite rules of order 10, 16
   and 24. Compare each local count with the C++ count at 10⁻⁵ relative.
3. To isolate point selection, repeat the 24-point integration using
   separate object covariances only in the coincidence solve. Propagate
   the **same joint covariance** in both rate calculations. Keep this
   sensitivity experiment separate from the original 0.1% comparison.

| Worksheet row | Fixed rate vs Octave | Joint count vs C++ | Marginal-center count vs Octave | C++ count vs Octave |
| --- | ---: | ---: | ---: | ---: |
| 52 | +1.31 × 10⁻¹⁰ | −1.74 × 10⁻⁶ | −0.03564% | −0.02002% |
| 53 | −1.05 × 10⁻¹⁰ | +1.76 × 10⁻⁶ | −0.06232% | +0.29223% |
| 54 | −2.23 × 10⁻¹⁰ | +3.74 × 10⁻⁶ | −0.06783% | +0.32615% |

The table reports signed relative differences for GNU Octave 11.3.0 and
the 24-point rule. Each column uses the value after “vs” as its denominator.
Rates have units of s⁻¹. Counts are dimensionless. The check reuses the
captured orbital moments, density sensitivities and 5,810 angular nodes.
The native peak and width determine time node placement. This local check
cannot certify the full search window, angular accuracy or physical model.

The JSON field `relative_increments` divides every change by the same
original Octave count. The first change is the separate solve's replay
error. Next, change only the expansion point. Then replace the recorded
time grid and trapezoidal rule with the local 24-point integral. The
last change is the residual from that local integral to the complete
C++ calculation. The four terms sum to the signed C++ discrepancy.

| Row | Replay | Expansion point | Time integration | Remaining difference | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| 52 | −0.00000001% | +0.01545% | −0.03565% | +0.00017% | −0.02002% |
| 53 | −0.00000006% | +0.35495% | −0.06254% | −0.00018% | +0.29223% |
| 54 | −0.00000011% | +0.39462% | −0.06809% | −0.00038% | +0.32615% |

The [public C++ regression](../tests/hall.cpp) constructs two circular
orbits whose most likely joint coincidence is known analytically. At
that point the squared standardized displacement is exactly four. Five
checks cover the displacement, radial mean and variance, tangential
velocity and its covariance with radius. Solving with separate object
covariances breaks all five, even if the final flux includes correlation.

## Direct nonlinear crossing integral

The [second check](hall_nonlinear.py) reconstructs the correlated orbit
distribution from the three original CDMs. It reads the Cartesian states,
RTN covariances, density responses and combined radius. Complex-step
derivatives of the inverse orbit map convert the errors to equinoctial
coordinates at the epoch. The integral uses no Hall expansion point,
captured angular rule, native peak time or native width. The script reads
the two stored counts for scoring after computing the integrals.

The model assumes two-body motion and a joint Gaussian distribution of
epoch elements. A survey of 501 epochs over one primary period identifies
the dominant encounter. A local constrained solve finds a coincidence
with time free. In rotated standard normal coordinates, let \(a,b\) be
two errors that span the plane normal to the relative velocity and
\(z\) the ten remaining errors. At fixed \(z\), solve for \(a,b,t\) such
that the nonlinear relative position \(r(a,b,z,t)\) equals \(R n\) for a
unit outward normal \(n\) and combined radius \(R\). The change of variables
from \(a,b,t\) to position gives the local expected number of entries

\[
 N = E_z\left[
 \int_{S^2} \frac{R^2\,\phi(a)\,\phi(b)\,\max(0,-n\cdot\partial_t r)}
 {|\det[\partial_a r,\partial_b r,\partial_t r]|}\,d\Omega
 \right].
\]

Here \(\phi\) is the standard normal density. The velocity varies across
the sphere. At each azimuth the solver locates the boundary of the inward
region where \(n\cdot\partial_t r=0\). The [synthetic tests](test_hall_nonlinear.py)
check the change of variables against a Rayleigh disk mass and a separate
one-dimensional integral with a moving tangency boundary.

The final estimate uses a level-four sparse Gauss-Hermite rule with
12,981 nodes for \(z\), four polar nodes and eight azimuths. Three
level-three runs use 1,981 nodes. They repeat the same angular rule,
increase it to six by twelve, and rotate the solved coordinates by
0.05 radians into two of the integrated directions. Each alternate count
must agree with the final estimate within 10⁻⁵ relative. The maximum
observed difference was below 4.2 × 10⁻⁷. A failed root solve, detected
fold or unresolved tangency invalidates the calculation.

| Row | Direct count | Conjkit vs direct | CARA in Octave vs direct |
| --- | ---: | ---: | ---: |
| 52 | 1.5328685 × 10⁻⁶ | +0.000589% | +0.02062% |
| 53 | 1.4075648 × 10⁻¹⁰ | −0.000522% | −0.29190% |
| 54 | 2.8165729 × 10⁻¹² | +0.000271% | −0.32482% |

Both differences use the direct count as the denominator. Each native
count must agree within 0.1% and match the decisions at 10⁻⁸, 10⁻⁷, 10⁻⁶
and 10⁻⁴. The integration follows one local branch. The survey cannot
exclude additional roots. Refinement provides no certified error bound
and cannot validate the physical assumptions of the CDMs.

All three scripts return 0 when their own checks pass, 1 for a numerical
disagreement, 2 for invalid inputs or unresolved geometry and 3 for
missing inputs or NumPy. These exit codes leave `full_comparison_status` and
`native_vs_octave` unchanged. The comparison with CARA still fails on
rows 53 and 54.

## Wider branch search and time support

The [window diagnostic](hall_windows.py) starts from a pinned full capture.
It verifies the CDM digests, object order, EME2000 frame, UTC origin, 37 s
TAI offset, 2 m combined radius and decoded SI states. For these three
messages the native and Octave states agree exactly. The largest relative
difference in the transformed covariances, sensitivities or density scales
was 2.31 × 10⁻¹⁵. Both integrated stages used code 35 and the flags agreed
on each row. The numerical comparison uses expected inward entries.
The native call also records its single-entry assumption.

Times are in seconds from the CDM epoch. The final column spans every
crossing evaluation and root iteration in both coordinate orientations,
rounded outward to whole seconds.

| Row | Native window | Captured Octave grid | Sampled crossing times |
| --- | --- | --- | --- |
| 52 | −3215.221 to 2859.367 | −2859.367 to 2859.367 | 970 to 1089 |
| 53 | −1731.104 to 3988.212 | −1729.244 to 3992.981 | −1553 to −1464 |
| 54 | −1737.541 to 3980.987 | −1729.198 to 3992.876 | −1539 to −1452 |

Extend the union of both windows by one primary period on each side. Search
for local minima of squared standardized displacement on meshes of 3,000,
6,000 and 12,000 partitions, with the middle mesh shifted by half a step.
At each candidate, solve the nonlinear position equality at fixed times.
Bracket a negative-to-positive slope change within one-sixteenth of a period
on either side and bisect to 10⁻⁷ s. This keeps a free-time iteration from
converging to another revolution. Compare the position and relative velocity
at the fitted epoch against a second implementation of Kepler motion.

The three surveys located 6 minima on row 52 and 9 each on rows 53 and 54.
Their fitted epochs agreed within 10⁻⁵ s. Of these minima, 2 on row 52
and 3 each on rows 53 and 54 lay inside both windows. Each window contained
one dominant solution under the original separation criterion of 60 in
squared standardized displacement. The fitted epoch minimizes the cost of
coincidence, which can differ from the time of peak rate.

| Row | Dominant epoch (s) | Squared displacement | Earlier minimum (s) | Earlier squared displacement |
| --- | ---: | ---: | ---: | ---: |
| 52 | 1027.659 | 12.342 | −4662.800 | 73.734 |
| 53 | −1510.540 | 28.370 | −7229.653 | 12.994 |
| 54 | −1498.110 | 36.260 | −7218.708 | 19.169 |

The earlier minima on rows 53 and 54 have lower costs but lie outside both
windows. Adding them would change the physical event being measured.
The shifted coordinate quadrature on the shared branch used 1,981 sparse
nodes, four polar nodes and eight azimuths. All its evaluated epochs stayed
inside both windows. Its largest relative difference from the previous
level-four result was below 4 × 10⁻⁷. The original 0.1% comparison still
passes 3/3 for native counts against local crossings and 1/3 for CARA.

The private JSON records the separate covariance used for locating
coincidence and the reconstructed joint covariance used for relative
uncertainty. It also records the resulting six-dimensional Cartesian
covariance at the fitted epoch for each choice of linearization point.
The covariance units are products of the component units in the report.
The search gives no bound on unobserved branches or unintegrated time
tails. Agreement on the shared branch cannot establish equivalence of
the two windows.

The [coefficient sensitivity study](hall_coefficients.md) separates the
position density, conditional velocity and quadrature contributions to
the two remaining CARA differences.
