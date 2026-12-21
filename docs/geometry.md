<!--
@file geometry.md
@brief Document frame, covariance, geometry and study-policy conventions.
@author Watson
-->

# Ground analysis conventions

## Reported and calculated probabilities

Pass the event from `analysis::observation` to `reporting::replay` to
check the provider's reporting criteria. Use `analysis::estimate` for
a local probability calculation. Preserve the original alert and message
even if projection fails.

The [installed example](../examples/cdm_assessment/conjunction.cpp) uses a synthetic CDM
with a 137 m radial miss and a reported probability of 10⁻⁴. The two
velocities are opposite, with relative speed 15 km/s. Independent RTN
position errors give projected variances 900 and 961 m². For a 30 m
combined radius, the computed disk estimate is about 7.34 × 10⁻⁵ and the
circumscribed-square estimate is about 1.21 × 10⁻⁴. Both use the same
Gaussian distribution. The probability mass in the four corners outside
the disk pushes the square estimate above 10⁻⁴.

The [assessment API](../assessment/include/conjkit/assessment.hpp)
takes an explicit binary64 policy cut and accepts enclosures for probability,
miss distance and combined radius. A low point estimate alone cannot establish
a negative comparison. Unknown evidence triggers review. An observed emergency,
possible physical overlap, high estimate or expired review deadline triggers
planning review. No result grants clearance.

## Review deadlines

Set `Evidence::review_by` to the mission's review deadline in TAI. At or
after that instant, the event is overdue. An absent deadline leaves the
timing unknown and prevents automatic monitoring. Conjkit does not infer
the deadline from the trajectory or plan a maneuver.

For an escalation based on a point estimate, the local policy compares
binary64 values. A supplied decimal is rounded once under round-to-nearest.
A low point estimate leaves the comparison unknown. Only a validated enclosure
entirely below the cut can establish a negative probability comparison.
The [reporting profile](reporting.md) applies its own exact decimal rules.

## Encounter projection

Use simultaneous Earth-centered inertial states in one supported frame, either
GCRF or EME2000. Explicitly resolve TAI minus UTC for every source label.
The [CDM adapter](../study/include/conjkit/analysis.hpp) rejects terrestrial states.
The local model takes a supplied covariance multiplier for each object, a
combined radius, speed and time-offset limits, and a dependence assumption.

For each object separately, construct the RTN-to-inertial rotation with columns
R = normalized position, N = normalized orbital angular momentum, T = N × R.
Transform each position covariance by congruence. Given an optional inertial
cross-covariance X, form the relative covariance C = C₁ + C₂ − X − Xᵀ.
An explicit `encounter::Independent{}` sets X to zero. A missing dependence
choice returns `missing_dependence`. Check the individual matrices, the
joint six-dimensional matrix and the result using Cholesky on
unit-variance coordinates. By default, normalized pivots at or below
64 binary64 machine epsilons fail. This rejects some nearly singular
valid cases. For methods that [condition the projected plane](pc.md#fixed-order-and-covariance-policy),
`encounter::Limits::allow_semidefinite` also accepts exact zero pivots
with zero remaining column. A zero variance requires its entire row and
column to be zero. Projection itself never clips eigenvalues.
Scaling a nonzero covariance entry to zero or encountering a subnormal
variance raises a numerical range error. Products at those scales can
lose significant bits before summation.
For nearly radial motion, the RTN basis check fails if the squared sine
of the angle between position and velocity is at most one binary64
epsilon or if the orthogonality error exceeds 64 epsilons.

For relative position r and velocity v, the signed time correction in seconds
is −(r · v)/(v · v). The calculation removes a power of two from each
vector before the dot products, then restores the exponent difference
in the quotient. This preserves exact perpendicularity in the integer
regression cases and avoids squaring very large or tiny speeds.
Form two orthonormal rows B perpendicular to v. The
[projection](../screening/include/conjkit/encounter.hpp) uses mean Br and covariance BCBᵀ.

The implementation factors the joint covariance as LLᵀ, then differences
the lower and upper sets of three rows of L to obtain D. Since DDᵀ = C,
projecting BD retains the contribution of each error source. A Jacobi
rotation acts on both rows of BD and the corresponding inertial directions
in B. The squared row norms directly give the variances even when one is
much smaller than the other. The residual cross term stays in the plane.
If the eigenvalue gap is unresolved the initial axes are retained. Axis
order and signs are local to the result.

The [arithmetic](../core/numerics/compensated.hpp) retains a binary64 leading
value and a residual through the state differences, RTN rotations,
factorization, projection and alignment. It relies on round-to-nearest
and explicit fused product residuals. The exponent range stays binary64.
Use the original RTN blocks when available. Calling `inertial_covariance`
first rounds each inertial entry before the encounter is prepared.

To avoid library-dependent changes at an inclusive speed threshold, the
three-vector norm scales by a power of two, sums the squared X, Y and Z
components in order, takes a square root and restores the scale. Reject a
relative velocity direction whose squared norm differs from one by more
than 64 binary64 epsilons. In exact arithmetic the projection removes any
constant-velocity shift along v.
This choice avoids subtracting two large shifted positions. A reference that
rounds the two shifted coordinates independently can give different results.
The [worked example](../examples/collision_probability/encounter_pc.cpp) uses the returned
plane directly and checks the resulting disk probability against an
independent moment calculation.

The plane model assumes an isolated encounter, straight-line relative
motion, negligible covariance change and a suitable error distribution.
A speed cutoff or a small TCA correction alone cannot establish validity.
[NASA's conjunction handbook, Vol. 2, Appendix N, p. 67](https://www.nasa.gov/wp-content/uploads/2026/08/ca-handbook-volume2-nasa-sp-20205011318-rev2-vol2.pdf#page=75)
describes these assumptions for independent objects. Conjkit also
accepts the cross-covariance X above. See the [projected probability
calculation](pc.md).

## Fleet coverage

`fleet::scan` takes a common increasing time grid and a sequence of optional
initial states for each object. Supply each slab in one fixed inertial frame.
Set the primary ID for one-against-all work or omit it for all unordered pairs.
The test model is linear with the rounded relative state and duration.
Caller uncertainty in the formation of that model must be bounded separately.

Process pages from cursor zero, advancing to the returned `next` until it
equals `total`. Preserve all records except proven geometric misses when
selecting candidates. The page counters sum to `used`. Missing states and
failed calculations retain distinct statuses. Keep the input snapshot
unchanged between calls. Sorting inputs by ID enables linear duplicate checks.
For N objects and K slabs there are N(N−1)K/2 records in a full unordered scan.

Rows are pair-time coverage records. A pass at a shared boundary may appear in
both adjacent closed slabs. This preserves both sides of impulses.
Use [receipt history](history.md) to associate provider revisions with
individually identified local minima. Distinct visits and one-sided
boundaries need separate identities. [Linear comparisons](rescreen.md)
report changes by pair and slab. [Orbital comparisons](orbital_rescreen.md)
can distinguish multiple visits within a slab.
