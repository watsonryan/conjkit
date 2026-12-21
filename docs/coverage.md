<!--
@file coverage.md
@brief Method coverage, acceptance criteria and unresolved numerical comparisons.
@author Watson
-->

# Collision method coverage

Conjkit's circular Gaussian integral meets the 10⁻¹² relative tolerance
on [181/181 independent calculations](#planar-comparison). It [agrees
with the CARA workbook](#agreement-with-the-cara-workbook) on 53/53 values
at 10⁻⁶ relative, the tolerance of CARA's own plane integral. The largest
relative difference is 1.54 × 10⁻⁸. [Automatic selection](#orbital-comparison)
agrees with the workbook on 53/53 selected values and 212/212 threshold
decisions. The
[verification record](verification/141560e.md#r11--external-comparisons-and-fixed-trials)
identifies failures and missing evidence.

The [inventory](method_inventory.md) lists 34 callable C++ adapters and
21 external reference identifiers. [YAML studies](study.md) accept 11 native
methods across two input profiles. The [study API](study.md#use-the-other-native-study-sources)
supports five owned source types. For two trajectories, [`conjkit pc`](advanced_pc.md)
separates local Pc, contact anywhere in the window and expected entries.

The C++23 ground package implements all methods below. No orbital method
has flight or operational qualification.

| Method | Native verification | Additional evidence and limits |
| --- | --- | --- |
| [Circular Gaussian integral](pc.md) | Independent disk series, 181/181 | 53/53 forced Pc2D values [agree with the workbook](#agreement-with-the-cara-workbook) at 10⁻⁶ relative. The largest difference is 1.54 × 10⁻⁸ |
| [Principal-axis rules and diagnostics](pc.md) | Checked order 64, circumscribed and equal-area squares, 181/181 each | Independent geometry comparison 17/17 fields and one invalid covariance rejected |
| [Foster regions](foster.md) | Circle and both oriented squares, 181/181 each | Separate covariance policy, unnormalized area and tolerance checks |
| [Elrod](elrod.md) | Paired quadrature, 181/181 | Rotated inputs, tails, reverse factor, CARA variance floor and strict mode |
| [Hall 2D-Nc](hall.md) | Rayleigh limit, orbital propagation and competing reductions | 26/26 selected and 52/53 forced values match the workbook within 0.1%. On row 52 the two reductions use different density peaks |
| [Instantaneous 3D flux](rates.md) | Analytical inward speed, conditioning, sphere quadrature and convergence errors | Tests distinguish unresolved tails from physical zero |
| [Time-integrated rates](rates.md) | Straight passages, split intervals, peak brackets and repeated entries | An expected count can exceed one |
| [Hall 3D-Nc](hall.md) | Propagated orbital covariance, endpoint peaks, history and integration | 53/53 forced and 3/3 selected against the workbook with independent errors. [With density correlation](verification.md#correlated-3d-counts), 3/3 agree with direct nonlinear integration and 1/3 agree with CARA in Octave within 0.1% |
| [Ephemeris assessment](ephemeris_pc.md) | Merged OEMs, full covariance, passages, coverage gaps and mesh refinement | 6/6 against independently integrated source rates, 0/6 against rounded historical values |
| [2D Monte Carlo](sampling.md) | Known probabilities, exact seeded counts, interval inversion and partition checks | Confidence limits depend on the trial model |
| [Contact over a window](advanced_pc.md#contact-over-a-time-window) | [Joint Gaussian paths](../tests/path_sampling_cli.py) against an analytic normal integral and [paired realizations](../tests/trajectory_mc_cli.py) against known contacts | Counts each draw once. A sampling interval requires independent, identically distributed draws |
| [3D Kepler Monte Carlo](orbital_sampling.md) | Both Kepler solvers and chord test on 3,000 elliptic passes | 1,451 analytical contacts. Equinoctial first-entry study passes 8/8 published tests |
| [Simple dynamics Monte Carlo](sdmc.md) | Orbital, rectilinear and position-only dynamics, seeded partitions and central limits | Two-sample consistency 53/53. Precision 5/53 at 524,288 trials. The [long run](#monte-carlo-precision) stopped with 50 passes, one failure and two unfinished cases |
| [Numerical brute-force simulation](simulation.md) | 200 orbital comparisons, force balances and an independent perturbed trajectory | External high-fidelity simulation equivalence remains unverified |
| [Covariance correlation](uncertainty.md) | Full 6×6 cross block, shared driver, residual checks and stage selection | [106/106 automatic plane results](verification.md#density-correlation-and-plane-accuracy) against independent mathematics. Both density examples pass within the combined 79/79 [uncertainty assertions](uncertainty.md#optional-pinned-fixtures) |
| [Maximum Pc and dilution](uncertainty.md) | Single missing object, finite-radius maxima and four scaling policies | Published Frisbee and Omitron checks, bounded searches retain unresolved peaks |
| [2D and 3D credibility](credibility.md) | Oblique disk minimum, sphere optimum and off-grid maximum | 64/64 plane and 64/64 spatial optima, with a separate [source comparison](credibility.md#direct-reference-checks) |
| [Automatic selection](multistep.md) | Forced, automatic, prevented, proxy, external and low-precision paths | The workbook agrees on 53/53 method families, 53/53 review states, 159/159 stage flag sets and 53/53 selected values. The exact code matches on 30/53 in the [Octave diagnostic](verification.md#direct-selector-diagnostic) |

## CARA method names

The [registry](methods.md#pinned-reference-identities) lists versioned
CARA identifiers. The corresponding native interfaces specify units,
dependence assumptions and probability models.

| Pinned method | Native entry point |
| --- | --- |
| PcCircle, PcCircleWithConjData | [pc::principal_circle, diagnostics::circle](pc.md#conjunction-diagnostics) |
| PcElrod, Pc2D_Foster | [pc::elrod](elrod.md), [pc::foster](foster.md) |
| Pc_CovXCorr, UsageViolationPc2D | [uncertainty::dcp](uncertainty.md), [hall::assess](hall.md) |
| Pc2D_Hall, Pc3D_Hall | [hall::two_dimensional, hall::three_dimensional](hall.md) |
| PcMultiStep, PcMultiStepWithSDMC | [multistep::run with analytical or sampled stages](multistep.md) |
| PcMultiStepWithPlots | [multistep::run with the SVG history example](../examples/visualization/orbital_study.cpp) |
| Pc_SDMC, Pc_MC_Kep2body_parallel | [sdmc::run, sample and aggregate](sdmc.md) |
| MC_Pc_limits | [sdmc::limits and sigma_limits](sdmc.md#timing-partitions-and-confidence) |
| FrisbeeMaxPc, PcDilution, DilutionMaxPc | [uncertainty::frisbee, dilution and maximum](uncertainty.md) |
| Uc2D_Credibility, Uc3D_Credibility | [credibility::disk, sphere and peak](credibility.md) |
| EphPc, EphemerisPc | [ephemeris_pc::evaluate with sampled trajectories or OEM data](ephemeris_pc.md) |

## Planar comparison

In the [ground review](verification/ground_review.md#c10-final-comparison-inventory),
all eight calculations met the 10⁻¹² relative tolerance on each of 53
verified CDMs and 128 synthetic encounters (seed 20261218). The largest
relative error in 1,448 comparisons was below 2.90 × 10⁻¹³.

The independent verifier rotates each original RTN position block in Decimal
arithmetic and projects the relative state with a Householder reflector.
It integrates Cartesian monomials using the moments of a unit disk or
a unit square. It checks convergence by varying the series degree and
working precision.

Record the Python version as well as the seed for exact synthetic replay.
Python 3.9.6 and 3.12.16 produced the same initial Gaussian vectors here.
Rounding in `math.hypot` changed 93 of the 128 normalized encounters.
Both full sets passed the same tolerances. The [recheck](verification/ground_review.md#american-english-recheck)
includes both versions.

On 49 of the 53 CDMs, the 10⁻¹² relative tolerance intervals around the
[archived and independent values](verification.md#high-precision-diagnostics)
do not overlap. No value can satisfy both comparisons on those rows.
The native disk uses compensated Cartesian differences and a stable
minor variance. It has no option to reproduce historical rounding.

An additional [pinned unit-test comparison](../validation/plane_reference.py)
passes all 33 positive Alfano assertions. Across the wider set of numeric
assertions, Elrod passes 15/18, the principal circle 20/30 and Foster 14/15.
Three tests use a negative, zero or infinite hard-body radius. Five expect
zero for invalid covariances where the native calculation reports a
conditioning or numerical error. On six positive-radius circle tests the
archived values differ by 1.88 × 10⁻⁹ to 2.76 × 10⁻⁴ relative. A second
integration, conditioning on the transverse coordinate in the miss frame,
agrees with all six native values to within 1.90 × 10⁻¹⁴ relative.
The original 10⁻¹⁰ comparison remains a failure for these six.

The [conjunction diagnostics comparison](../validation/geometry_reference.py)
tests both published cases. The first has a negative secondary covariance
eigenvalue. The native input check rejects it. The second passes all 17
independently computed fields. Against the archive, 15/17 agree on the
second case and the rejected case scores 0/17. The disk probability and
secondary condition number miss the archived 10⁻⁹ tolerance. The native
calculation uses the projected miss at closest approach. An independent
Cartesian moment calculation and eigenvalue search agree with the
native values to within 6.6 × 10⁻¹⁵ relative.

## Agreement with the CARA workbook

The two tolerances answer different questions. The 10⁻¹² relative
tolerance checks Conjkit against the [independent calculation](#planar-comparison).
[CARA's selector test](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/UnitTests/PcMultiStep_UnitTest.m)
applies the same tolerance to check that CARA's code reproduces its own
archived values. Agreement between the two implementations uses the
tolerance that CARA's plane routine requests from [its adaptive integral](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcCircle.m#L586),
10⁻⁶ relative with an absolute floor of 10⁻³⁰⁰. A value agrees when its
difference is within the larger of the two terms. Both values come from
that source. Neither was chosen from the measured differences.

| Comparison with the workbook | Agree | Largest relative difference | Median | Changed decisions |
| --- | ---: | ---: | ---: | ---: |
| Forced Pc2D on 53 CDMs | 53/53 | 1.54 × 10⁻⁸, row 46 | 2.49 × 10⁻¹¹ | 0/212 |
| [CLI replay](../validation/README.md#replay-the-public-cara-files) of the 52 eligible public messages | 52/52 | 1.54 × 10⁻⁸, row 46 | 2.49 × 10⁻¹¹ | 0/208 |
| Selected plane values, 24 CDMs | 24/24 | 4.39 × 10⁻¹⁰ | 9.96 × 10⁻¹² | 0/96 |

Revision `bfa10e8` produced these values with Apple Clang 17 on arm64.
The largest absolute difference is 8.99 × 10⁻¹³, on row 8. The workbook
values range from 3.86 × 10⁻¹⁶⁸ to 0.0212, and four are below 10⁻¹³. An
absolute tolerance of 10⁻¹³ alone would accept an estimate of zero for
those four. The other 29 selected values are Hall counts. They agree
with the workbook at CARA's 10⁻³ relative tolerance.

The two implementations do not reproduce each other to twelve digits.
The strict comparators in `validation/` still require 10⁻¹², exit with
status 1 and list every difference. On 49 rows no value can meet 10⁻¹²
against both the workbook and the independent calculation, as
[described above](#planar-comparison). The
[error budget](../validation/native_trace.md#all-case-error-budget)
separates the decoding, rotation, projection and integration stages.
The CLI replay needs only a clone and the public CARA files.

## Orbital comparison

The [reference selector tests](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/UnitTests/PcMultiStep_UnitTest.m)
use relative tolerances of 10⁻¹² for the plane and 10⁻³ for both Hall methods.
The [driver](../validation/orbital.py) assumes independent errors, runs
automatic selection under the single-entry assumption, then requests all
analytical stages. The [forced comparison](../validation/native_trace.md)
allows zero position–velocity cross blocks. The default [orbital selector](multistep.md)
stops after the plane for such inputs and requires review.
The driver records raw counts and capped estimates separately
and checks the three usage bits, method family, review state and value.
The workbook flags identify the family only. Native codes are in tenths
(25 denotes 2.5).

| Native automatic method | Expected rows | Family match | Agree with the workbook |
| --- | ---: | ---: | ---: |
| Plane, code 10 | 24 | 24 | 24 |
| Full reduction, code 25 | 26 | 26 | 26 |
| Extended integration, code 35 | 3 | 3 | 3 |

The plane uses the [agreement tolerance](#agreement-with-the-cara-workbook)
and both Hall methods use 10⁻³. The largest relative difference among
the 24 plane selections is 4.39 × 10⁻¹⁰. The driver's strict score holds
the plane to 10⁻¹² and exits with status 1.

Rows 53 and 54 retain the time-offset warning. The largest forced 3D
relative error was 9.08 × 10⁻⁴. On [row 52](hall.md), forcing a reduction
gives a different result. In the [Octave peak check](../validation/peak_reference.py),
CARA's default refinement selects a peak outside the segment. With two
to four refinements CARA selects the in-segment peak and agrees with the
native reduction within 4.59 × 10⁻⁵ relative.

Each branch is also checked against the inclusive cuts 10⁻⁸, 10⁻⁷,
10⁻⁶ and 10⁻⁴. The 53 automatic values give the same 212 decisions.
Of 636 forced comparisons, three differ. On row 52 the reduction moves
from 1.79796070019 × 10⁻¹¹ in the workbook to 1.31192364096 × 10⁻⁶
locally, crossing the three smallest cuts. The selected 3D value is
1.30948081678 × 10⁻⁶. The workbook's 3D value is 1.30994468986 × 10⁻⁶.
These research comparisons supply no independent operational bound.

The [trace comparison](../validation/native_trace.md) scores attempted
stages and exact codes. In the [direct Octave run](verification.md#direct-selector-diagnostic),
53/53 families and 30/53 codes agree. Native refinement accounts for
the 23 differences between codes 20 and 25. In the [full Octave run](verification.md#full-octave-comparison),
all 212 automatic decisions agree in each density setting. With correlation
enabled the 3D differences exceed 0.1% on rows 53 and 54. [Rate replay and
direct integration](verification.md#correlated-3d-counts) support the joint
expansion point on these encounters. No trusted MATLAB capture is available.

## Monte Carlo precision

The [independent row 45 study](../validation/rare_event.md) used two
fixed runs of 65,536 weighted draws. The primary estimate was
1.65238 × 10⁻⁷ with an approximate 95% sampling interval of
[1.63909, 1.66567] × 10⁻⁷ under the native model. The archived estimate
was 1.49750 × 10⁻⁷. Its sampling uncertainty is separate. The original
fixed-reference failure stands.

The [Kepler comparison](../validation/kepler_reference.py) uses 3,922,995
predeclared draws for the eight [published first-entry tests](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/MonteCarloPc/UnitTests/Pc_MC_Kep2body_parallel_UnitTest.m).
It excludes overlaps at the start of the interval. All eight estimates
passed the published 10% relative tolerance. The largest difference was
5.40% in case 10. Its 1,892 first entries in 44,945 draws gave 0.042096
with a 95% Clopper–Pearson interval of [0.040258, 0.043993]. The published
estimate of 0.044499 lies above that interval. The other seven published
estimates fell within their respective intervals. The intervals account
for sampling uncertainty in the native draws only.

At 262,144 trials per CDM (13,893,632 total), all 53 central 99.99%
Clopper–Pearson intervals contained the archived estimates. Only rows
3, 6 and 8 had both endpoints within 10% of the native estimate. Sixteen
cases had zero hits. These supply upper confidence limits and require
review.

A second stream ran 524,288 trials per case, 27,787,264 in total.
All 53 studies passed the [CARA two-sample check](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/UnitTests/PcMultiStepWithSDMC_UnitTest.m)
at the published 0.001 cutoff. The smallest p-value was 0.01003.
All intervals contained the corresponding archived estimate. Seventeen
studies had no hits. Rows 3, 6, 7, 8 and 15 met the 10% precision goal.
For very small probabilities the statistical test has limited power.

The long study fixed each count at the ceiling of 2,000 divided by the
archived event fraction before sampling. Each batch used up to 20 million
trials with Philox key `0x434A4B020000 + (batch << 16) + row` starting at
batch zero. The 21 cases within the original cap recorded 41,668 hits in
138,248,007 draws. All passed and count toward the long run.

**Of 53 cases, 50 passed, one failed and two remain unscored.** The
run stopped with 105,086,388,527 of 123,908,463,016 planned trials saved.
The 51 complete cases recorded 102,743 hits in 87,206,388,527 draws.
All 51 met the 10% precision requirement, overlapped the archived interval
and passed the adjusted two-sample test at 0.001. The largest relative
endpoint distance was 9.2323%. The smallest p-value was 0.0111893.

Row 45 recorded 2,205 hits in 13,355,592,655 draws. Its 99.99% central
interval was [1.51771692, 1.79210626] × 10⁻⁷. The archived estimate
of 599 hits in four billion draws was 1.4975 × 10⁻⁷, below that interval.
The two-sample p-value was 0.0316492. The point check treats the archive
as fixed. The two-sample check accounts for variation in both estimates.
The workbook omits its exact sampling window. The discrepancy remains
open. To reproduce the native limits without sampling, run
`conjkit_orbital --limits 2205 13355592655` from the validation build.

A [separate audit of the saved counts](../validation/cohort_audit.md)
reproduces the original decisions without new sampling. The fixed
binomial upper tail on row 45 is 3.37153 × 10⁻⁶. The supplementary
two-sided conditional comparison gives 0.035035. It assumes fixed
sample sizes, which limits interpretation given the archive-dependent
design. The failed point-containment check remains in force.

Row 41 saved 894 of 908 batches. Row 42 saved none in this campaign.
Both remain unscored. The [evidence ledger](verification/ground_review.md#stopped-study-inventory)
distinguishes the original draws, rescored limits and independent checks.
The [checkpoint procedure](../validation/README.md#long-monte-carlo-studies)
describes how to verify saved batches. A [separate pilot](../validation/cohort_audit.md#small-replication-pilot)
reproduced counts across execution orders for 32,772 distinct trials on
four rows. None met the precision requirement.

An independent fixed-size study used different keys on three cases and
met both the coverage and precision checks on each.

| Sheet row | Trials | Hits | Reference Pc | Native central interval |
| --- | ---: | ---: | ---: | --- |
| 2 | 3,200,000 | 1,931 | 0.000611125 | 0.00055149 to 0.00065866 |
| 3 | 460,000 | 9,743 | 0.0216087 | 0.0203642 to 0.0220184 |
| 26 | 13,000,000 | 2,040 | 0.000150561 | 0.000143768 to 0.000170884 |

These studies use Gaussian equinoctial elements and continuous two-body
contact. The same Cartesian moments used directly for Gaussian draws
produced zero hits on rows 20–22, 27 and 49 in a diagnostic trial.
The change of variables affects the distribution along a curved orbit.
Specify the coordinates and preserve the seed and study settings.
These trials assess statistical consistency. The archived studies collectively
used 85,287,810,000 trials. Their exact sequences have not been reproduced.

## Ephemeris comparison

All [six quantities](ephemeris_pc.md#reproducing-the-high-speed-orbital-example)
agree within 10⁻³ relative with an independent integration of the external
rate function. None match the published targets at three significant digits.
The original routine in Octave reproduces all six published assertions.

The full-day test uses two high-relative-velocity LEO OEMs with 2,969
source epochs per object, a 20 m combined radius and 15 passages. The
native count is 0.000255835892. A finer time mesh, wider tail screening
and stricter convergence test change it by 6.95 × 10⁻¹³ relative.
The published target is 0.000258. Integrating
the external rates on uniform passage grids gives 0.000255835837, within
2.16 × 10⁻⁷ relative of the native count. This change in time quadrature
accounts for most of the difference from the published value.

The [seven-epoch crossing](ephemeris_pc.md#seven-epoch-crossing) isolates
the effects of frame rotation, zero velocity variance and quadrature.
The orbital count agrees with the refined CARA calculation within
0.000024% for both velocity variances tested.

## Reproduction

The [validation instructions](../validation/README.md#orbital-and-region-studies)
give the build commands and inputs. The [verification record](verification.md)
covers clean installs, compilers and sanitizers. No NASA fixture, binary
library or MATLAB runtime is required by the installed package.
