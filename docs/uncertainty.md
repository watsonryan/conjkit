<!--
@file uncertainty.md
@brief Interpret common density error and bounded covariance scale experiments.
@author Watson
-->

# Uncertainty studies

Use `correlate` for shared density errors in position or `dcp` for the
full Cartesian state. When one covariance is missing, `frisbee` estimates
a replacement along the miss direction. Use `maximum` or `dilution` to
test how the disk probability changes when standard deviations change.

Link `conjkit::uncertainty` and include
[uncertainty.hpp](../probability/include/conjkit/uncertainty.hpp). Supply SI inputs.

## Common density error

`correlate` models one fractional density driver per object. Supply each
positive standard deviation and the inertial position sensitivity in meters
per unit fractional error. Their product is the one-sigma vector g. The
marginals must already include that error. The algorithm checks that
subtracting ggᵀ leaves a positive definite residual in each object.
For correlation ρ in [−1,1] the primary-secondary block is ρ g₁g₂ᵀ.
Subtract the block and its transpose from the sum of marginal covariances
to obtain relative position covariance.

The result includes both drivers, the cross block and the independent
and correlated [encounter projections](geometry.md).
Inspect each disk outcome independently. Opposite sensitivity signs can
increase relative variance even with positive density correlation.
No density estimate or calibration is inferred from a message.

The returned cross block is rounded to binary64. Both `correlate`
and `dcp` retain product residuals through the plane projection. The
six-component relative covariance from `dcp` also retains these residuals.
For example, a common displacement of 2¹⁵ − 2⁻¹⁴ m in two marginal
variances of 2³⁰ m² leaves a relative variance of 8 − 2⁻²⁷ m². Rounding
the squared displacement first gives 8 m². For CDM inputs use the
[RTN density helper](multistep.md#shared-density-uncertainty) to preserve
the original direction information through projection.

## Replacement and scaling

`frisbee` tests a rank-one replacement of one marginal along the miss
vector m. For each candidate replacement compute q = mᵀ C⁻¹ m using the
other object's unchanged covariance. If the larger q exceeds one, use
(1 − 1/q) mmᵀ as the replacement for that case. The primary is replaced
on a tie above one. Otherwise keep the supplied pair. The combined
covariance enters a finite-radius disk calculation. This experiment does
not prove a global maximum for finite radii.

`maximum` scales the primary, secondary or both standard deviations
through a bounded range containing one. The covariance multiplier is
the square of that factor. The study compares the nominal result with
16 log-spaced probes, then refines around the best sample with a ternary
search in log scale. It retains every trial, including unrepresentable
scales. `converged` requires every trial to succeed and the final log-scale
bracket to meet the width tolerance. Other peaks can lie between probes.
`diluted` requires convergence, a peak factor below one and
\(P_{\rm peak}>P_{\rm nominal}(1+10^{-12})\). For a bound over all
positive multipliers of the entire relative covariance, use the
[common-scaling upper bound](scaling.md).

## Full Cartesian density correction

Use `State` for each inertial Gaussian at the same epoch and in the same
frame. Position comes first, followed by velocity. The primary-secondary
cross block has primary rows. Supply a fractional density standard deviation
and a six-component inertial sensitivity in meters and meters per second
per unit fractional density error. Rotate both RTN triples before calling
this API. Each marginal already includes its density contribution.

`cross_covariance` checks both full marginals and each remainder after
removing that object's driver outer product. A zero standard deviation
is explicit zero response. Missing driver data require a separate choice
of model. The covariance check uses compensated, scaled elimination.
Exact zero pivots require a zero remaining column. Unresolved positive
pivots and negative pivots fail. The correction uses
\(X=\rho\,g_1 g_2^T\) with default \(\rho=1\).

`relative` validates the 12 by 12 joint covariance before forming
\(P_1+P_2-X-X^T\) and the secondary-minus-primary mean. Pass
`encounter::Independent{}` or a full `Matrix6` cross block.
A default-constructed dependence leaves the model unspecified and fails.
The resulting Gaussian must support velocity conditioning for flux
calculations. `dcp` returns both full distributions and both disk
calculations. Each disk uses its own compensated position projection and
frozen covariance during closest-approach adjustment. Keep the original
marginals and supply the cross block once to a joint orbit or sampling
model. Applying the same correction again would double-count it.

## Missing covariance and dilution

`project(a,b,limits)` prepares two separate plane marginals.
When only one covariance is known, use `project(known,other_state,limits)`
and pass that single projected plane to `frisbee` with the identity of
the missing object. This path keeps the known marginal and assigns zero
added variance when its squared Mahalanobis distance is at most one.
For both overloads an additional `pc::FosterOptions` argument selects
a [Foster](foster.md) circle, enclosing square or equal-area square. The
square axes follow the projected miss, with an explicit zero-miss policy.

```cpp
#include <conjkit/uncertainty.hpp>

namespace u = conjkit::uncertainty;
const u::Pair pair{{2., 0.}, {4., 0., 4.}, {1., 0., 1.}};
const auto study = u::dilution(pair, {1.}, {.scales = u::Scaling::separate});
```

`dilution` runs common, primary-only, secondary-only or two separate
one-dimensional experiments. Separate scaling preserves both profiles.
Each trial scales a standard deviation, so the covariance multiplier is
the square of the trial factor. One marginal may be exactly zero.
At zero scale the retained marginal determines the mass. With no
retained covariance, the Gaussian limit is one inside the disk, one
half at tangency and zero outside. A row marked `rounded` uses a
Gaussian tail bound when the disk evaluator reports range loss.

The search samples factors by successive halvings and optionally doublings,
then refines the best bracket in log scale. Set `search_growth` to study
factors above one too. A diluted peak must be below unit scale with
\((P_{peak}-P_{nominal})/P_{peak}\) greater than the requested threshold,
which defaults to 0.001. `maximum_pc` is the highest diluted value, or
nominal when neither experiment is diluted. The flags are 10 for primary,
1 for secondary, 11 for both or common scaling and 0 for neither. Budget
exhaustion leaves `maximum_pc` and `flags` absent. The chosen bracket and finite
sampling limit what this search can resolve.

For the example, the optimal combined isotropic variance \(v\) solves
\(I_0(2/v)=2I_1(2/v)\). Its value is 1.7251493433373415 square meters.
An independent noncentral chi-square series gives a peak of
0.09225914613662605 and nominal probability 0.06505223538802784.
[Tests](../tests/uncertainty.cpp) also cancel a known shared position
shift analytically and check every velocity block and the driver order.

## Optional pinned fixtures

Run `python3 validation/uncertainty_reference.py CARA_ROOT BUILD/test_uncertainty`
with a local Git object database for the revision identified in
[validation](../validation/README.md). The checker reads immutable blobs,
including both explicit DCP examples, eleven Alfano paired Frisbee
inequalities, two published missing-secondary disks, 56 equal-area
square comparisons and all five Omitron dilution events with three
further flag checks. It compares the stated absolute or relative tolerances and
exact flags. For the two rotating-frame fixtures only, it uses inertial
axes aligned to Earth at the sample instant and adds the nominal Earth
rotation term to each velocity. Polar motion and length-of-day variations
are omitted in this 0.5% fixture check. It supplies no general terrestrial
frame transformation or density estimate from incomplete message fields.

## Sources

The reference implementations in the pinned CARA release are [Pc_CovXCorr](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/Utils/CovarianceDeCorrelationCode/Pc_CovXCorr.m),
[PcDilution](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/Maximum2DPc/PcDilution.m), [DilutionMaxPc](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/Maximum2DPc/DilutionMaxPc.m) and [FrisbeeMaxPc](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/Maximum2DPc/FrisbeeMaxPc.m).
The first three cite the first three papers below. FrisbeeMaxPc names its
method without a citation. The pinned release holds the fourth paper.

- Casali, S. J., et al., "Effect of Cross-Correlation of Orbital Error on
  Probability of Collision Determination," AAS 18-272, 2018
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Casali_etal_2018_Cross_Correlation_of_Orbital_Error.pdf)).
- Hejduk, M. D., Snow, D. E., and Newman, L. K., "Satellite Conjunction
  Assessment Risk Analysis for 'Dilution Region' Events: Issues and
  Operational Approaches," Space Traffic Management Conference, 2019
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Hejduk_Snow_2019_Dilution_Region_Events.pdf)).
- Alfano, S., "Relating Position Uncertainty to Maximum Conjunction
  Probability," The Journal of the Astronautical Sciences, Vol. 53, No. 2,
  pp. 193-205, 2005
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Alfano_2005_Relating_Position_Uncertainty_to_Maximum_Conjunction_Probability.pdf)).
- Frisbee, J. H., "An Upper Bound on High Speed Satellite Collision Probability
  When Only One Object Has Position Uncertainty Information," AAS 15-717, 2015
  ([copy in the pinned release](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/References/Frisbee_2015_PofC_with_Single_Object_Pos_Uncertainty.pdf)).

[Method coverage](coverage.md) records where this implementation agrees with
and differs from that reference.
