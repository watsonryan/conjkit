<!--
@file hall_coefficients.md
@brief Separate the coefficient, integration and nonlinear terms of the correlated Hall differences.
@author Watson
-->

# Correlated Hall coefficient check

On rows 53 and 54, the native correlated 3D counts exceeded the CARA
counts in Octave by **0.292234% and 0.326150%**, respectively. Only row
52 met the 0.1% tolerance. In the [coefficient study](hall_coefficients.py),
moving the linearization point changed the position density enough to
raise the two counts by 0.355512% and 0.395047% of their Octave values.
Refining the integration reduced those differences.

Use the [three encounters](hall_geometry.md), time windows and environment
from the [wider branch search](hall_geometry.md#wider-branch-search-and-time-support).
Keep the JSON private. No trials or new external engine calls are required.

```sh
python3 -B -m unittest -v validation.test_hall_coefficients
python3 -B validation/hall_coefficients.py --handoff "$HANDOFF" \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" --study "$STUDY" \
  --capture "$CAPTURE" > "$STUDY/hall-coefficients.json"
```

## Calculation

The [pinned CARA implementation](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/Pc3D_Hall.m#L831-L879)
finds the expansion point with separate object covariances and includes
the density cross term in the resulting covariance. Conjkit includes
that dependence in the coincidence solve as well. For both choices the
diagnostic propagates the full joint covariance to the sphere.

Write the local relative state as a Gaussian with position and velocity
means \(r_0,v_0\), position covariance \(A\), velocity-position block
\(B\) and velocity covariance \(C\). For a sphere point \(x\), the
conditional mean velocity is \(v_0+BA^{-1}(x-r_0)\) and the residual
velocity covariance is \(C-BA^{-1}B^T\). The inward flux is the
position density times the conditional expectation of the positive
inward normal speed, integrated over the sphere.

Each profile uses four bits to select coefficient groups in this order.

1. Position mean
2. Position covariance
3. Conditional velocity intercept and slope together
4. Conditional velocity covariance

A clear bit uses the expansion point from the separate covariance
blocks. A set bit uses the joint covariance. Only the two unmixed
profiles represent the Gaussian models. The other 14 measure sensitivity.
Averaging count changes over 24 update orders splits interaction terms
symmetrically. Opposing terms can be large, so individual contributions
cannot establish modeling bias.

Within each run, all 16 profiles use the same quadrature nodes.
The first run uses 24 time nodes and the captured 5,810-direction rule.
Three more runs split the sphere at the hemisphere boundary normal to the
joint model's conditional velocity at zero separation. They use 24 or 48
polar nodes per hemisphere and twice that many azimuths. The final run has
32 time nodes and 9,216 directions. Every profile agrees with its refined
value within the original 10⁻⁵ local refinement criterion. The independent
direct crossing calculation uses the nonlinear Kepler map on the same
dominant branch and a level-three sparse grid. A [separate rerun](hall_geometry.md#direct-nonlinear-crossing-integral)
supplies the level-four check.

## Signed increments

Each increment is a percentage of the original Octave count for that row.
The first step refines the time and surface quadrature with the expansion
point fixed at the separate-covariance solution. The next two
columns switch the Gaussian coefficients. The final two changes compare
the joint Gaussian calculation with nonlinear crossings and those crossings
with the native result. Full-precision increments sum to the observed
native minus Octave difference.

| Row | Integration | Position density | Conditional velocity | Joint to nonlinear | Nonlinear to native | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 52 | −0.035467% | +0.015738% | −0.000292% | −0.000633% | +0.000631% | −0.020023% |
| 53 | −0.062497% | +0.355512% | −0.000782% | +0.000525% | −0.000524% | +0.292234% |
| 54 | −0.068201% | +0.395047% | −0.000696% | −0.000272% | +0.000272% | +0.326150% |

The mean and covariance contributions to position density were +40.982518%
and −40.627005% on row 53, and +15.319155% and −14.924108% on row 54.
Their large cancellation explains the sensitivity to a small change in
linearization point. The refined joint Gaussian counts differed from the
native results by less than 1.7 × 10⁻⁸ relative on all three rows.
Their differences from the level-four nonlinear integrals were +5.91 × 10⁻⁶,
−5.23 × 10⁻⁶ and +2.71 × 10⁻⁶ relative on rows 52, 53 and 54, respectively.
These local comparisons support the joint model on the tested branch.
They cannot rule out other crossings, bound the tails or establish
agreement with MATLAB.
