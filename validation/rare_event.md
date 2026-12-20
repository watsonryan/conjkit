<!-- @file rare_event.md
@brief Investigate the row 45 SDMC discrepancy with importance sampling.
@author Watson -->
# Independent row 45 probability estimate

The [stopped study](cohort_audit.md) failed fixed-point containment on
row 45. This diagnostic estimates first contact under the native sampling
model. It cannot revise that result, score rows 41 and 42 or establish
agreement with the archived experiment.

## Fixed design

Use Python 3.9 or later and NumPy. The full run reads the original
row 45 CDM from `DataFiles/PcTestCaseCDMs` and checks its SHA-256 against
the [frozen roster](expected_141560e.csv). The controls run without that file.

```sh
python3 -B -m unittest validation.test_rare_event -v
python3 -B validation/rare_event.py --controls-only
OPENBLAS_NUM_THREADS=1 python3 -B validation/rare_event.py \
  --fixtures "$CARA/DataFiles/PcTestCaseCDMs" > rare-event.json
```

Exit 0 means the requested calculations finished and the two analytic
controls fell within five standard errors of their exact probabilities.
Exit 1 means a control failed, exit 2 signals invalid data or an
unresolved calculation, and exit 3 means a missing input or NumPy.

Fix 32 batches of 2,048 draws per run and use NumPy PCG64. The Rayleigh
disk and translated rectangle controls use seeds 0x434B4500 and 0x434B4501.
The primary and sensitivity estimates use seeds 0x434B4502 and 0x434B4503.
Stop at the assigned counts regardless of precision. Abort on invalid
inputs, unsupported dynamics, unresolved classifications or invalid weights.
Never drop a draw, tune a proposal after sampling, pool the two estimates
or resume the stopped simulation.

Use both RTN covariance matrices, including velocities, with zero cross
covariance. Convert each factor to equinoctial coordinates with the epoch
Jacobian. Propagate Gaussian element errors by nonlinear Kepler motion
with GM = 398600.4418 km³/s². Count any separation at or below the CDM
radius of 7 m on the closed interval [−67.21892927706858,
112.78107072293142] s relative to TCA. The limits come from the original
96d61b5 [summary](cohort_audit.md#recorded-results), SHA-256
`303c283be6de144cca11c3b5b05772557a22ac5a5d89877e5feab593042fa749`.

Use the [Python orbit map](hall_nonlinear.py) independently of the C++
sampler and its contact search. At the local minimum-norm coincidence,
project out relative velocity. Rotate the twelve independent standard
normals using the right singular vectors of that projected position
Jacobian. Only two directions affect the local miss to first order.
In those directions choose a mixture of 5% original standard normals and
95% independent normals centered on coincidence. Set each local standard
deviation to 0.6 times the radius divided by its singular value, then
repeat separately at scale 1.0. Leave the remaining ten normals unchanged.
The proposal has full support and bounds the target-to-mixture ratio by 20.

Average the product of that likelihood ratio and the nonlinear hit
indicator over **all** draws. Report the sample standard error of these
products and an approximate two-sided 95% normal interval, alongside the
standard error from independent batch means. The effective sample size
uses squared total hit weight divided by the sum of squared hit weights.
Binomial intervals do not apply to these products. They can have rare
large contributions, and sample errors can miss unsampled modes. The
intervals quantify sampling error only, without simultaneous coverage.

For each draw, bound relative acceleration A by the sum of the pericenter
accelerations. With midpoint separation R, relative speed V and half-width
H, half the squared range has second derivative at least
`m = max(V − AH, 0)² − A(R + VH + AH²/2)`. Require m positive. A point
inside the sphere proves contact. With slope g at a candidate, subtracting
`g²/m` from the squared range gives a lower bound for the minimum squared
range. A constrained minimum at an endpoint needs no subtraction.
Use a numerical guard at the radius and reject unresolved draws. This
check uses binary64 arithmetic without a certified roundoff bound.

Compare to a separate [surface integral](hall_nonlinear.py) with angular
order 6 and sparse levels 1 and 2. It shares the orbit map and estimates
inward crossings on the local branch without the finite time cut. It
cannot rule out distant crossings or initial occupancy.

## Recorded results

Python 3.9.6 and NumPy 1.26.4 gave the following estimates. Probability,
standard error and interval columns use units of 10⁻⁷. The hit count is
under the proposal and has no direct binomial interpretation for the CDM.

| Run | Proposal hits | Effective sample size | Probability | Standard error | Approximate 95% interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rayleigh disk | 46,669 | 39,840 | 1.50730 | 0.00473 | [1.49803, 1.51657] |
| Translated rectangle | 50,941 | 25,451 | 3.31187 | 0.01624 | [3.28004, 3.34369] |
| Row 45 primary | 46,842 | 31,155 | 1.65238 | 0.00678 | [1.63909, 1.66567] |
| Row 45 sensitivity | 24,301 | 19,266 | 1.63094 | 0.00987 | [1.61159, 1.65029] |

The two control probabilities are 1.51249989 and 3.31498605 in the same
units. The two row 45 estimates differ by 1.79 combined standard errors.
The local crossing integrals were 1.643513628 and 1.643513630, both
inside both sampling intervals. The primary estimate is close to the
stopped native fraction of 1.65099. The archived fraction of 1.49750 is
below both intervals, which exclude the archive's own sampling uncertainty.
For scale, the primary estimate would imply about 661 expected hits in
four billion independent draws under this model. The archive recorded 599.
Its time window and stopping history remain unknown. These calculations
cannot distinguish a model difference from sampling variation.

Two runs on macOS 15.7.3 arm64 with one OpenBLAS thread reproduced both
hit counts. The probability estimates differed by less than 2 × 10⁻¹¹
in relative terms. Reproduction is numerical. The JSON bytes can vary.
