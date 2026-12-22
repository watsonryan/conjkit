<!--
@file sequence.md
@brief Trace conditional ground studies, their assumptions and every retained fallback.
@author Watson
-->

# Conditional ground studies

`sequence::run` selects an estimate from caller-supplied stages and
records why each stage ran, failed or required review. Link
`conjkit::probability` and include [sequence.hpp](../probability/include/conjkit/sequence.hpp).
Use [multistep](multistep.md) to derive diagnostics and run the built-in
orbital calculations.

The [installed rate example](../examples/rate_study.cpp) links a projected disk,
an analytic time reduction and a finite rate history. For its straight pass
all three estimates are about 0.393469340287. A constant random position
offset along each straight path allows at most one entry.
After [building the examples](../examples/README.md), run these commands
from the repository root.

```sh
build/examples/bin/rate_study
build/examples/bin/rate_study --csv > build/rates.csv
```

Use the CSV to inspect the sampled curve, mesh order and refinement changes.
The example uses a synthetic 3,600-second reference interval, a fixed window
and an illustrative definition of rate width. Changing windows changes
which inward crossings are counted.

## Preparing inputs

Keep a [manifest](evidence.md) for the distributions, geometry, time bounds,
options, engine revisions and diagnostics used in one call. Supply stage
functions that use these same inputs. An absent engine or empty result
records an unsuccessful attempt when that method is requested. Store each
engine's typed errors, raw inputs and complete numerical histories in
the caller alongside the trace. Exceptions from supplied functions
propagate to the caller.

`applicability` converts an externally established encounter window,
shorter period and log probability correction into indicators. Duration
and maximum absolute time offset are divided by the period and capped
at one. The inaccuracy indicator is 1 − exp(−|log correction|).
`disagreement` measures absolute difference divided by the mean, treating
two zeros as equal. Stage providers are responsible for establishing
their own measurement conventions.

| Stage | Default duration limit | Default offset limit | Inaccuracy limit |
| --- | ---: | ---: | ---: |
| Plane | 0.02 | 0.01 | 0.02 |
| Time reduction | 0.05 | 0.10 | 0.10 |
| Time integration | 0.50 | 0.75 | 0.01 |

[`sequence::Plan`](../probability/include/conjkit/sequence.hpp) defines these defaults
for `conjkit-sequence-v3`. They have no mission-specific calibration.
The [pinned CARA selector](https://github.com/nasa/CARA_Analysis_Tools/blob/4d1d54e69f8c425084c6b9dba0ff76ed9201badd/DistributedMatlab/ProbabilityOfCollision/PcMultiStep.m)
provides a reference for comparison. Full SDK equivalence remains unverified.

The trace records each stage's actual domain and which later stage, if
any, resolved each review issue. A warning about shared covariance survives
a successful reduction. If the covariance is unusable, the selector skips
stages that depend on it. An independent sampling engine may still run
when `engines.independent_sample` is true. The [velocity covariance
check](multistep.md) has a separate stop condition. When
`engines.invalid_velocity_covariance` is true, the selector retains
available plane evidence for review and skips all later stages,
including forced sampling.

## Reading the trace

The enum stores tenths, so code 36 represents method 3.6. The trace keeps
the initially supplied or calculated probability, any proxy, each raw count,
the analytical selection and the final adoption separately.

1. Use a supplied first probability unless recomputation is forced. Unknown
   diagnostics request escalation. A strict excess over a limit or a
   covariance issue marks a violation. A supplied proxy (1.5) takes
   precedence over log scaling (1.1) for diagnostics. The trace stores
   the proxy, its origin and comparison with `proxy_at`. Neither proxy
   can replace a probability or suppress escalation. Log scaling uses
   the natural logarithm of the positive input. A nonzero adjustment to
   zero or a result below representable range suppresses the scaled proxy.
2. Any plane violation, missing estimate or missing applicability
   information requests reduction. The three
   reduction codes distinguish ordinary (2), full surface (2.5) and plane
   approximation (2.6). Missing probabilities and failed diagnostics
   keep the review open. Two successive count-only estimates leave both
   output limitations unresolved until a probability becomes available.
3. A failed or flagged reduction requests time integration. Failed
   reductions and excessive time indicators request an extended window
   (3.5), unless explicitly overridden. Otherwise code 3 uses the usual
   window. The provider must actually implement both window requests.
4. A preceding 2.6 result, or excessive angular error with a sufficiently
   consistent alternative plane count, can lead to 3.6. The original
   integral remains in the trace and the selected value comes from the
   reduction. Its violations stay visible. An angular warning that led to
   substitution remains in the trace with the reduction as its resolver.
   A failed stage never acquires the domain of a supplied but unused prior.
   A callback returning `State::missing` records a missing-support reason.
   The small-count exception
   below 10⁻¹⁵ applies outside the branch comparing a successful non-plane
   reduction to its alternative.
5. Sampling is disabled by default. Automatic sampling runs if the plane
   estimate or selected probability is missing, review remains open, or
   the probability reaches `sample_at`. Forcing sampling also requests
   reduction and integration.
   Conflicting forced and prohibited stages reject the plan. Successful
   native trials (4) and [external products](bfmc.md) (5) keep their counts
   and separate one-sided limits. The sample fraction and central interval
   are recorded independently. Adoption requires positive hits and both
   central endpoints within `sample_relative_target` of the fraction in
   relative terms. Absent policy, failed limits or insufficient precision
   leave the prior selection in place with review required.
   Even when precision is met, `applicability_review` retains independent
   model and covariance warnings. The trace keeps the applied target.
   Check `sample_state` for execution and `precision` for adequacy.

The selected estimate can remain absent after a successful numerical
calculation. [Entry counts](rates.md) require an additional probabilistic
assumption. A zero sample fraction can have a substantial upper confidence
limit. Neither a selected result nor a false review flag authorizes action.
