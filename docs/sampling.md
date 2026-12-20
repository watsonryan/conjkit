<!-- @file sampling.md
     @brief Describe the fixed-size projected Gaussian study and binomial limits.
     @author Watson -->

# Fixed-size sampling studies

Use the host-only [sampling API](../probability/include/conjkit/sampling.hpp) to estimate
the same probability as [disk integration](pc.md) by Monte Carlo. Each draw
from the supplied two-dimensional Gaussian counts as a hit if its distance
from the origin is at most the combined radius. For orbital dynamics, see
[SDMC](sdmc.md) and [perturbed trials](simulation.md).

## Precision and applicability

For independent Bernoulli trials, `sampling::fixed` reports separate
one-sided limits at confidence \(c\) and a central interval at nominal
confidence \(c\). Each central endpoint uses \((1+c)/2\). To meet a
relative precision target, the study must record at least one hit and both
central endpoints must lie within the declared fraction of the estimate.

The selector, SDMC and numerical simulation use this same test. The caller
must verify the trial model, time window, partition coverage and fixed
sample size. The test cannot establish clearance. Weighted trials and
sequential stopping require different statistical procedures.

## Running a study

Choose the plane, positive disk radius, seed and total trial count before
starting. Partition the global index interval into nonempty, disjoint ranges.
The workers can execute in any order. Sort their results by first index and
pass them to `aggregate` before calculating a confidence limit.

```cpp
#include <conjkit/sampling.hpp>
#include <array>
#include <cstdio>

int main() {
    using namespace conjkit::sampling;
    constexpr Study study{{{0., 0.}, 1., 0., 1.}, 1., 0x123456789abcdef0ULL, 8192};
    const auto second = disk(study, 4096, 4096);
    const auto first = disk(study, 0, 4096);
    if (!first || !second) return 1;
    const std::array shards{*first, *second};
    const auto counts = aggregate(study, shards);
    if (!counts) return 2;
    const auto limits = clopper_pearson(*counts, .95);
    if (!limits) return 3;
    std::printf("Observed frequency %.8g. One-sided 95%% upper limit %.8g.\n",
                double(counts->hits) / double(counts->trials), limits->upper);
}
```

The example yields 3,273 hits in 8,192 trials on the tested build. For the
centered unit Gaussian in the unit disk, the analytic probability is
\(1-\exp(-1/2)\). The [tests](../tests/sampling.cpp) also check a correlated
Gaussian and a range beginning at index 1,000,000,000.

The total count may range from 1 through 34,359,738,367. Each call processes at
most 1,000,000 trials. Aggregation rejects gaps, repeats, overlaps, invalid
counts and mismatched inputs. Preserve the study definition, shard boundaries,
hits, build, platform, math library and floating-point settings with the result.

## Statistical interpretation

For independent Bernoulli trials with one probability \(p\), a sample size
\(n\) fixed in advance, and a count of \(h\) hits, the API computes separate
one-sided Clopper–Pearson limits. Set \(\alpha=1-c\) for the requested
confidence \(c\). With \(X\) binomial, the lower and upper limits solve

\[
\Pr_{L}(X\ge h)=\alpha,\qquad \Pr_{U}(X\le h)=\alpha.
\]

The endpoint conventions are \(L=0\) at zero hits and \(U=1\) at all hits.
As in the [NIST description of exact binomial intervals](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm),
a two-sided equal-tail interval divides its error budget across both tails.
For 95% *two-sided* coverage, request 97.5% for each one-sided limit. Separate
one-sided limits at very low confidence may cross.

With zero hits, \(U=1-\alpha^{1/n}\). The function `zero_hit_trials` finds
the smallest positive \(n\) for which \(U\) is at most the target \(p_*\).
It bisects the integer trial count. The [boundary test](../probability/monte_carlo/sampling.cpp)
evaluates \((1-p_*)^n\le\alpha\) by repeated squaring, retaining a second
binary64 component to reduce roundoff. These are the minimum fixed sample
sizes for zero hits at 95% one-sided confidence.

| Target | Trials |
| --- | ---: |
| 10⁻⁴ | 29,956 |
| 10⁻⁶ | 2,995,731 |
| 10⁻⁷ | 29,957,322 |
| 10⁻⁸ | 299,573,226 |

A zero count still allows positive risk. Repeatedly checking the limit and
stopping when it crosses a target invalidates the fixed-size interpretation.
Sharing streams across cases can induce dependence. Joint claims require
a separate error budget. These limits address sampling noise conditional on
the model. They cannot account for model error, input uncertainty, generator
bias or an unobserved encounter.

## Numerical method and reproducibility

The exact-binomial construction uses numerical inversion. Each interior
endpoint takes at most 62 bisections through ordered binary64 encodings
between zero and one. Each probability evaluation starts at the binomial
mode and walks the ratios of adjacent masses in both directions. Each
step preserves a second binary64 component for the complement, probability
ratio, weight and sum. A common modal weight of 2²⁵⁶ keeps the final
subtraction in range even at the minimum normal binary64 confidence.
Successive ratios decrease away from the mode. Each walk stops
at the end of the support, at numerical underflow, or when its geometric
remainder estimate in modal units falls below the smaller tail target
times the square of binary64 epsilon. The cap is 2,000,000 terms per
direction. The implementation rejects
subnormal confidence levels and reports an error on budget exhaustion.
When a tail difference is too small to distinguish from accumulated
second-order roundoff, bisection chooses the conservative side. An exact
tie can therefore move a limit outward by one binary64 step. This is a
numerical safeguard. There is no certified floating-point enclosure.
The [independent check](../validation/test_orbital.py) starts at the
zero-success probability with 85-digit arithmetic. It checks both
endpoints and their immediate neighbors for five fixed studies.
The [sampling tests](../tests/sampling.cpp) also exercise marginal limits
at the minimum normal confidence. Large counts near half the trial total
can require millions of weight evaluations. Budget for interval inversion
separately from generating the trials.

Each trial uses the [Philox4x32-10 counter generator](https://www.thesalmons.org/john/random123/papers/random123sc11.pdf).
The two low-to-high words of the seed form the key. The counter comprises
the low and high words of the global trial index followed by two zeros.
Combine each consecutive output pair with its first word most significant,
retain the leading 52 bits and use the midpoint of the corresponding uniform
bin. A Box–Muller transform converts the two open-interval uniforms to a
normal pair. A scaled Cholesky factor applies the supplied covariance.

The counter mapping fixes each trial independently of worker scheduling.
Exact replay of hit counts also depends on the transcendental functions and
the floating-point environment. Finite uniform precision limits the
representable Gaussian radius to about 8.57 standard deviations. The model
requires a positive-definite covariance with minor-to-major eigenvalue
ratio above 10⁻¹⁰. Inputs that erase a diagonal Cholesky displacement at
the mean return a numerical range error. No covariance clipping occurs.
