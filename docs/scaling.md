<!--
@file scaling.md
@brief Covariance sensitivity and analytic disk probability bound.
@author Watson
-->

# Covariance sensitivity

Use `sweep` to compare disk probabilities at selected covariance multipliers.
Use `global_bound` for an upper bound over all positive multipliers. Both
hold the projected mean and combined hard-body radius fixed. Each multiplier
$k>0$ changes the entire relative position covariance $S$ to $kS$, including
the off-diagonal entries. Standard deviations scale by $\sqrt{k}$. A factor
of 0.25 halves each standard deviation.

Link `conjkit::probability` and include [scaling.hpp](../probability/include/conjkit/scaling.hpp).

```cpp
const conjkit::pc::Plane plane{{5., 0.}, 1., 0., 1.};
constexpr std::array factors{1., 4., 8., 12., 16., 64.};
std::array<conjkit::scaling::Sample, factors.size()> rows{};
auto study = conjkit::scaling::sweep(plane, {1.}, factors, rows);
auto envelope = conjkit::scaling::global_bound(plane, {1.});
```

## Sampled estimates

The example samples six multipliers for a disk of radius 1 m. The highest
successful estimate in this grid occurs at multiplier 12, row index 3.
A finer grid could find a greater value. No search for a continuous optimum
takes place.

`study->nominal` holds the unscaled [disk](pc.md) estimate or its error.
`sweep` evaluates at most one additional disk integral per input factor.
It writes one result or fault per row in input order. It preserves duplicates
and reuses the nominal result for multiplier one. Check each row's
`estimate` before reading its fields. Invalid multipliers produce
`invalid_input`. A nonzero covariance entry scaled to zero, a subnormal
value or a nonfinite value produces `numerical_range`. Failure of the nominal
integral on a remote tail can coexist with success at a different scale.

`sampled_peak` holds the zero-based index of the first requested row with
the largest successful estimate. It is absent if every row failed. The dilution
diagnostic is a strict comparison of point estimates. It records an increase
when any successful factor below one gives larger mass than the nominal
estimate. Recording no sampled increase requires a successful nominal result,
at least one smaller factor and no row failures. Otherwise the comparison
is inconclusive. Numerical noise can affect nearly equal estimates.

## Independent upper bound over all positive multipliers

For a Gaussian mean $m$, positive-definite covariance $kS$ and radius $R$,
let $d=\|m\|$ and let $L$ be the largest absolute row sum of $S$. For any
$x$ in the closed disk and $d>R$,

$$
(x-m)^T S^{-1}(x-m) \ge \|x-m\|^2/L \ge (d-R)^2/L = q.
$$

The first inequality uses $L\ge\lambda_{\max}(S)$. Multiplying the disk
area by an upper bound on the density throughout the disk gives

$$
P_c(k) \le \frac{R^2}{2k\sqrt{\det S}}\exp\left(-\frac{q}{2k}\right).
$$

The right-hand side peaks at $k=q/2$. Substituting yields the density bound
$R^2L/(e\sqrt{\det S}(d-R)^2)$. The peak of this expression need not coincide
with the peak of $P_c$. For $d\ge R$ the disk also lies within a half-plane
through the mean, giving an upper bound of 0.5 by symmetry. The kernel takes
the tighter proven bound. When it cannot establish $d\ge R$, it returns
the trivial bound of one. For the example, the density bound is $1/(16e)$
before outward rounding.

The calculation normalizes the covariance by its largest diagonal, using
the invariance of $L/\sqrt{\det S}$ under this scaling. It normalizes
distances by the largest absolute mean component. Each elementary operation
rounds the required bound outward. The implementation uses a binary64 lower
bound on $e$ below the positive partial sum through $1/17!$. Failure to
establish a strictly positive determinant produces a covariance fault.

This inequality applies to the exact binary64 inputs and the family $kS$
under strict IEEE arithmetic, round-to-nearest, gradual underflow and
correctly rounded square root. The bound includes neither uncertainty in the
original inputs nor errors of the disk kernel or rounded scaled covariances.
It cannot establish a lower probability, approve a maneuver, or characterize
independent scaling of the two objects' covariances. The [tests](../tests/scaling.cpp)
exercise analytic limits, partial studies, rescaling invariance and comparisons
against sampled estimates.
