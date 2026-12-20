## @file moments.py
# @brief Integrate a projected Gaussian over a disk using Decimal Cartesian moments.
# @author Watson
"""Independent offline reference estimates for well-resolved projected disk series."""

from decimal import (Context, Decimal, DecimalException, DivisionByZero, InvalidOperation,
                     Overflow, ROUND_HALF_EVEN, Underflow, localcontext)

## @brief Largest total polynomial degree for the first pass.
_MAX_DEGREE = 320
## @brief Target term of an exponential majorant for selecting the first degree.
_TERM = Decimal("1e-72")
## @brief Maximum relative change under increased precision and degree.
_AGREEMENT = Decimal("1e-60")


## @brief Choose an even degree using an exponential majorant on the unit disk.
# @param size Upper estimate of the sum of absolute linear and quadratic exponents.
# @return Twice the Taylor order at which the majorant term falls below the target.
# @throws ValueError On exceeding the degree budget.
def _degree(size):
    """Include every monomial through the selected exponential order."""
    # Each term of exp(L+Q) at order n has total degree at most 2n.
    # Use a scalar exponential to budget work before expanding in u and v.
    term = Decimal(1)
    for n in range(1, _MAX_DEGREE // 2 + 1):
        term = term * size / n
        if term <= _TERM:
            return 2 * n
    raise ValueError("disk moment series exceeds the degree budget")


## @brief Average a truncated Cartesian power series over the unit disk.
# @param a Coefficient of u in the exponent.
# @param b Coefficient of v in the exponent.
# @param c Twice the coefficient of u squared in the exponent.
# @param d Coefficient of u times v in the exponent.
# @param e Twice the coefficient of v squared in the exponent.
# @param degree Inclusive total degree of the polynomial.
# @param box Use independent unit square moments in place of disk moments.
# @return Average of the truncated exponential with its constant term set to one.
def _average(a, b, c, d, e, degree, *, box=False):
    """Generate coefficients by differentiating the exponential in v, then in u."""
    one = Decimal(1)
    # Row zero is exp(b*v + e*v^2/2). Store only the last two u rows.
    row = [one, b]
    for j in range(2, degree + 1):
        row.append((b * row[j - 1] + e * row[j - 2]) / j)
    previous = []
    first_moment = one
    total = Decimal(0)
    for i in range(degree + 1):
        if i:
            # i*t[i,j] = a*t[i-1,j] + c*t[i-2,j] + d*t[i-1,j-1].
            current = []
            for j in range(degree - i + 1):
                value = a * row[j]
                if i >= 2:
                    value += c * previous[j]
                if j:
                    value += d * row[j - 1]
                current.append(value / i)
            previous, row = row, current
        if i % 2:
            continue
        # Odd powers average to zero. For even i and j, increasing j by
        # two multiplies the average of u^i v^j by (j+1)/(i+j+4).
        if i:
            first_moment = first_moment * (i - 1) / (i + (1 if box else 2))
        moment = first_moment
        total += moment * row[0]
        for j in range(2, len(row), 2):
            moment = moment * (j - 1) / (j + 1 if box else i + j + 2)
            total += moment * row[j]
    return total


## @brief Compute a single series truncation under the active decimal context.
# @param inputs Projected means, covariance entries and radius.
# @param degree Inclusive degree or None to determine an initial work budget.
# @return Probability and polynomial degree used in this pass.
# @throws ValueError On a nonpositive covariance or an unusable estimate.
def _estimate(inputs, degree=None):
    """Expand the density at the origin and integrate in radius-scaled coordinates."""
    mx, my, xx, xy, yy, radius = inputs
    det = xx * yy - xy * xy
    if xx <= 0 or yy <= 0 or det <= 0:
        raise ValueError("disk moments require positive definite covariance")
    x = yy * mx - xy * my
    y = xx * my - xy * mx
    offset = (x * mx + y * my) / (2 * det)
    if offset < 0:
        raise ValueError("disk moment exponent lost numerical precision")
    square = radius * radius
    a, b = radius * x / det, radius * y / det
    c, d, e = -square * yy / det, square * xy / det, -square * xx / det
    if degree is None:
        # On u^2+v^2 <= 1, |uv| <= 1/2 and |a*u+b*v| <= hypot(a,b).
        size = (a * a + b * b).sqrt() + (max(abs(c), abs(e)) + abs(d)) / 2
        degree = _degree(size)
    # Multiplication by the disk area cancels pi in the Gaussian normalizer.
    scale = square * (-offset).exp() / (2 * det.sqrt())
    result = scale * _average(a, b, c, d, e, degree)
    if not 0 < result < 1:
        raise ValueError("disk moment probability outside the open unit interval")
    return result, degree


## @brief Evaluate an independent Gaussian disk mass from exact decimal input values.
# @param mean_x First projected mean in meters.
# @param mean_y Second projected mean in meters.
# @param xx First variance in square meters.
# @param xy Cross covariance in square meters.
# @param yy Second variance in square meters.
# @param radius Positive combined disk radius in meters.
# @return Decimal probability rounded to 55 significant digits after a convergence check.
# @throws ValueError On invalid inputs, insufficient series convergence or numerical range loss.
def disk(mean_x, mean_y, xx, xy, yy, radius):
    """Compare two truncations at different precisions without certifying error.

    Use Decimal.from_float to preserve the exact values of binary64 inputs.
    """
    inputs = mean_x, mean_y, xx, xy, yy, radius
    if not all(isinstance(value, Decimal) and value.is_finite() for value in inputs):
        raise ValueError("disk moments require finite Decimal inputs")
    if radius <= 0:
        raise ValueError("disk moments require a positive radius")
    context = Context(prec=90, rounding=ROUND_HALF_EVEN, Emin=-999999, Emax=999999,
                      traps=[DivisionByZero, InvalidOperation, Overflow, Underflow])
    try:
        with localcontext(context) as ctx:
            coarse, degree = _estimate(inputs)
            ctx.prec = 125
            fine, _ = _estimate(inputs, degree + 32)
            if abs(coarse / fine - 1) > _AGREEMENT:
                raise ValueError("disk moment series did not converge")
            ctx.prec = 55
            return +fine
    except DecimalException as exc:
        raise ValueError("disk moments exceeded the decimal numerical range") from exc
