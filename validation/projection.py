## @file projection.py
# @brief Independently project the decoded binary64 fixture states in Decimal arithmetic.
# @author Watson
"""High-precision nominal RTN rotation and independent-error encounter plane."""

from decimal import Context, Decimal, ROUND_HALF_EVEN, localcontext


## @brief Significant decimal digits used for every rotation and projection.
PRECISION = 160


## @brief Take a Cartesian scalar product.
# @param a First three components.
# @param b Second three components in the same basis.
# @return Inner product in the product of the supplied units.
def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


## @brief Form a signed right-handed cross product.
# @param a First three Cartesian components.
# @param b Second three Cartesian components in the same basis.
# @return Oriented area vector.
def _cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


## @brief Normalize a vector, rejecting an undefined direction.
# @param a Three Cartesian components.
# @param label Name of the physical quantity for diagnostics.
# @return Unit vector in the input basis.
def _unit(a, label):
    length = _dot(a, a).sqrt()
    if not length:
        raise ValueError(f"zero {label}")
    return tuple(x / length for x in a)


## @brief Evaluate a symmetric covariance between two supplied axes.
# @param block Lower triangle in row order, in square meters.
# @param u First unit axis in the covariance basis.
# @param v Second unit axis in the covariance basis.
# @return Projected covariance in square meters.
def _form(block, u, v):
    a, b, c, d, e, f = block
    x, y, z = u
    p, q, r = v
    return (a * (x * p) + c * (y * q) + f * (z * r)
            + b * (x * q + y * p) + d * (x * r + z * p) + e * (y * r + z * q))


## @brief Rotate one object's nominal RTN position covariance to inertial axes.
# @param body Position in meters, velocity in meters per second and RTN lower triangle in m².
# @return Inertial lower triangle in row order, in square meters.
def _inertial(body):
    position, velocity, block = body[:3], body[3:6], body[6:]
    a, b, c, d, e, f = block
    # Evaluate the leading minors exactly before rotating the input. A finite
    # binary64 has at most 309 integer places and 1074 decimal fractional places.
    # One extra digit covers the sum of the six cubic determinant terms.
    with localcontext() as exact:
        exact.prec = 3 * (309 + 1074) + 1
        minor = a * c - b * b
        determinant = minor * f + 2 * b * d * e - a * e * e - c * d * d
    if min(a, minor, determinant) <= 0:
        raise ValueError("RTN position covariance is not positive definite")
    radial = _unit(position, "radius vector")
    normal = _unit(_cross(position, velocity), "orbital angular momentum")
    transverse = _unit(_cross(normal, radial), "transverse axis")
    axes = tuple(zip(radial, transverse, normal))
    return tuple(_form(block, axes[i], axes[j]) for i in range(3) for j in range(i + 1))


## @brief Reflect two Cartesian axes into a plane normal to the relative velocity.
# @param velocity Secondary minus primary velocity in meters per second.
# @return Two orthonormal axes whose cross product points along relative velocity.
def _axes(velocity):
    u, v, w = _unit(velocity, "relative speed")
    # The Householder reflector for (u, v, w + sign) maps the velocity direction
    # to -sign times the Z axis. The denominator lies between one and two.
    sign = -1 if w < 0 else 1
    denominator = 1 + sign * w
    shared = -u * v / denominator
    first = (1 - u * u / denominator, shared, -sign * u)
    second = (sign * shared, sign * (1 - v * v / denominator), -v)
    return first, second


## @brief Project nominal separation and independent position errors without shifting either state.
# @param row Exactly 25 finite binary64 values from generate.requests(). The combined radius
# in meters precedes two groups of position, velocity and RTN covariance in SI units.
# @return Six Decimal values in order, signed mean X and Y in meters, XX, XY and YY in square
# meters, and combined radius in meters. Invalid inputs or degenerate geometry raise ValueError.
def project(row):
    if len(row) != 25 or not all(isinstance(x, float) for x in row):
        raise ValueError("expected 25 binary64 values")
    with localcontext(Context(prec=PRECISION, rounding=ROUND_HALF_EVEN)):
        values = tuple(Decimal.from_float(x) for x in row)
        if not all(x.is_finite() for x in values) or values[0] <= 0:
            raise ValueError("expected finite values and a positive combined radius")
        primary, secondary = values[1:13], values[13:]
        a, b = _inertial(primary), _inertial(secondary)
        combined = tuple(p + q for p, q in zip(a, b))
        relative = tuple(secondary[i] - primary[i] for i in range(6))
        x, y = _axes(relative[3:])
        xx, xy, yy = (_form(combined, u, v) for u, v in ((x, x), (x, y), (y, y)))
        if xx <= 0 or xx * yy <= xy * xy:
            raise ValueError("unresolved projected covariance")
        return _dot(relative[:3], x), _dot(relative[:3], y), xx, xy, yy, values[0]
