## @file simulation_reference.py
# @brief Generate a high-precision synthetic perturbed orbit checkpoint independently of conjkit.
# @author Watson
"""Integrate an SI test case using decimal arithmetic and extrapolated modified midpoint."""
from decimal import Decimal as D, localcontext


## @brief Return the norm of a decimal three-vector.
# @param v Cartesian vector.
# @return Positive square root of its squared length.
def norm(v):
    return sum(x*x for x in v).sqrt()


## @brief Evaluate the Cartesian gradient of a zonal potential expanded in monomials.
# @param r Geocentric displacement in meters.
# @param length Radius in meters.
# @return Acceleration including unnormalized J2, J3 and J4.
def gravity(r, length):
    mu = D("3.986004418e14")
    radius = D(6378137)
    j2, j3, j4 = D("1.08262668e-3"), D("-2.53e-6"), D("-1.62e-6")
    # Each term in the potential is mu * coefficient * z^power / radius^denominator.
    terms = (
        (D(1), 0, 1),
        (j2*radius**2/2, 0, 3), (-3*j2*radius**2/2, 2, 5),
        (3*j3*radius**3/2, 1, 5), (-5*j3*radius**3/2, 3, 7),
        (-3*j4*radius**4/8, 0, 5), (30*j4*radius**4/8, 2, 7),
        (-35*j4*radius**4/8, 4, 9),
    )
    result = [D(0)]*3
    for coefficient, power, denominator in terms:
        factor = -mu*coefficient*denominator*r[2]**power / length**(denominator+2)
        for i in range(3):
            result[i] += factor*r[i]
        if power:
            result[2] += mu*coefficient*power*r[2]**(power-1) / length**denominator
    return result


## @brief Independent six-component equations with direct subtraction of differential gravity.
# @param t Elapsed seconds.
# @param state Cartesian position in meters and velocity in meters per second.
# @return State derivative in SI units.
def derivative(t, state):
    r = state[:3]
    v = state[3:]
    length = norm(r)
    a = gravity(r, length)
    spin = D("7.292115e-5")
    wind = (v[0]+spin*r[1], v[1]-spin*r[0], v[2])
    drag = D("0.5")*D("0.015")*D("2e-12")*((D(6778137)-length)/60000).exp()*norm(wind)
    sun = [D("1.4e11")-9200*t, D("4.1e10")+27100*t, D("1.2e10")+3900*t]
    moon = [D("3.8e8")+120*t, D("3e7")-975*t, D("-4e7")+210*t]
    direction = [x-y for x, y in zip(r, sun)]
    light = D("1e-7")*D(149597870700)**2 / norm(direction)**3
    for i in range(3):
        a[i] += light*direction[i]-drag*wind[i]
    for source, mu in ((moon, D("4.9e12")), (sun, D("1.327e20"))):
        relative = [x-y for x, y in zip(source, r)]
        near = mu/norm(relative)**3
        far = mu/norm(source)**3
        for i in range(3):
            a[i] += near*relative[i]-far*source[i]
    return v + a


## @brief Apply a modified midpoint rule with an even substep count.
# @param t Elapsed start time.
# @param state Six-component initial state.
# @param step Full extrapolation interval in seconds.
# @param count Even number of substeps.
# @return Smoothed endpoint with error expansion in even powers of substep size.
def midpoint(t, state, step, count):
    h = step/count
    previous = state
    current = [x+h*y for x, y in zip(state, derivative(t, state))]
    for index in range(1, count):
        rate = derivative(t+h*index, current)
        previous, current = current, [x+2*h*y for x, y in zip(previous, rate)]
    rate = derivative(t+step, current)
    return [(x+y+h*z)/2 for x, y, z in zip(previous, current, rate)]


## @brief Extrapolate each interval to zero substep size with a Neville tableau.
# @param seconds Integer step size dividing the 1800 second duration.
# @return Decimal Cartesian checkpoint after 1800 seconds.
def integrate(seconds):
    state = [D(x) for x in (6800000, 310000, -200000, 150, 6500, 4000)]
    for t in range(0, 1800, seconds):
        prior = []
        for k in range(1, 9):
            row = [midpoint(D(t), state, D(seconds), 2*k)]
            for j in range(1, k):
                ratio = D(k)**2/(k-j)**2
                row.append([(ratio*x-y)/(ratio-1) for x, y in zip(row[-1], prior[j-1])])
            prior = row
        state = prior[-1]
    return state


## @brief Require convergence before reporting any reference coordinates.
def main():
    with localcontext() as context:
        context.prec = 60
        coarse = integrate(60)
        fine = integrate(30)
        difference = max(abs(x-y) for x, y in zip(coarse, fine))
        if difference > D("1e-14"):
            raise ArithmeticError("perturbed trajectory did not converge")
        print("maximum absolute step-halving change", difference)
        print("checkpoint", ", ".join(format(x, ".20g") for x in fine))


if __name__ == "__main__":
    main()
