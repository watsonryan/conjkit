/**
 * @file maneuver.cpp
 * @brief Recompute disk Pc for all supplied pairs after impulsive transverse burns.
 * @author Watson
 */
#include <conjkit/encounter.hpp>
#include <conjkit/io/products.hpp>
#include <conjkit/orbital_sampling.hpp>
#include <conjkit/pc.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace conjkit;

/// @brief Earth gravity parameter in cubic meters per squared second.
constexpr double mu = 3.986004418e14;

/// @brief One simultaneous state and a position covariance held fixed in the object's local axes.
struct Body {
    CartesianState state; ///< GCRF position and velocity at reported TCA.
    Covariance3 rtn;      ///< Frozen RTN covariance in square meters.
};

/// @brief One other object with the collision radius for this specific pair.
struct Pair {
    Body other;    ///< Same epoch and frame as the primary.
    double radius; ///< Positive combined hard-body radius in meters.
};

/// @brief Trial maneuver in the protected object's transverse direction.
struct Burn {
    double lead; ///< Seconds before reported TCA.
    double dv;   ///< Signed impulse in meters per second.
};

/// @brief Compute a right-handed vector product in common inertial axes.
/// @param a First vector.
/// @param b Second vector.
/// @return Perpendicular vector scaled by the signed parallelogram area.
Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/// @brief Evaluate a scalar product.
/// @param a First Cartesian vector.
/// @param b Second Cartesian vector.
/// @return Sum of component products.
double dot(const Vec3& a, const Vec3& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
}

/// @brief Calculate Cartesian length.
/// @param a Inertial vector.
/// @return Euclidean norm.
double norm(const Vec3& a) {
    return std::hypot(a[0], a[1], a[2]);
}

/// @brief Check that an elliptic orbit lies outside the Earth for the acceleration bound below.
/// @param s State anywhere along the orbit.
void check_orbit(const CartesianState& s) {
    const auto& [r, v] = s;
    const auto h = cross(r, v);
    auto e = cross(v, h);
    const double radius = norm(r);
    if (!(radius > 0.)) throw std::runtime_error("Invalid position.");
    for (std::size_t k = 0; k < 3; ++k)
        e[k] = e[k] / mu - r[k] / radius;
    const double eccentricity = norm(e);
    if (!(eccentricity < 1. && dot(h, h) / (mu * (1. + eccentricity)) > 6378137.))
        throw std::runtime_error("Expected a bound Earth orbit with perigee above 6378137 m.");
}

/// @brief Resolve a two-body state on the same osculating ellipse.
/// @param state Reference state.
/// @param t Signed elapsed seconds.
/// @return Propagated GCRF state.
CartesianState advance(const CartesianState& state, double t) {
    auto result = orbital_sampling::propagate(state, mu, t);
    if (!result) throw std::runtime_error("Two-body propagation failed.");
    return *result;
}

/// @brief Rewind along the coast trajectory, apply the impulse and return to the reference epoch.
/// @param primary Original state at reported TCA.
/// @param trial Lead and signed transverse velocity increment.
/// @return Replacement state at the original epoch.
CartesianState maneuver(const CartesianState& primary, Burn trial) {
    if (trial.dv == 0.) return primary;
    auto burn = advance(primary, -trial.lead);
    auto& [r, v] = burn;
    const auto before = v;
    const auto transverse = cross(cross(r, v), r);
    const double scale = trial.dv / norm(transverse);
    for (std::size_t k = 0; k < 3; ++k)
        v[k] += scale * transverse[k];
    if (v == before) throw std::runtime_error("Velocity increment below numerical resolution.");
    check_orbit(burn);
    return advance(burn, trial.lead);
}

/// @brief Evaluate secondary minus primary.
/// @param p Primary state.
/// @param s Secondary state.
/// @return Relative position and velocity in inertial axes.
CartesianState relative(const CartesianState& p, const CartesianState& s) {
    CartesianState d{};
    for (std::size_t k = 0; k < 3; ++k) {
        d.position_m[k] = s.position_m[k] - p.position_m[k];
        d.velocity_mps[k] = s.velocity_mps[k] - p.velocity_mps[k];
    }
    return d;
}

/// @brief Bracket a unique interior minimum using strict convexity of squared range.
/// @details Each checked ellipse has acceleration below 10 m/s² everywhere. For relative motion
/// d(r dot v)/dt = v² + r dot a, with |a| below 20. Bound speed from below and range from above
/// through the entire window before bisection. Reject unresolved cases and boundary minima.
/// @param p Maneuvered primary at the original epoch.
/// @param s Unchanged secondary at that epoch.
/// @param lo First second in the local search.
/// @param hi Last second in the local search.
/// @return Offset from reported TCA in seconds.
double closest(const CartesianState& p, const CartesianState& s, double lo, double hi) {
    const auto slope = [&](double t) {
        const auto [r, v] = relative(advance(p, t), advance(s, t));
        return dot(r, v);
    };
    const auto [r, v] = relative(p, s);
    const double dt = std::max(-lo, hi);
    const double speed_min = norm(v) - 20. * dt;
    const double range_max = norm(r) + norm(v) * dt + 10. * dt * dt;
    if (!(speed_min > 0. && speed_min * speed_min > 20. * range_max && slope(lo) < 0. &&
          slope(hi) > 0.))
        throw std::runtime_error("Window does not resolve a unique interior fast pass.");
    for (int iteration = 0; iteration < 64; ++iteration) {
        const double t = std::midpoint(lo, hi);
        if (hi - lo <= 1e-12) return t;
        const double rate = slope(t);
        if (rate == 0.) return t;
        if (rate < 0.)
            lo = t;
        else
            hi = t;
    }
    throw std::runtime_error("Closest-approach search failed.");
}

/// @brief Compute the projected probability at the shifted minimum, retaining the relative time.
/// @param out Buffer for the entire grid.
/// @param p Replacement primary at the CDM epoch.
/// @param pair Secondary and pair-specific hard-body radius.
/// @param epoch Reported TCA in TAI.
/// @param lo Local window start in seconds.
/// @param hi Local window end in seconds.
void screen(std::ostream& out, const Body& p, const Pair& pair, Instant epoch, double lo,
            double hi) {
    const double t = closest(p.state, pair.other.state, lo, hi);
    using namespace std::chrono;
    const auto dt = round<nanoseconds>(duration<double>{t}).count();
    if ((dt > 0 && epoch.tai_ns > std::numeric_limits<std::int64_t>::max() - dt) ||
        (dt < 0 && epoch.tai_ns < std::numeric_limits<std::int64_t>::min() - dt))
        throw std::runtime_error("TCA outside supported time range.");
    const auto at = [&](const Body& b) {
        return encounter::Object{advance(b.state, t),
                                 {epoch.tai_ns + dt},
                                 encounter::Frame::gcrf,
                                 encounter::Basis::rtn,
                                 b.rtn};
    };
    const auto g =
        encounter::prepare(at(p), at(pair.other), encounter::Independent{}, {1000., 1e-8});
    if (!g)
        throw std::runtime_error(
            "Invalid covariance, relative speed below 1 km/s or unresolved TCA.");
    const auto estimate = pc::disk(g->plane, pair.radius);
    if (!estimate) throw std::runtime_error("Unresolved disk probability.");
    out << t << ' ' << g->miss_m << ' ' << g->speed_mps << ' ' << estimate->probability << '\n';
}

/// @brief Read a CDM state and its unscaled position block as SI values.
/// @param object Original provider object.
/// @return Primary or target with frozen RTN covariance.
Body body(const io::CdmObject& object) {
    if (object.frame != io::Frame::gcrf || !object.covariance_si)
        throw std::runtime_error("Expected GCRF and RTN covariance for both objects.");
    Body b{{object.state.position_m, object.state.velocity_m_s}, {}};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            b.rtn[i][j] = (*object.covariance_si)[i][j];
    return b;
}
} // namespace

/// @brief Evaluate the coast and burn cases encoded by maneuver.py, publishing only a complete
/// grid.
/// @details Standard input supplies the UTC offset, window, CDM radius, number of additional
/// objects and number of impulses. Then follow the additional GCRF states with RTN matrices and
/// combined radii, the impulse pairs, and finally the complete CDM. Output rows contain the lead,
/// signed transverse impulse, object index, time offset, miss, relative speed and disk Pc in SI
/// units.
/// @return Zero on success or nonzero with a diagnostic and no partial screen on calculation
/// failure.
int main() try {
    using namespace std::chrono;
    int offset{};
    double lo{}, hi{}, radius{};
    std::size_t extras{}, trials{};
    if (!(std::cin >> offset >> lo >> hi >> radius >> extras >> trials) || offset < 10 ||
        offset > 99 || !(lo < 0. && hi > 0. && radius > 0.) || extras >= 100000 || !trials ||
        trials > 100000 / (extras + 1))
        throw std::runtime_error("Invalid epoch offset, window, radius or grid size.");
    std::vector<Pair> catalog(extras + 1);
    for (std::size_t i = 1; i < catalog.size(); ++i) {
        auto& [object, hbr] = catalog[i];
        for (auto& x : object.state.position_m)
            std::cin >> x;
        for (auto& x : object.state.velocity_mps)
            std::cin >> x;
        for (auto& row : object.rtn)
            for (auto& x : row)
                std::cin >> x;
        if (!(std::cin >> hbr) || !(hbr > 0.))
            throw std::runtime_error("Invalid catalog state, covariance or combined radius.");
    }
    std::vector<Burn> grid(trials + 1);
    for (std::size_t i = 1; i < grid.size(); ++i) {
        auto& [lead, dv] = grid[i];
        if (!(std::cin >> lead >> dv) || !(lead > -lo && dv != 0.))
            throw std::runtime_error("Expected a nonzero impulse before the entire window.");
    }
    if (std::cin.get() != '\n') throw std::runtime_error("Expected CDM on next line.");
    const std::string raw{std::istreambuf_iterator<char>(std::cin), {}};
    const auto cdm = io::parse_provider_cdm_kvn(raw);
    if (!cdm || cdm->objects[0].maneuverable != "YES")
        throw std::runtime_error("Expected a valid CDM with a maneuverable primary.");
    const auto epoch = cdm->tca.to_tai(seconds{offset});
    if (!epoch) throw std::runtime_error("Invalid CDM epoch.");
    const auto coast = body(cdm->objects[0]);
    check_orbit(coast.state);
    catalog[0] = {body(cdm->objects[1]), radius};
    for (const auto& pair : catalog)
        check_orbit(pair.other.state);
    std::ostringstream out;
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto& trial : grid) {
        const Body primary{maneuver(coast.state, trial), coast.rtn};
        for (std::size_t i = 0; i < catalog.size(); ++i) {
            out << trial.lead << ' ' << trial.dv << ' ' << i << ' ';
            try {
                screen(out, primary, catalog[i], *epoch, lo, hi);
            } catch (const std::runtime_error&) {
                std::cerr << "Lead " << trial.lead << " s, impulse " << trial.dv
                          << " m/s, secondary index " << i << ". ";
                throw;
            }
        }
    }
    if (!out) throw std::runtime_error("Unable to buffer complete grid.");
    std::cout << out.str();
    return !std::cout;
} catch (const std::exception& failure) {
    std::cerr << failure.what() << '\n';
    return 1;
}
