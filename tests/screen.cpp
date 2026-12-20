/**
 * @file screen.cpp
 * @brief Exact integer oracles and analytic cases for geometric screening.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/screen.hpp>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::screen;
/// @brief Closed sphere of radius one meter.
constexpr Sphere unit{1.};
/// @brief Null Cartesian vector in SI units.
constexpr Vec3 zero{};
/// @brief Nonfinite positive bound used to verify rejection.
constexpr double inf = std::numeric_limits<double>::infinity();
/// @brief Invalid coordinate or bound.
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
/// @brief Largest finite input for intermediate overflow tests.
constexpr double huge = std::numeric_limits<double>::max();

/// @brief Check motion bounds, volume enclosures and near-underflow geometry.
void curved_bounds() {
    // x(t) = 2 - 4t(1-t), 0 <= t <= 1. Taking only the endpoints loses the contact.
    RelativeSegment arc{{2., 0., 0.}, {2., 0., 0.}, 1., 0., 8.};
    static_assert(noexcept(exclude(arc, unit)));
    auto c = exclude(arc, unit);
    CHECK(c && !c->excluded && c->padding_upper_m >= 1.);
    CHECK(c && c->separation_squared_lower_m2 <= 1. && c->radius_squared_upper_m2 >= 1.);
    arc.acceleration_upper_mps2 = 0.;
    c = exclude(arc, unit);
    CHECK(c && c->excluded && c->separation_squared_lower_m2 > c->radius_squared_upper_m2);
    arc.endpoint_error_upper_m = 1.;
    c = exclude(arc, unit);
    CHECK(c && !c->excluded);
    arc.endpoint_error_upper_m = .5;
    arc.acceleration_upper_mps2 = 4.;
    c = exclude(arc, unit);
    CHECK(c && !c->excluded && c->padding_upper_m >= 1.);
    const RelativeSegment corner{{1., 2., 3.}, {1., 2., 3.}, 1., 0., 0.};
    c = exclude(corner, Box{{1., 2., 3.}});
    CHECK(c && !c->excluded && c->radius_squared_upper_m2 >= 14.);
    c = exclude(corner, Ellipsoid{{1., 2., 3.}});
    CHECK(c && c->excluded);
    const auto tiny = std::numeric_limits<double>::denorm_min();
    c = exclude({{tiny, 0., 0.}, {tiny, 0., 0.}, 1., 0., 0.}, Sphere{tiny});
    CHECK(c && !c->excluded);
}

/**
 * @brief Check inclusion and the maximum permitted slack at each endpoint.
 * @param w Returned outer time bounds in seconds.
 * @param first Analytic lower bound in seconds.
 * @param last Analytic upper bound in seconds.
 * @param tolerance Allowed outward slack per endpoint in seconds.
 * @return True if w encloses the expected interval with acceptable excess width.
 */
bool encloses(const Window& w, double first, double last, double tolerance = 1.e-11) {
    return first - tolerance <= w.begin_s && w.begin_s <= first && w.end_s >= last &&
           w.end_s <= last + tolerance;
}

/// @brief Exercise tangencies, plateaus, time clipping and contact away from TCA.
void analytic_visits() {
    // Closed sphere. Both endpoints outside, short crossing in the interior.
    const CartesianState crossing{{-7500., 0., 0.}, {15000., 0., 0.}};
    static_assert(noexcept(linear(crossing, 1., unit)));
    auto pass = linear(crossing, 1., unit);
    CHECK(pass && !pass->plateau && pass->contact == Contact::intersects);
    CHECK(pass && pass->tca_s == .5 && pass->miss_m == 0. &&
          encloses(pass->closest_window, .5, .5));
    CHECK(pass && pass->window && encloses(*pass->window, 7499. / 15000., 7501. / 15000.));

    // A Euclidean TCA test alone misses this fixed ellipsoid penetration.
    pass = linear({{2., 0., 0.}, {-1., 4., 0.}}, 2., Ellipsoid{{1., 10., 1.}});
    CHECK(pass && pass->contact == Contact::intersects);
    CHECK(pass && std::abs(pass->tca_s - 2. / 17.) < 1.e-13 && pass->miss_m > 1.);
    CHECK(pass && pass->window && pass->window->begin_s > pass->tca_s &&
          encloses(*pass->window, (50. - 5. * std::sqrt(13.)) / 29., 2.));

    // Box entry controlled by the first coordinate, exit by the second.
    const Box box{{1., 2., 3.}};
    pass = linear({{4., -2., 3.}, {-2., 2., 0.}}, 3., box);
    CHECK(pass && pass->contact == Contact::intersects && pass->window &&
          encloses(*pass->window, 1.5, 2.));
    pass = linear({{4., -2., 3.1}, {-2., 2., 0.}}, 3., box);
    CHECK(pass && pass->contact == Contact::outside && !pass->window);
    pass = linear({{4., 0., 1.}, {-2., 2., 0.}}, 3., box);
    CHECK(pass && pass->contact == Contact::outside && !pass->window);
    pass = linear({{3., 0., 1.}, {-2., 2., 0.}}, 3., box);
    CHECK(pass && pass->contact != Contact::outside && pass->window &&
          encloses(*pass->window, 1., 1.));
    pass = linear({{1., 2., 3.}, zero}, 2., box);
    CHECK(pass && pass->plateau && pass->contact == Contact::intersects && pass->window &&
          encloses(*pass->window, 0., 2.) && encloses(pass->closest_window, 0., 2.));

    pass = linear({{1., 0., 0.}, zero}, 2., unit);
    CHECK(pass && pass->plateau && pass->tca_s == 0. && pass->miss_m == 1. &&
          pass->contact == Contact::intersects && pass->window && encloses(*pass->window, 0., 2.));
    pass = linear({{2., 0., 0.}, zero}, 1., unit);
    CHECK(pass && pass->plateau && pass->contact == Contact::outside && !pass->window);
    pass = linear({{.5, 0., 0.}, {1., 0., 0.}}, 3., unit);
    CHECK(pass && pass->tca_s == 0. && pass->contact == Contact::intersects && pass->window &&
          encloses(*pass->window, 0., .5));
    pass = linear({{3., 0., 0.}, {-1., 0., 0.}}, 2., unit);
    CHECK(pass && pass->tca_s == 2. && pass->contact != Contact::outside && pass->window &&
          pass->window->end_s == 2.);
    for (double y : {std::nextafter(1., 0.), 1., std::nextafter(1., 2.)}) {
        const CartesianState tangent{{-1., y, 0.}, {2., 0., 0.}};
        pass = linear(tangent, 1., unit);
        CHECK(pass &&
              (y <= 1. ? pass->contact != Contact::outside : pass->contact != Contact::intersects));
        CHECK(pass && (y > 1. ||
                       (pass->window && pass->window->begin_s <= .5 && pass->window->end_s >= .5)));
    }
}

/// @brief Verify invalid bounds and unsupported arithmetic cannot yield an exclusion.
void bad_inputs() {
    const CartesianState motion{{1., 0., 0.}, {0., 1., 0.}};
    const RelativeSegment segment{zero, zero, 1., 0., 0.};
    for (double x : {-inf, -1., 0., inf, nan}) {
        CHECK(!linear(motion, x, unit));
        for (const auto& v :
             {Volume{Sphere{x}}, Volume{Box{{1., x, 1.}}}, Volume{Ellipsoid{{1., 1., x}}}}) {
            CHECK(!linear(motion, 1., v));
            CHECK(!exclude(segment, v));
        }
        CHECK(!exclude({zero, zero, x, 0., 0.}, unit));
        if (x != 0.) {
            CHECK(!exclude({zero, zero, 1., x, 0.}, unit));
            CHECK(!exclude({zero, zero, 1., 0., x}, unit));
        }
    }
    CHECK(!exclude({}, unit));
    CHECK(!exclude(segment, {}));
    CHECK(!exclude({{nan, 0., 0.}, zero, 1., 0., 0.}, unit));
    CHECK(!exclude({zero, {inf, 0., 0.}, 1., 0., 0.}, unit));
    CHECK(!exclude({zero, zero, huge, 0., 1.}, unit));
    CHECK(!exclude(segment, Sphere{huge}));
    CHECK(!exclude({{huge, 0., 0.}, {huge, 0., 0.}, 1., 0., 0.}, unit));
    CHECK(!linear({{0., 0., nan}, zero}, 1., unit));
    CHECK(!linear({zero, {inf, 0., 0.}}, 1., unit));
    CHECK(!linear({zero, {huge, 0., 0.}}, 1., unit));
    const int current = std::fegetround();
    if (current != -1 && std::fesetround(FE_DOWNWARD) == 0) {
        CHECK(!exclude(segment, unit));
        CHECK(!linear(motion, 1., unit));
        CHECK(std::fesetround(current) == 0);
    }
}

/// @brief Cartesian coordinates of grid cases with small exact integer intermediates.
using Triple = std::array<int, 3>;
/**
 * @brief Decode an index in the five-by-five-by-five integer grid.
 * @param n Point index in [0, 124].
 * @return Cartesian coordinates in meters.
 */
Triple point(int n) {
    return {n / 25 - 2, (n / 5) % 5 - 2, n % 5 - 2};
}
/**
 * @brief Convert a grid vector to the library's binary64 representation.
 * @param a Exact grid components in meters or meters per second.
 * @return Cartesian vector in the same units.
 */
Vec3 convert(Triple a) {
    return {double(a[0]), double(a[1]), double(a[2])};
}
/**
 * @brief Compute an exact integer scalar product on the grid.
 * @param a First integer vector.
 * @param b Second integer vector.
 * @return Dot product in the product units of the inputs.
 */
int dot(Triple a, Triple b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
/**
 * @brief Test contact over one second by exact rational minimization.
 * @param r Initial displacement in integer meters.
 * @param v Velocity in integer meters per second.
 * @param radius Sphere radius in integer meters.
 * @return True if the closed segment intersects the closed ball.
 */
bool ball_hit(Triple r, Triple v, int radius) {
    const int d = dot(v, v);
    if (d == 0) return dot(r, r) <= radius * radius;
    const int n = std::clamp(-dot(r, v), 0, d);
    return dot(r, r) * d * d + 2 * dot(r, v) * d * n + d * n * n <= radius * radius * d * d;
}

/**
 * @brief Test contact with a box of half-widths (1, 2, 1) meters over one second.
 * @param r Initial displacement in integer meters.
 * @param v Velocity in integer meters per second.
 * @return True if the segment starts inside the box or intersects a closed face.
 */
bool box_hit(Triple r, Triple v) {
    // Either the trajectory starts inside or intersects at least one face.
    constexpr Triple half{1, 2, 1};
    auto inside = [&](int n, int d) {
        if (d < 0) {
            n = -n;
            d = -d;
        }
        if (d == 0 || n < 0 || n > d) return false;
        for (std::size_t i = 0; i < 3; ++i)
            if (std::abs(r[i] * d + v[i] * n) > half[i] * d) return false;
        return true;
    };
    if (inside(0, 1)) return true;
    for (std::size_t i = 0; i < 3; ++i)
        if (inside(half[i] - r[i], v[i]) || inside(-half[i] - r[i], v[i])) return true;
    return false;
}

/// @brief Check all 15,625 ordered endpoint pairs against each of three volumes.
void grid() {
    int hits = 0, rejected = 0, ambiguous = 0;
    const Volume shapes[] = {unit, Ellipsoid{{1., 2., 1.}}, Box{{1., 2., 1.}}};
    for (int a = 0; a < 125; ++a)
        for (int b = 0; b < 125; ++b) {
            const auto r = point(a), end = point(b);
            const Triple v{end[0] - r[0], end[1] - r[1], end[2] - r[2]};
            const bool truth[] = {
                ball_hit(r, v, 1),
                ball_hit({2 * r[0], r[1], 2 * r[2]}, {2 * v[0], v[1], 2 * v[2]}, 2), box_hit(r, v)};
            const int d = dot(v, v);
            const double t = d ? double(std::clamp(-dot(r, v), 0, d)) / d : 0.;
            for (std::size_t k = 0; k < 3; ++k) {
                const auto cert = exclude({convert(r), convert(end), 1., 0., 0.}, shapes[k]);
                CHECK(cert && (!cert->excluded || !truth[k]));
                const auto pass = linear({convert(r), convert(v)}, 1., shapes[k]);
                CHECK(pass && pass->closest_window.begin_s <= t && t <= pass->closest_window.end_s);
                CHECK(pass && (truth[k] ? pass->contact != Contact::outside
                                        : pass->contact != Contact::intersects));
                CHECK(pass && (pass->window.has_value() == (pass->contact != Contact::outside)));
                if (pass && pass->contact == Contact::unresolved) ++ambiguous;
                if (!truth[k]) CHECK(pass && pass->contact == Contact::outside);
                if (truth[k] && pass && pass->window) {
                    for (int n = 0; n <= 8; ++n) {
                        const int x = 8 * r[0] + n * v[0], y = 8 * r[1] + n * v[1],
                                  z = 8 * r[2] + n * v[2];
                        const bool sampled[] = {
                            x * x + y * y + z * z <= 64, 4 * x * x + y * y + 4 * z * z <= 256,
                            std::abs(x) <= 8 && std::abs(y) <= 16 && std::abs(z) <= 8};
                        if (sampled[k])
                            CHECK(pass->window->begin_s <= n / 8. && n / 8. <= pass->window->end_s);
                    }
                }
                if (k == 0) {
                    hits += truth[k];
                    rejected += cert && cert->excluded;
                }
            }
        }
    CHECK(hits == 4571);
    CHECK(rejected == 5510);
    CHECK(ambiguous > 0);
    std::printf("Sphere grid: %d hits, %d exclusions. Across three volumes: %d unresolved.\n", hits,
                rejected, ambiguous);
}
} // namespace

/**
 * @brief Run the geometric screening verification suite.
 * @return Zero only when every check passed.
 */
int main() {
    curved_bounds();
    analytic_visits();
    bad_inputs();
    grid();
    return finish();
}
