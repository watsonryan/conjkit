/**
 * @file transport.cpp
 * @brief Signed UTC leap validation and six-dimensional frame Jacobians.
 * @author Watson
 */
#include <conjkit/io/transport.hpp>
#include "../../core/frozen_rotation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
#error "conjkit transport requires strict floating point"
#endif

namespace conjkit::io {
namespace {
using namespace std::chrono;
/// @brief Three SI components or direction cosines.
using Vector = std::array<double, 3>;
/// @brief Alias for preparation errors.
using E = TransportError;
/// @brief Smallest accepted dimensionless correlation pivot.
constexpr double pivot_floor = 1e-12;

/**
 * @brief Validate the entire schedule, including transitions after the query.
 * @param table Caller-pinned offset steps.
 * @return True for ordered monthly transitions of one second with finite coverage.
 */
bool valid_table(OffsetTable table) noexcept {
    if (table.changes.empty() || !table.end.ok() || table.end.year() > year{2262}) return false;
    for (std::size_t i = 0; i < table.changes.size(); ++i) {
        auto [day, offset] = table.changes[i];
        if (!day.ok() || day.year() < year{1972} || day >= table.end || offset < seconds{10} ||
            offset > seconds{99})
            return false;
        if (i) {
            auto last = table.changes[i - 1];
            if (day <= last.effective || day.day() != std::chrono::day{1} ||
                std::chrono::abs(offset - last.tai_minus_utc) != seconds{1})
                return false;
        }
    }
    return true;
}

/**
 * @brief Test finite components.
 * @param v Three values in the same units.
 * @return True if every entry is finite.
 */
bool finite(const Vector& v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}
/**
 * @brief Compute a three-dimensional inner product.
 * @param a First vector.
 * @param b Second vector.
 * @return Scalar in product units.
 */
double dot(const Vector& a, const Vector& b) noexcept {
    return std::fma(a[0], b[0], std::fma(a[1], b[1], a[2] * b[2]));
}
/**
 * @brief Compute a right-handed cross product.
 * @param a First vector.
 * @param b Second vector.
 * @return Perpendicular vector in product units.
 */
Vector cross(const Vector& a, const Vector& b) noexcept {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
/**
 * @brief Check Cartesian axes recognized for explicit transformations.
 * @param frame Source or destination frame.
 * @return True when the frame is realized and supported.
 */
bool known(Frame frame) noexcept {
    return frame == Frame::gcrf || frame == Frame::eme2000 ||
           (frame >= Frame::itrf2000 && frame <= Frame::itrf2020);
}
/**
 * @brief Test for supported inertial labels.
 * @param frame Coordinate frame.
 * @return True for GCRF or EME2000.
 */
bool inertial(Frame frame) noexcept {
    return frame == Frame::gcrf || frame == Frame::eme2000;
}

/**
 * @brief Verify orthogonality, handedness and tangent-space derivative.
 * @param t Candidate rotation and rate per second.
 * @return True for a proper finite rotation and compatible derivative.
 */
bool valid_rotation(const Rotation& t) noexcept {
    for (int i = 0; i < 3; ++i) {
        if (!finite(t.r[i]) || !finite(t.rate[i])) return false;
        for (int j = 0; j < 3; ++j) {
            if (!(std::abs(dot(t.r[i], t.r[j]) - (i == j)) <= 1e-12) ||
                !(std::abs(dot(t.rate[i], t.r[j]) + dot(t.r[i], t.rate[j])) <= 1e-13))
                return false;
        }
    }
    return dot(cross(t.r[0], t.r[1]), t.r[2]) > 0;
}

/**
 * @brief Validate Earth orientation epoch, units and spin magnitude.
 * @param t Supplied transform with Earth orientation evidence.
 * @param table Authoritative caller-selected UTC schedule.
 * @return Success or a specific epoch, offset or orientation fault.
 */
Prepared<void> orientation(const Rotation& t, OffsetTable table) noexcept {
    if (!t.earth) return std::unexpected(E::invalid_eop);
    auto e = *t.earth;
    auto epoch = resolve(e.utc, table, e.offset);
    if (!epoch) return std::unexpected(epoch.error());
    if (*epoch != t.epoch || !(std::abs(e.ut1_minus_utc_s) <= 1) || !(std::abs(e.xp_rad) <= 1e-4) ||
        !(std::abs(e.yp_rad) <= 1e-4) || !(std::abs(e.excess_lod_s) <= 0.1))
        return std::unexpected(E::invalid_eop);
    if (inertial(t.from) != inertial(t.to)) {
        double square = 0;
        for (auto& row : t.rate)
            square += dot(row, row);
        double spin = 7.29211514670698e-5 / (1 + e.excess_lod_s / 86400.);
        if (!(std::abs(std::sqrt(square / 2) - spin) <= 1e-9))
            return std::unexpected(E::invalid_eop);
        // Signed Z component in terrestrial axes. For the reverse transform
        // the terrestrial rate has the opposite sign.
        double z = 0;
        if (inertial(t.from))
            z = -dot(t.rate[1], t.r[0]);
        else
            for (int i = 0; i < 3; ++i)
                z += t.r[i][1] * t.rate[i][0];
        if (!(std::abs(z - spin) <= 1e-9)) return std::unexpected(E::invalid_eop);
    }
    return {};
}

/**
 * @brief Check the dimensionless correlation Cholesky pivots.
 * @param p SI Cartesian or RTN covariance.
 * @param allow_deterministic Accept zero velocity variance only with zero covariances.
 * @return Success or a shape, range or conditioning error.
 */
Prepared<void> check_covariance(const Matrix6& p, bool allow_deterministic = false) noexcept {
    Matrix6 l{};
    for (int i = 0; i < 6; ++i) {
        if (allow_deterministic && i >= 3 && p[i][i] == 0.) {
            for (int j = 0; j < 6; ++j)
                if (p[i][j] != 0. || p[j][i] != 0.) return std::unexpected(E::invalid_covariance);
            continue;
        }
        if (!(p[i][i] > 0) || !std::isfinite(p[i][i]))
            return std::unexpected(E::invalid_covariance);
        for (int j = 0; j <= i; ++j) {
            if (p[j][j] == 0.) continue;
            if (!std::isfinite(p[i][j]) || p[i][j] != p[j][i])
                return std::unexpected(E::invalid_covariance);
            double x = i == j ? 1 : p[i][j] / std::sqrt(p[i][i]) / std::sqrt(p[j][j]);
            if (!std::isfinite(x) || std::abs(x) > 1) return std::unexpected(E::invalid_covariance);
            for (int k = 0; k < j; ++k)
                x = std::fma(-l[i][k], l[j][k], x);
            if (i == j && !(x > 0)) return std::unexpected(E::invalid_covariance);
            if (i == j && x <= pivot_floor) return std::unexpected(E::ill_conditioned);
            l[i][j] = i == j ? std::sqrt(x) : x / l[j][j];
        }
    }
    return {};
}

/**
 * @brief Apply a six-dimensional Jacobian congruence with symmetric output.
 * @param p Input SI covariance.
 * @param r Rotation of the position and velocity axes.
 * @param rate Position contribution to velocity in inverse seconds.
 * @return Full SI covariance or a numerical failure.
 */
Prepared<Matrix6> transform_covariance(const Matrix6& p, const Matrix3& r,
                                       const Matrix3& rate) noexcept {
    if (auto ok = check_covariance(p); !ok) return std::unexpected(ok.error());
    Matrix6 j{}, left{}, out{};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k) {
            j[i][k] = j[i + 3][k + 3] = r[i][k];
            j[i + 3][k] = rate[i][k];
        }
    for (int i = 0; i < 6; ++i)
        for (int k = 0; k < 6; ++k)
            for (int m = 0; m < 6; ++m)
                left[i][k] = std::fma(j[i][m], p[m][k], left[i][k]);
    for (int i = 0; i < 6; ++i)
        for (int k = 0; k <= i; ++k) {
            double x = 0;
            for (int m = 0; m < 6; ++m)
                x = std::fma(left[i][m], j[k][m], x);
            if (!std::isfinite(x) || (i == k && x == 0)) return std::unexpected(E::range);
            out[k][i] = out[i][k] = x;
        }
    if (auto ok = check_covariance(out); !ok) return std::unexpected(ok.error());
    return out;
}

} // namespace

Prepared<Instant> resolve(Utc utc, OffsetTable table,
                          std::optional<std::chrono::seconds> claimed) noexcept {
    if (!valid_table(table)) return std::unexpected(E::invalid_table);
    if (!utc.date.ok() || utc.date < table.changes.front().effective || utc.date >= table.end ||
        utc.date.year() > year{2261})
        return std::unexpected(E::invalid_utc);
    auto next = std::ranges::upper_bound(table.changes, utc.date, {}, &Offset::effective);
    auto offset = (next - 1)->tai_minus_utc;
    if (claimed && *claimed != offset) return std::unexpected(E::wrong_offset);
    seconds length = days{1};
    if (next != table.changes.end() && sys_days{next->effective} == sys_days{utc.date} + days{1})
        length += next->tai_minus_utc - offset;
    if (utc.since_midnight < nanoseconds::zero() || utc.since_midnight >= length)
        return std::unexpected(E::invalid_utc);
    return Instant{(sys_days{utc.date}.time_since_epoch() + utc.since_midnight + offset).count()};
}

Prepared<Cartesian> transport(const Cartesian& input, const Rotation& t,
                              OffsetTable table) noexcept {
    if (!known(t.from) || !known(t.to) || t.from == t.to || input.frame != t.from)
        return std::unexpected(E::invalid_frame);
    if (input.epoch != t.epoch) return std::unexpected(E::invalid_epoch);
    if (!valid_rotation(t)) return std::unexpected(E::invalid_rotation);
    if (!inertial(t.from) || !inertial(t.to) || t.earth) {
        if (auto ok = orientation(t, table); !ok) return std::unexpected(ok.error());
    }
    const auto& s = input.state;
    if (!finite(s.position_m) || !finite(s.velocity_m_s)) return std::unexpected(E::invalid_state);
    Cartesian output{t.to, t.epoch, {}, {}};
    for (int i = 0; i < 3; ++i) {
        output.state.position_m[i] = dot(t.r[i], s.position_m);
        output.state.velocity_m_s[i] = dot(t.rate[i], s.position_m) + dot(t.r[i], s.velocity_m_s);
    }
    if (!finite(output.state.position_m) || !finite(output.state.velocity_m_s))
        return std::unexpected(E::range);
    if (input.covariance) {
        auto matrix = transform_covariance(*input.covariance, t.r, t.rate);
        if (!matrix) return std::unexpected(matrix.error());
        output.covariance = *matrix;
    }
    return output;
}

Prepared<Cartesian> inertial_cartesian(const CdmObject& object, Instant epoch,
                                       bool allow_deterministic) noexcept {
    if (!inertial(object.frame)) return std::unexpected(E::invalid_frame);
    const auto& [r, v] = object.state;
    if (!finite(r) || !finite(v) || r == Vector{} || v == Vector{})
        return std::unexpected(E::invalid_state);
    using namespace encounter::detail;
    const auto basis = frozen_rotation(r, v, FrozenFrame::rsw);
    if (!basis) return std::unexpected(E::ill_conditioned);
    Cartesian result{object.frame, epoch, object.state, {}};
    if (object.covariance_si) {
        const auto& source = *object.covariance_si;
        if (auto ok = check_covariance(source, allow_deterministic); !ok)
            return std::unexpected(ok.error());
        result.covariance = frozen_covariance(source, *basis);
        if (!result.covariance) return std::unexpected(E::range);
        // An orthogonal rotation preserves rank. A source null axis can rotate away
        // from a coordinate axis, so the result cannot pass a full-rank Cholesky check.
        const bool singular = source[3][3] == 0. || source[4][4] == 0. || source[5][5] == 0.;
        if (!singular) {
            if (auto ok = check_covariance(*result.covariance); !ok)
                return std::unexpected(ok.error());
        }
    }
    return result;
}
} // namespace conjkit::io
