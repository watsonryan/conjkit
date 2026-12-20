/**
 * @file transport.cpp
 * @brief Independent analytic checks of epoch, state and covariance transport.
 * @author Watson
 */
#include "../../tests/reporting/fail_fast.hpp"
#include <conjkit/geometry.hpp>
#include <conjkit/io/transport.hpp>
#include <cmath>
#include <concepts>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::io;
using namespace std::chrono;

// A decoded product can pass its frame and covariance to native calculations unchanged.
static_assert(std::same_as<io::Frame, ReferenceFrame>);
static_assert(std::same_as<io::Matrix3, conjkit::Matrix3>);
static_assert(std::same_as<io::Matrix6, conjkit::Matrix6>);
static_assert(std::same_as<io::RtnCovariance, Covariance6>);
static_assert(std::same_as<decltype(io::OemCovariance::matrix_si), CartesianCovariance>);

/// @brief Preparation error type.
using E = TransportError;
/// @brief Synthetic UTC schedule including a positive leap.
constexpr std::array dates{Offset{2016y / January / 1, 36s}, Offset{2017y / January / 1, 37s}};
/// @brief Exclusive UTC coverage end.
constexpr OffsetTable table{dates, 2018y / January / 1};
/// @brief Cartesian identity rotation.
constexpr Matrix3 identity{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
/// @brief Nonfinite corruption for rejection tests.
constexpr double invalid = std::numeric_limits<double>::quiet_NaN();

/// @brief Construct diagonal SI covariance with unequal variances and one cross term.
/// @return Cartesian XYZ and rate covariance.
Matrix6 matrix() {
    Matrix6 p{};
    for (int i = 0; i < 6; ++i)
        p[i][i] = i + 1;
    p[0][4] = p[4][0] = 0.5;
    return p;
}

/// @brief Check signed leap lengths, coverage, offset mismatches and malformed tables.
void times() {
    Utc before{2016y / December / 31, 24h - 1ns}, leap{before.date, 24h},
        next{2017y / January / 1, 0s};
    CHECK(*parse_utc_label("2016-366T23:59:60Z", table) == leap);
    CHECK(*parse_utc_label("2016-12-31T23:59:60.000000001", table) == (Utc{leap.date, 24h + 1ns}));
    CHECK(!parse_utc_label("2017-01-01T23:59:60", table));
    CHECK(!parse_utc_label("2016-366T13:59:60", table));
    CHECK(!parse_utc_label("2017-366T00:00:00", table));
    CHECK(!parse_utc_label("2016-000T00:00:00", table));
    CHECK(resolve(before, table)->tai_ns + 1 == resolve(leap, table)->tai_ns);
    CHECK(resolve(leap, table)->tai_ns + 1000000000 == resolve(next, table)->tai_ns);
    CHECK(resolve(next, table)->tai_ns == 1483228837000000000LL);
    CHECK(resolve(next, table, 36s).error() == E::wrong_offset);
    CHECK(!resolve({before.date, 24h + 1s}, table));
    CHECK(!resolve({next.date, 24h}, table));
    CHECK(!resolve({2018y / January / 1, 0s}, table));
    CHECK(!resolve({2015y / January / 1, 0s}, table));
    CHECK(!resolve({2017y / February / 29, 0s}, table));
    CHECK(!resolve({next.date, -1ns}, table));
    CHECK(!resolve(next, {}));
    CHECK(!next.to_tai(0s) && !next.to_tai(100s) && !leap.to_tai(36s));
    auto changes = dates;
    OffsetTable altered{changes, table.end};
    changes[1].tai_minus_utc = 35s;
    CHECK(!resolve(before, altered));
    CHECK(resolve({before.date, 24h - 1s - 1ns}, altered)->tai_ns + 1 ==
          resolve(next, altered)->tai_ns);
    changes[1].tai_minus_utc = 38s;
    CHECK(resolve(before, altered).error() == E::invalid_table);
    changes[1] = changes[0];
    CHECK(!resolve(next, altered));
    changes[1] = {2017y / January / 2, 37s};
    CHECK(!resolve(next, altered));
    changes[0].tai_minus_utc = seconds::min();
    CHECK(!resolve(next, altered));
}

/// @brief Check an analytic rotating quarter-turn and its inverse.
void rotation() {
    Cartesian c{Frame::gcrf, {0}, {{2, 3, 4}, {5, 6, 7}}, matrix()};
    Rotation q{c.frame,
               Frame::eme2000,
               c.epoch,
               {{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}}},
               {{{-2, 0, 0}, {0, -2, 0}, {0, 0, 0}}}};
    auto r = transport(c, q);
    CHECK(r && r->frame == q.to && r->epoch == c.epoch);
    CHECK((r->state.position_m == std::array<double, 3>{-3, 2, 4}));
    CHECK((r->state.velocity_m_s == std::array<double, 3>{-10, -1, 7}));
    // x'=-y, y'=x, vx'=-2x-vy, vy'=-2y+vx.
    auto& p = *r->covariance;
    CHECK(p[0][0] == 2 && p[1][1] == 1 && p[2][2] == 3);
    CHECK(p[3][3] == 11 && p[4][4] == 12 && p[5][5] == 6);
    CHECK(p[1][3] == -2.5 && p[3][1] == -2.5 && p[0][4] == 4);
    Rotation inverse{q.to, q.from, c.epoch, {{{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}}}, q.rate};
    auto back = transport(*r, inverse);
    CHECK(back && back->covariance == c.covariance &&
          back->state.position_m == c.state.position_m &&
          back->state.velocity_m_s == c.state.velocity_m_s);
    auto bad = q;
    bad.rate[0][1] = 1;
    CHECK(transport(c, bad).error() == E::invalid_rotation);
    bad = q;
    bad.r[2][2] = -1;
    CHECK(!transport(c, bad));
    bad = q;
    bad.r[2][2] = invalid;
    CHECK(!transport(c, bad));
    bad = q;
    bad.epoch = {1};
    CHECK(transport(c, bad).error() == E::invalid_epoch);
    bad = q;
    bad.from = Frame::itrf;
    CHECK(transport(c, bad).error() == E::invalid_frame);
    (*c.covariance)[1][0] = 1;
    CHECK(transport(c, q).error() == E::invalid_covariance);
    c.covariance = matrix();
    (*c.covariance)[4][0] = (*c.covariance)[0][4] = 0;
    (*c.covariance)[1][0] = (*c.covariance)[0][1] = std::sqrt(2.) * (1 - 1e-14);
    CHECK(transport(c, q).error() == E::ill_conditioned);
    c.covariance.reset();
    c.state.position_m[0] = invalid;
    CHECK(transport(c, q).error() == E::invalid_state);
    c.state.position_m[0] = std::numeric_limits<double>::max();
    CHECK(transport(c, q).error() == E::range);
}

/// @brief Verify nonzero speed induced by Earth rotation and reject inconsistent orientation.
void earth() {
    Utc utc{2017y / January / 2, 12h};
    Cartesian c{Frame::itrf2014, *resolve(utc, table), {{6378000, 0, 0}, {}}, matrix()};
    constexpr double spin = 7.29211514670698e-5;
    Rotation t{c.frame,
               Frame::gcrf,
               c.epoch,
               identity,
               {{{0, -spin, 0}, {spin, 0, 0}, {0, 0, 0}}},
               EarthOrientation{utc, 37s, 0.2, 1e-6, 2e-6, 0}};
    auto inertial = transport(c, t, table);
    CHECK(inertial && inertial->state.velocity_m_s[1] == 6378000 * spin);
    CHECK((*inertial->covariance)[0][4] == 0.5 + spin);
    auto bad = t;
    bad.rate[0][1] = spin;
    bad.rate[1][0] = -spin;
    CHECK(transport(c, bad, table).error() == E::invalid_eop);
    bad.from = t.to;
    bad.to = t.from;
    auto back = transport(*inertial, bad, table);
    CHECK(back && back->state.velocity_m_s == c.state.velocity_m_s);
    bad = t;
    bad.earth->excess_lod_s = 1;
    CHECK(!transport(c, bad, table));
    bad = t;
    bad.earth->offset = 38s;
    CHECK(transport(c, bad, table).error() == E::wrong_offset);
    bad = t;
    bad.earth->utc.since_midnight += 1ns;
    CHECK(!transport(c, bad, table));
    bad = t;
    bad.earth->xp_rad = 0.5;
    CHECK(!transport(c, bad, table));
    bad = t;
    bad.earth->ut1_minus_utc_s = invalid;
    CHECK(!transport(c, bad, table));
    bad = t;
    bad.rate = {};
    CHECK(!transport(c, bad, table));
    bad.earth.reset();
    CHECK(transport(c, bad, table).error() == E::invalid_eop);
}

/// @brief Verify both RTN blocks and reject radial motion or terrestrial source data.
void rtn() {
    CdmObject object{};
    object.frame = Frame::eme2000;
    object.state = {{0, 7000000, 0}, {-7500, 0, 0}};
    object.covariance_si = matrix();
    auto c = inertial_cartesian(object, {0});
    CHECK(c && (*c->covariance)[0][0] == 2 && (*c->covariance)[1][3] == -0.5);
    CHECK((*c->covariance)[4][4] == 4 && (*c->covariance)[3][3] == 5);
    // Each scalar block is invariant, including the nonzero position-velocity block.
    auto inclined = object;
    inclined.state = {{4600000., 4600000., 2300000.}, {5000., -1000., 5500.}};
    Matrix6 uniform{};
    for (unsigned k = 0; k < 3; ++k) {
        uniform[k][k] = 36.;
        uniform[k + 3][k + 3] = .25;
        uniform[k + 3][k] = uniform[k][k + 3] = -.125;
    }
    inclined.covariance_si = uniform;
    const auto rotated = inertial_cartesian(inclined, {0});
    CHECK(rotated && rotated->covariance == uniform);
    object.state.velocity_m_s = {1e-10, 7500, 0};
    CHECK(inertial_cartesian(object, {0}).error() == E::ill_conditioned);
    object.frame = Frame::itrf2008;
    CHECK(inertial_cartesian(object, {0}).error() == E::invalid_frame);
}
} // namespace
/// @brief Run all transport checks.
/// @return Zero if all cases pass.
int main() {
    times();
    rotation();
    earth();
    rtn();
}
