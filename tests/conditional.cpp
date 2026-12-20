/**
 * @file conditional.cpp
 * @brief Independent R07 checks of conditional weights, covariance coupling and state transport.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/conditional.hpp>
#include <conjkit/io/transport.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
namespace c = conditional;
namespace u = uncertainty;

/// @brief Independently specify the event roster and the disjoint uncertainty partition.
void mixture() {
    const c::Ownership owners{
        {42},           "synthetic-OD", "burn-1",     c::Dependence::independent,
        {"navigation"}, {"density"},    {"execution"}};
    const c::Event event{11,    12, {100}, {200}, "plan-1", digest::sha256("one-meter overlap"),
                         owners};
    const auto minus = digest::sha256("left-hand trajectory and conditioning");
    const auto plus = digest::sha256("right-hand trajectory and conditioning");
    const c::Design design{event,
                           digest::sha256("approved exhaustive law"),
                           true,
                           2,
                           {{"left", 1, minus, -3., 4.}, {"right", 1, plus, 3., 4.}}};
    const std::array results{c::Case{"right", plus, event, c::Role::conditional, .5},
                             c::Case{"left", minus, event, c::Role::conditional, .125}};
    const auto result = c::mix(design, results);
    CHECK(result && result->pc == .3125);
    CHECK(result && result->mean_m == 0. && result->within_m2 == 4. && result->between_m2 == 9. &&
          result->variance_m2 == 13.);
    auto reversed = results;
    std::ranges::reverse(reversed);
    const auto swapped = c::mix(design, reversed);
    CHECK(result && swapped && result->pc == swapped->pc &&
          result->variance_m2 == swapped->variance_m2);

    const auto reject = [](const auto& request, const auto& rows, c::Error reason) {
        const auto estimate = c::mix(request, rows);
        CHECK(!estimate && estimate.error() == reason);
    };
    auto changed = design;
    changed.event.ownership.marginalized.push_back("execution");
    // The execution offsets are already included. Summing 13 and 9 would give 22.
    for (auto& member : changed.roster)
        member.variance_m2 = 13.;
    reject(changed, results, c::Error::duplicate_ownership);
    changed = design;
    changed.event.ownership.residual.push_back("density");
    reject(changed, results, c::Error::duplicate_ownership);
    changed = design;
    changed.event.ownership.perturbed.clear();
    reject(changed, results, c::Error::invalid_ownership);
    changed = design;
    changed.event.ownership.dependence = c::Dependence::unknown;
    reject(changed, results, c::Error::invalid_ownership);
    changed = design;
    changed.justification = {};
    reject(changed, results, c::Error::unjustified);
    changed = design;
    changed.exhaustive = false;
    reject(changed, results, c::Error::unjustified);
    changed = design;
    changed.roster[0].offset_m = 1.e16;
    changed.roster[1].offset_m = 1.e16 + 2.;
    const auto adjacent = c::mix(changed, results);
    CHECK(adjacent && adjacent->between_m2 == 1. && adjacent->variance_m2 == 5.);
    changed = design;
    changed.denominator = 3;
    reject(changed, results, c::Error::weights);
    changed.roster[0].mass = 2;
    const auto weighted = c::mix(changed, results);
    CHECK(weighted && weighted->pc == .25 && weighted->mean_m == -1.);
    CHECK(weighted && weighted->variance_m2 == 12.);
    changed.roster[0].mass = 0;
    reject(changed, results, c::Error::weights);
    changed.roster[0].mass = std::numeric_limits<std::uint64_t>::max();
    changed.denominator = changed.roster[0].mass;
    reject(changed, results, c::Error::weights);
    changed = design;
    changed.roster[0].id = "right";
    reject(changed, results, c::Error::inventory);
    changed = design;
    changed.roster[0].variance_m2 = -1.;
    reject(changed, results, c::Error::moments);
    changed = design;
    changed.roster[0].offset_m = std::numeric_limits<double>::infinity();
    reject(changed, results, c::Error::moments);
    changed.roster[0].offset_m = std::numeric_limits<double>::max();
    reject(changed, results, c::Error::numerical);
    reject(design, std::span{results}.first<1>(), c::Error::inventory);
    for (const auto role :
         {c::Role::unspecified, c::Role::plan, c::Role::stress, c::Role::reconstruction}) {
        auto rows = results;
        rows[0].role = role;
        reject(design, rows, c::Error::wrong_role);
    }
    for (const auto bad : {-1., 1.01, std::numeric_limits<double>::quiet_NaN()}) {
        auto rows = results;
        rows[0].pc = bad;
        reject(design, rows, c::Error::probability);
    }
    auto rows = results;
    rows[1].pc.reset();
    reject(design, rows, c::Error::unavailable);
    rows = results;
    rows[1] = rows[0];
    reject(design, rows, c::Error::inventory);
    rows = results;
    rows[1].source = plus;
    reject(design, rows, c::Error::lineage);
    rows = results;
    rows[1].event.definition = digest::sha256("larger collision predicate");
    reject(design, rows, c::Error::event);
    rows = results;
    rows[1].event.plan = "different plan";
    reject(design, rows, c::Error::event);
    rows = results;
    rows[1].event.end = {201};
    reject(design, rows, c::Error::event);
    rows = results;
    rows[1].event.ownership.epoch = {43};
    reject(design, rows, c::Error::event);
    rows = results;
    rows[1].event.ownership.residual.push_back("execution");
    reject(design, rows, c::Error::duplicate_ownership);
    rows = results;
    rows[0].pc = 0.;
    rows[1].pc = std::numeric_limits<double>::denorm_min();
    reject(design, rows, c::Error::numerical);
    rows[0].pc = rows[1].pc = 0.;
    const auto zero = c::mix(design, rows);
    CHECK(zero && zero->pc == 0.);
    rows[0].pc = rows[1].pc = 1.;
    const auto full = c::mix(design, rows);
    CHECK(full && full->pc == 1.);
}

/// @brief Form unit marginals in common inertial axes for the cross-covariance controls.
/// @return Absolute Cartesian Gaussian with independent components.
u::State unit() {
    u::State body{{}, {500}, encounter::Frame::gcrf};
    for (unsigned i = 0; i < 3; ++i) {
        body.distribution.position_m2[i][i] = 1.;
        body.distribution.velocity_m2ps2[i][i] = 1.;
    }
    return body;
}

/// @brief Check cross signs, transposition, joint PSD and singular conditioning separately.
void coupling() {
    const auto a = unit();
    auto b = a;
    u::Matrix6 x{};
    for (const auto& [cross, expected] :
         std::array{std::pair{0., 2.}, std::pair{.75, .5}, std::pair{-.75, 3.5}}) {
        x[0][0] = cross;
        const auto answer = c::relative(a, b, x);
        CHECK(answer && answer->position_m2[0][0] == expected);
    }
    x[0][0] = 1.1;
    const auto impossible = c::relative(a, b, x);
    CHECK(!impossible && impossible.error() == u::Failure{u::Error::covariance});
    x[0][0] = 1.;
    const auto singular = c::relative(a, b, x);
    CHECK(!singular && singular.error() == u::Failure{rates::Error::covariance});
    x = {};
    x[3][3] = 1.;
    const auto common = c::relative(a, b, x);
    CHECK(common && common->velocity_m2ps2[0][0] == 0. && common->position_m2[0][0] == 2.);
    x = {};
    x[4][0] = .125;
    x[0][4] = .25;
    const auto asymmetric = c::relative(a, b, x);
    CHECK(asymmetric && asymmetric->velocity_position_m2ps[1][0] == -.375);
    CHECK(asymmetric && asymmetric->velocity_position_m2ps[0][1] == 0.);
    const auto unknown = c::relative(a, b, {});
    CHECK(!unknown && unknown.error() == u::Failure{encounter::Error::missing_dependence});
    b.epoch = {501};
    const auto late = c::relative(a, b, encounter::Independent{});
    CHECK(!late && late.error() == u::Failure{encounter::Error::epoch_mismatch});
    b.epoch = a.epoch;
    b.frame = encounter::Frame::unspecified;
    CHECK(!c::relative(b, b, encounter::Independent{}));
    b.frame = encounter::Frame::eme2000;
    const auto rotated = c::relative(a, b, encounter::Independent{});
    CHECK(!rotated && rotated.error() == u::Failure{encounter::Error::frame_mismatch});
}

/// @brief Check a rotating derivative and the complete ballistic covariance derivative.
void transport() {
    io::Matrix6 matrix{};
    for (unsigned i = 0; i < 6; ++i)
        matrix[i][i] = 1.;
    const io::Cartesian original{io::Frame::gcrf, {500}, {{4., 6., 0.}, {1., 2., 0.}}, matrix};
    io::Rotation rotation{original.frame,
                          io::Frame::eme2000,
                          original.epoch,
                          {{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}},
                          {{{0., -.5, 0.}, {.5, 0., 0.}, {0., 0., 0.}}}};
    const auto mapped = io::transport(original, rotation);
    CHECK(mapped && mapped->state.velocity_m_s == Vec3{-2., 4., 0.});
    CHECK(mapped && mapped->covariance && (*mapped->covariance)[3][1] == -.5 &&
          (*mapped->covariance)[4][0] == .5 && (*mapped->covariance)[3][3] == 1.25 &&
          (*mapped->covariance)[4][4] == 1.25);
    rotation.epoch = {501};
    CHECK(!io::transport(original, rotation));
    rates::Arc arc{unit().distribution, {}};
    arc.epoch.velocity_position_m2ps[0][1] = .25;
    arc.epoch.velocity_position_m2ps[1][0] = -.125;
    const auto left = rates::gaussian_at(arc, .25);
    const auto mid = rates::gaussian_at(arc, .5);
    const auto right = rates::gaussian_at(arc, .75);
    CHECK(left && mid && right);
    if (!left || !mid || !right) return;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const auto derivative = 2. * (right->position_m2[i][j] - left->position_m2[i][j]);
            CHECK(derivative ==
                  mid->velocity_position_m2ps[i][j] + mid->velocity_position_m2ps[j][i]);
        }
}
} // namespace

/// @brief Exercise analytical uncertainty controls without a trajectory generator.
/// @return Nonzero if any comparison failed.
int main() {
    mixture();
    coupling();
    transport();
    return finish();
}
