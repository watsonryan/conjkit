/**
 * @file policy.cpp
 * @brief Exercise independent overlap evidence, disagreement and strict reference comparisons.
 * @author Watson
 */
#include <conjkit/study/comparison.hpp>
#include <conjkit/study/execution.hpp>
#include "reporting/check.hpp"
#include <cmath>
#include <limits>
#include <type_traits>

/// @brief Check the public overload set without evaluating an assessment.
/// @tparam Args Input types used by a client.
template <class... Args>
concept Assessable = requires(Args... args) { conjkit::study::assess(args...); };

/// @brief Detect a writable scalar or independent quantity tag on the public row.
/// @tparam T Candidate row type.
template <class T>
concept EditableScalar = requires(T row) { row.value = 1.; } || requires(T row) {
    row.quantity = conjkit::study::Quantity::plane_pc;
} || requires(T row) { row.status = conjkit::study::Status::computed; };

/// @brief A one-to-one coincidence of outer brackets does not establish contact.
static void associations() {
    namespace st = conjkit::study;
    st::Geometry parent{}, next{};
    parent.visits = {{{1}, {6}, true}};
    next.visits = {{{5}, {10}, true}};
    st::associate(next, parent);
    CHECK(!next.associated && !next.introduced && !next.removed);
    parent.visits.front().inside = st::VisitSupport{{2}, {4}};
    next.visits.front().inside = st::VisitSupport{{6}, {9}};
    st::associate(next, parent);
    CHECK(!next.associated);
    parent.visits.front().inside->end = {6};
    st::associate(next, parent);
    CHECK(next.associated && !next.introduced && !next.removed);
    parent.visits.front().inside->begin = {0};
    st::associate(next, parent);
    CHECK(!next.associated);
    parent.visits.front().inside->begin = {2};
    next.visits = {{{7}, {10}, true}};
    st::associate(next, parent);
    CHECK(next.associated && next.introduced == 1 && next.removed == 1);
    next.visits.front().confirmed = false;
    st::associate(next, parent);
    CHECK(!next.associated && !next.introduced && !next.removed);
    next.visits.clear();
    parent.visits.front().confirmed = false;
    st::associate(next, parent);
    CHECK(!next.associated && !next.introduced && !next.removed);
    parent.visits = {{{4}, {2}, true}};
    st::associate(next, parent);
    CHECK(!next.associated);
    parent.visits = {{{4}, {6}, true}, {{1}, {2}, true}};
    st::associate(next, parent);
    CHECK(!next.associated);
}

/// @brief Compare only circular estimates of one model, retaining the units of other rows.
static void typed_points() {
    using namespace conjkit;
    namespace st = study;
    using M = methods::Method;
    using Scalars = std::span<const double>;
    static_assert(!EditableScalar<st::Row>);
    static_assert(!Assessable<double, Scalars>);
    static_assert(!Assessable<double, Scalars, std::optional<st::Support>>);
    static_assert(!Assessable<double, std::span<const st::DiskPoint>>);
    static_assert(!Assessable<st::CollisionProbability, Scalars>);
    static_assert(!Assessable<st::CollisionProbability, std::span<const st::CollisionProbability>>);
    static_assert(!Assessable<st::CollisionProbability, std::span<const st::ExpectedEntryCount>>);
    static_assert(
        !Assessable<st::CollisionProbability, std::span<const st::ProbabilityUpperBound>>);
    static_assert(!Assessable<st::CollisionProbability, std::span<const st::SampleFraction>>);
    static_assert(!std::is_constructible_v<st::CollisionProbability, st::ExpectedEntryCount>);
    static_assert(!std::is_constructible_v<st::CollisionProbability, st::SampleFraction>);
    static_assert(!std::is_constructible_v<st::CollisionProbability, st::ProbabilityUpperBound>);
    const auto run = [](double radius) {
        st::StudySpec spec{st::Plane{{{0., 0.}, 1., 0., 1.}, radius},
                           {{{M::disk}},
                            {{M::elrod}},
                            {{M::principal_square}},
                            {{M::global_bound}},
                            {{M::sample_disk, methods::SampleSettings{1, 100, .95}}},
                            {{M::elrod, pc::ElrodOptions{64, 65536, 100000.}}}},
                           {6, 100}};
        st::Workspace work;
        return st::execute(st::prepare(spec).value(), work).value();
    };
    const auto result = run(1.);
    CHECK(result.complete() && result.rows.size() == 6);
    const auto& rows = result.rows;
    CHECK(std::holds_alternative<st::CollisionProbability>(rows[0].measurement().value()));
    CHECK(std::holds_alternative<st::ProbabilityUpperBound>(rows[3].measurement().value()));
    CHECK(std::holds_alternative<st::SampleFraction>(rows[4].measurement().value()));
    for (unsigned i : {2, 3, 4})
        CHECK(!rows[i].disk_point());
    auto square = rows[2];
    if (square.plane) square.plane->request.method = M::disk;
    CHECK(!square.disk_point());
    auto relabeled = rows[0];
    if (relabeled.plane) relabeled.plane->request.method = M::elrod;
    CHECK(!relabeled.disk_point());
    auto points = std::array{rows[0].disk_point().value(), rows[1].disk_point().value()};
    const st::CollisionProbability cut{.5};
    CHECK(!st::assess(cut, std::span<const st::DiskPoint>{}));
    const auto same = st::assess(cut, points);
    CHECK(same && !same->high_point && !same->disagreement && same->review &&
          same->planning == Match::unknown && same->post == Match::unknown);
    points[1].probability = cut;
    CHECK(st::assess(cut, points)->disagreement);
    points[1] = rows[5].disk_point().value();
    CHECK(!st::assess(cut, points));
    points[1] = run(2.).rows[1].disk_point().value();
    CHECK(!st::assess(cut, points));
    points[1] = points[0];
    points[1].method = M::principal_square;
    CHECK(!st::assess(cut, points));
    points[1] = points[0];
    points[1].probability = st::CollisionProbability{1.1};
    CHECK(!st::assess(cut, points));
    points[1] = points[0];
    points[1].scope = {};
    CHECK(!st::assess(cut, points));
    st::Workspace work;
    st::StudySpec exhausted{st::Plane{{{0., 0.}, 1., 0., 1.}, 1.},
                            {{{M::sample_disk, methods::SampleSettings{1, 100, .95}}}},
                            {1, 1}};
    const auto failed = st::execute(st::prepare(exhausted).value(), work).value();
    CHECK(!failed.complete() && failed.rows.size() == 1);
    if (failed.rows.empty()) return;
    const auto& row = failed.rows.front();
    CHECK(row.status() == st::Status::calculation_failure &&
          row.quantity() == st::Quantity::sample_fraction && !row.measurement() &&
          !row.disk_point());
}

/// @brief Test all cut boundaries, two comparison directions and unavailable controls.
/// @return Failure count reduced to an exit status.
int main() {
    associations();
    typed_points();
    using namespace conjkit;
    namespace st = study;
    const auto hash = digest::sha256("synthetic independent enclosure");
    evidence::Scope expected{hash,  42,
                             8,     {100},
                             {200}, sequence::Code::independent_enclosure,
                             hash,  evidence::Predicate::overlap};
    expected.support = sequence::Support::interval;
    expected.origin = expected.begin;
    expected.identity = {1,    2,    3,    4,    1.,   sequence::Provider::ephemeris,
                         hash, hash, hash, hash, hash, hash};
    for (double cut : {1.e-8, 1.e-7, 1.e-6, 1.e-4}) {
        const double lo = std::nextafter(cut, 0.), hi = std::nextafter(cut, 1.);
        const st::CollisionProbability threshold{cut};
        const std::array points{st::DiskPoint{{lo}, methods::Method::disk, hash},
                                st::DiskPoint{{hi}, methods::Method::elrod, hash}};
        auto result = st::assess(threshold, points);
        CHECK(result && result->disagreement && result->planning == Match::unknown &&
              result->post == Match::unknown && result->review);
        for (double lower : {lo, cut, hi})
            for (double upper : {lo, cut, hi}) {
                if (upper < lower) continue;
                evidence::Record independent{expected,
                                             {1},
                                             {10},
                                             hash,
                                             evidence::Source::independent,
                                             evidence::Status::applicable,
                                             Enclosure{lower, upper}};
                auto evaluate = [&](Instant epoch) {
                    return st::assess(threshold, st::Support{expected, independent, epoch});
                };
                auto actual = evaluate({9});
                CHECK(actual && !actual->high_point && !actual->disagreement);
                CHECK(actual && actual->review == (lower < upper && lower <= cut && cut <= upper));
                CHECK(actual && actual->planning == (lower >= cut  ? Match::yes
                                                     : upper < cut ? Match::no
                                                                   : Match::unknown));
                CHECK(actual && actual->post == (upper <= cut  ? Match::yes
                                                 : lower > cut ? Match::no
                                                               : Match::unknown));
                CHECK(evaluate({10})->planning == Match::unknown &&
                      evaluate({0})->post == Match::unknown);
                for (const auto method : {sequence::Code::plane, sequence::Code::integrated}) {
                    auto wrong = independent;
                    wrong.scope.method = method;
                    const auto unsupported =
                        st::assess(threshold, st::Support{wrong.scope, wrong, {9}});
                    CHECK(unsupported && unsupported->review &&
                          unsupported->planning == Match::unknown &&
                          unsupported->post == Match::unknown);
                }
                independent.scope.identity.secondary_revision++;
                CHECK(evaluate({9})->planning == Match::unknown);
                independent.scope = expected;
                independent.value = evidence::Entries{lo, {}};
                CHECK(evaluate({9})->post == Match::unknown);
                independent.value = evidence::Point{cut};
                CHECK(evaluate({9})->planning == Match::unknown);
            }
    }
    std::array points{st::DiskPoint{{.5}, methods::Method::disk, hash}};
    const evidence::Record absent{};
    const st::Support support{expected, absent, {9}};
    for (double invalid_cut : {0., -1., 1.1, std::numeric_limits<double>::quiet_NaN()}) {
        CHECK(!st::assess(st::CollisionProbability{invalid_cut}, points));
        CHECK(!st::assess(st::CollisionProbability{invalid_cut}, support));
    }
    points[0].probability.value = 1.1;
    CHECK(!st::assess(st::CollisionProbability{.5}, points));
    CHECK(st::verify(1., {0., 1., 0., false})->passed);
    CHECK(!st::verify(1., {0., 1., 0., true})->passed);
    CHECK(!st::verify(std::nullopt, {0., 1., 0., false})->passed);
    CHECK(!st::verify(.1, {0., -1., 0., true}));
    CHECK(!st::verify(.1, {0., 1., -1., true}));
    const auto invalid = [](methods::Request request) {
        st::StudySpec spec{st::Plane{{{0., 0.}, 1., 0., 1.}, 1.}, {{request}}, {1, 100}};
        CHECK(st::prepare(spec) == std::unexpected(st::Error::invalid_options));
    };
    st::StudySpec singular{st::Plane{{{0., 0.}, 2., 2., 2.}, 1.}, {{{methods::Method::disk}}}};
    CHECK(st::prepare(singular) == std::unexpected(st::Error::invalid_input));
    auto& matrix = std::get<st::Plane>(singular.source).moments;
    matrix.xy_m2 = std::nextafter(2., 0.);
    CHECK(st::prepare(singular).has_value());
    using M = methods::Method;
    invalid({M::disk, pc::ElrodOptions{}});
    invalid({M::sample_disk, methods::SampleSettings{1, sampling::max_shard_trials + 1, .95}});
    invalid({M::elrod, pc::ElrodOptions{5, 5}});
    invalid({M::elrod, pc::ElrodOptions{64, 128, -1.}});
    invalid({M::principal_circle,
             pc::PrincipalOptions{.mode = pc::PrincipalMode::equal_area_square()}});
    invalid({M::foster_circle, methods::FosterSettings{.relative_tolerance = 1.}});
    invalid({M::foster_square, methods::FosterSettings{.max_refinements = 0}});
    return finish();
}
