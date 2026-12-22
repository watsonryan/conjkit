/**
 * @file trajectory.cpp
 * @brief Exercise the shared OEM grid, independent stencils, physical bounds and stale inputs.
 * @author Watson
 */
#include <conjkit/io/trajectory.hpp>
#include "reporting/check.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>

namespace {
using namespace conjkit;
using namespace conjkit::trajectory;
using namespace std::chrono;

/// @brief First day of the synthetic request.
constexpr auto date = 2020y / January / 1;
/// @brief Fixed offset over the synthetic products.
constexpr std::array offsets{io::Offset{date, 37s}};
/// @brief One-day table with a hard end.
constexpr io::OffsetTable table{offsets, date.year() / January / 2};

/// @brief Resolve a synthetic epoch independently from the normalizer.
/// @param t Elapsed duration since midnight.
/// @return Absolute TAI epoch.
Instant at(nanoseconds t) {
    return io::Utc{date, t}.to_tai(37s).value();
}

/// @brief Create one block on a line through the origin with exact knot values.
/// @param start Seconds since midnight.
/// @param stop Last epoch in seconds since midnight.
/// @return A source block with position samples only at the endpoints.
io::Segment block(int start, int stop) {
    io::Segment s{};
    s.frame = io::Frame::gcrf;
    s.start = {date, seconds(start)};
    s.stop = {date, seconds(stop)};
    for (int t : {start, stop})
        s.samples.push_back({{date, seconds(t)}, {{6. * t - 20., 0., 0.}, {6., 0., 0.}}});
    return s;
}

/// @brief Make a synthetic OEM with one block.
/// @param id Provider object ID.
/// @return Product with ten seconds of data.
io::Oem product(std::string id = "A") {
    io::Oem result{};
    result.object_id = id;
    result.segments.push_back(block(0, 10));
    return result;
}

/// @brief Ten seconds of required GCRF coverage.
const Request request{at(0s), at(10s), io::Frame::gcrf, 10s};

/// @brief Covariance and state grids are independent, and cuts do not alter either stencil.
void grids() {
    auto a = product(), b = product("B");
    auto& s = a.segments[0];
    s.usable_start = io::Utc{date, 2s};
    s.usable_stop = io::Utc{date, 8s};
    s.interpolation = "LINEAR";
    s.samples[0].state.velocity_m_s = {-0.5, 10.5, 0.};
    s.samples[1].state.velocity_m_s = {0.5, -10.5, 0.};
    for (int t : {3, 6, 9}) {
        Covariance6 c{};
        for (unsigned i = 0; i < 6; ++i)
            c[i][i] = t;
        s.covariances.push_back({{date, seconds(t)}, s.frame, c});
    }
    auto& second = b.segments[0];
    second.samples.insert(second.samples.begin() + 1, block(0, 4).samples.back());
    const std::array sources{trajectory::Source{a, 1, 2}, trajectory::Source{b, 2, 1}};
    auto req = request;
    req.splits = {at(5s), at(6s), at(5s)};
    const auto both = normalize(sources, table, req);
    CHECK(both);
    if (!both) return;
    const std::array expected{at(0s), at(2s), at(3s), at(4s), at(5s),
                              at(6s), at(8s), at(9s), at(10s)};
    CHECK(std::ranges::equal(both->edges(), expected) && both->tracks().size() == 2);
    if (both->edges().size() != expected.size() || both->tracks().size() != 2) return;
    const auto& p = both->tracks()[0];
    const auto& q = both->tracks()[1];
    CHECK(p.id == 1 && p.revision == 2 && p.object_id == "A" && p.arcs.size() == 8 &&
          q.arcs.size() == 8);
    CHECK(p.arcs[0].status == Status::outside_usable_window &&
          p.arcs[6].status == Status::outside_usable_window);
    CHECK(p.arcs[1].status == Status::available &&
          p.arcs[1].covariance_status == Status::missing_covariance);
    for (unsigned i = 2; i <= 5; ++i) {
        const auto& arc = p.arcs[i];
        CHECK(arc.status == Status::available && !arc.error &&
              arc.covariance_status == Status::available);
        CHECK(arc.frame == io::Frame::gcrf && arc.profile == Profile::linear && arc.degree == 1 &&
              arc.declared);
        CHECK(arc.state.first == 0 && arc.state.begin == at(0s) && arc.state.end == at(10s));
        CHECK(arc.state.samples[0].velocity_mps[1] == 10.5 &&
              arc.state.samples[1].velocity_mps[1] == -10.5);
        CHECK(arc.covariance.first == (i == 5 ? 1u : 0u) &&
              arc.covariance.begin == at(i == 5 ? 6s : 3s) &&
              arc.covariance.end == at(i == 5 ? 9s : 6s));
        CHECK(std::get<conjkit::Covariance6>(arc.covariance.samples[0])[1][1] ==
              (i == 5 ? 6. : 3.));
        CHECK(q.arcs[i].state.first == (i == 2 ? 0u : 1u) && !q.arcs[i].declared &&
              q.arcs[i].profile == Profile::cubic);
    }
    req.max_spacing = 6s;
    const auto sparse = normalize(sources, table, req);
    CHECK(sparse && sparse->tracks()[0].arcs[3].status == Status::spacing_limit &&
          sparse->tracks()[1].arcs[3].status == Status::available);
    req.max_intervals = 7;
    CHECK(normalize(sources, table, req) == std::unexpected(Error::interval_limit));
    req.max_intervals = 8;
    req.max_spacing = 10s;
    s.covariances[1].frame = io::Frame::itrf;
    const auto wrong = normalize(sources, table, req);
    CHECK(wrong && wrong->tracks()[0].arcs[2].status == Status::available &&
          wrong->tracks()[0].arcs[2].covariance_status == Status::unsupported_frame);
    s.covariances[1].frame = s.frame;
    std::get<conjkit::Covariance6>(s.covariances[1].matrix_si)[3][1] = 1.;
    const auto broken = normalize(sources, table, req);
    CHECK(broken && broken->tracks()[0].arcs[2].covariance_status == Status::invalid_covariance);
    CHECK(std::get<conjkit::Covariance6>(p.arcs[2].covariance.samples[1])[3][1] == 0.);
}

/// @brief Check explicit maneuvers, new axes, real gaps and the caller's validity cut.
void boundaries() {
    auto a = product();
    a.segments = {block(0, 3), block(3, 5), block(6, 10)};
    a.segments[1].samples[0].state.velocity_m_s[0] = -2.;
    a.segments[2].frame = io::Frame::eme2000;
    std::array sources{trajectory::Source{a, 1, 1}};
    sources[0].validity = TcaWindow::between(at(1s), at(9s)).value();
    CHECK(normalize(sources, table, request) == std::unexpected(Error::invalid_product));
    const std::array burn{at(3s)};
    sources[0].impulses = burn;
    const auto split = normalize(sources, table, request);
    CHECK(split && split->edges().size() == 7);
    if (!split || split->edges().size() != 7) return;
    const auto& arcs = split->tracks()[0].arcs;
    CHECK(arcs[0].status == Status::outside_validity && arcs[5].status == Status::outside_validity);
    CHECK(arcs[1].segment == 0 && arcs[2].segment == 1 && !arcs[1].impulse_at_start &&
          arcs[2].impulse_at_start);
    CHECK(arcs[1].state.samples[1].velocity_mps[0] == 6. &&
          arcs[2].state.samples[0].velocity_mps[0] == -2.);
    CHECK(arcs[1].control_m[3] == arcs[2].control_m[0] &&
          arcs[2].control_m[1][0] < arcs[2].control_m[0][0]);
    CHECK(arcs[3].status == Status::gap && arcs[4].status == Status::unsupported_frame);
    const std::array interior{at(2s), at(3s)};
    sources[0].impulses = interior;
    CHECK(normalize(sources, table, request) == std::unexpected(Error::invalid_product));
}

/// @brief Verify TAI conversion across a positive leap, including a boundary in the leap second.
void leap() {
    const auto dec = 2016y / December / 31, jan = 2017y / January / 1;
    const std::array changes{io::Offset{dec, 36s}, io::Offset{jan, 37s}};
    const io::OffsetTable leaps{changes, 2017y / January / 2};
    auto a = product();
    auto& s = a.segments[0];
    s.start = s.samples[0].epoch = {dec, 86399s};
    s.stop = s.samples[1].epoch = {jan, 1s};
    s.usable_start = io::Utc{dec, 86400500ms};
    s.usable_stop = io::Utc{jan, 500ms};
    s.interpolation = "LINEAR";
    const std::array one{trajectory::Source{a, 1, 1}};
    Request req{s.start.to_tai(36s).value(), s.stop.to_tai(37s).value(), s.frame, 3s};
    const auto result = normalize(one, leaps, req);
    CHECK(result && result->edges().size() == 4);
    if (!result || result->edges().size() != 4) return;
    CHECK(result->edges()[1].tai_ns - req.begin.tai_ns == 1'500'000'000);
    CHECK(result->edges()[2].tai_ns - req.begin.tai_ns == 2'500'000'000);
    const auto& arc = result->tracks()[0].arcs[1];
    CHECK(arc.status == Status::available && std::abs(arc.control_m[0][0] - 10.) < 1e-12 &&
          std::abs(arc.control_m[3][0] - 30.) < 1e-12);
    CHECK(normalize(one, table, req) == std::unexpected(Error::invalid_epoch));
    s.usable_start->since_midnight = 86401s;
    CHECK(normalize(one, leaps, req) == std::unexpected(Error::invalid_epoch));
}

/// @brief A bound on a whole source interval must include the numerical error of restriction.
void bounds() {
    auto a = product();
    auto& s = a.segments[0];
    s.interpolation = "HERMITE";
    s.degree = 3;
    // x(t) = 7e6 + (t-5)^2. Its Bernstein ordinates after restriction are known analytically.
    s.samples[0].state = {{7'000'025., 0., 0.}, {-10., 0., 0.}};
    s.samples[1].state = {{7'000'025., 0., 0.}, {10., 0., 0.}};
    std::array one{trajectory::Source{a, 1, 1, {}, MotionBounds{.5, 2.}}};
    auto req = request;
    req.splits = {at(3s), at(7s)};
    CHECK(normalize(one, table, req) == std::unexpected(Error::invalid_bounds));
    one[0].bounds_provenance = digest::sha256("uniform model");
    const auto result = normalize(one, table, req);
    CHECK(result && result->tracks()[0].arcs.size() == 3);
    if (!result || result->tracks()[0].arcs.size() != 3) return;
    const auto& arc = result->tracks()[0].arcs[1];
    CHECK(arc.control_roundoff_m > 0. && arc.control_roundoff_m < 1e-5);
    CHECK(arc.error && arc.error->position_m >= .5 + arc.control_roundoff_m &&
          arc.error->position_m < .501);
    CHECK(arc.error && arc.error->derivative_m &&
          *arc.error->derivative_m >= .8 + 6. * arc.control_roundoff_m &&
          *arc.error->derivative_m < .801);
    for (unsigned i = 0; i < 4; ++i) {
        const double shifted = arc.control_m[i][0] - 7'000'000.;
        CHECK(std::abs(shifted - (i == 0 || i == 3 ? 4. : -4. / 3.)) <= arc.control_roundoff_m);
    }
    one[0].error = MotionBounds{0., {}};
    const auto exact = normalize(one, table, req);
    CHECK(exact && exact->tracks()[0].arcs[1].error &&
          !exact->tracks()[0].arcs[1].error->derivative_m);
    one[0].error->position_m = -1.;
    CHECK(normalize(one, table, req) == std::unexpected(Error::invalid_bounds));
}

/// @brief Identity must bind the source version, actual data, model, request and table.
void identity() {
    auto a = product();
    std::array one{trajectory::Source{a, 1, 1}};
    auto req = request;
    const auto output = normalize(one, table, req);
    CHECK(output && output->identity() != digest::Hash{});
    if (!output) return;
    // Frozen identities from 727c287, before the OEM adapter moved out of the domain.
    CHECK(digest::hex(output->identity()) ==
          "174824e8989dcc737940dd4ea744ada0b7d6c37471be1d651d185079fb1e9c72");
    req.expected_identity = output->identity();
    CHECK(normalize(one, table, req));
    ++one[0].revision;
    CHECK(normalize(one, table, req) == std::unexpected(Error::stale));
    --one[0].revision;
    a.segments[0].samples[0].state.velocity_m_s[1] = 1.;
    CHECK(normalize(one, table, req) == std::unexpected(Error::stale));
    a.segments[0].samples[0].state.velocity_m_s[1] = 0.;
    req.default_profile = Profile::linear;
    CHECK(normalize(one, table, req) == std::unexpected(Error::stale));
    req.default_profile = Profile::cubic;
    CHECK(normalize(one, {offsets, 2020y / January / 3}, req) == std::unexpected(Error::stale));
    a.raw = "new bytes";
    CHECK(normalize(one, table, req) == std::unexpected(Error::stale));
    req = request;
    req.splits = {at(11s)};
    const auto outside = normalize(one, table, req);
    CHECK(outside == std::unexpected(Error::invalid_request));
    // A fault of the request implicates no source. A fault of a source names it.
    CHECK(!outside && !outside.error().object && !outside.error().epoch);
    CHECK(normalize({}, table, request) == std::unexpected(Error::invalid_request));
    const auto repeated = normalize(std::array{one[0], one[0]}, table, request);
    CHECK(repeated == std::unexpected(Error::invalid_identity));
    CHECK(!repeated && repeated.error().object == one[0].id && !repeated.error().epoch &&
          repeated.error().residual == 0.);
    static_assert(trajectory::Issue{Error::stale} == Error::stale &&
                  trajectory::Issue{Error::stale} != Error::invalid_request);
    const auto prior = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) == 0) {
        CHECK(normalize(one, table, request) == std::unexpected(Error::unsupported_environment));
        CHECK(std::fesetround(prior) == 0);
    }
}

/// @brief Exercise native TAI inputs across an impulse, independent covariance knots and validity.
void native() {
    const Request req{{-5}, {6}, Frame::gcrf, 10ns};
    NativeProduct a;
    a.object_id = "native";
    a.created = Instant{-100};
    a.producer = "orbit fit";
    a.segments.resize(2);
    auto& left = a.segments[0];
    left.frame = Frame::gcrf;
    left.profile = Profile::linear;
    left.samples = {{{-5}, {{-10., 0., 0.}, {1., 2., 3.}}}, {{1}, {{}, {1., 2., 3.}}}};
    left.usable_start = Instant{-4};
    for (int t : {-5, -3, 1}) {
        Covariance6 cov{};
        for (int i = 0; i < 6; ++i)
            cov[i][i] = 3.;
        cov[2][4] = cov[4][2] = -.25;
        left.covariances.push_back({{t}, left.frame, cov});
    }
    auto& right = a.segments[1];
    right.frame = Frame::gcrf;
    right.samples = {{{1}, {{}, {1., 0., 3.}}}, {{6}, {{1., 0., 0.}, {1., 0., 3.}}}};
    const std::array edges{Boundary{{1}, BoundaryKind::impulse, Frame::gcrf, Vec3{0., -2., 0.}}};
    std::array inputs{NativeSource{a, 10, 2}};
    inputs[0].validity = TcaWindow::between({-5}, {4}).value();
    inputs[0].boundaries = edges;
    inputs[0].error = MotionBounds{0., 0.};
    CHECK(normalize(inputs, req) == std::unexpected(Error::invalid_bounds));
    inputs[0].bounds_provenance = digest::sha256("synthetic");
    const auto ledger = normalize(inputs, req);
    CHECK(ledger && digest::hex(ledger->identity()) ==
                        "c975b7a63017519ce3b02c0931feb729b56a820d3c889c467be0c0221852d882");
    const std::array<Instant, 6> times{{{-5}, {-4}, {-3}, {1}, {4}, {6}}};
    CHECK(ledger && std::ranges::equal(ledger->edges(), times));
    if (!ledger || ledger->edges().size() != times.size()) return;
    const auto& t = ledger->tracks()[0];
    CHECK(t.created == a.created && t.verified && t.producer == digest::sha256(a.producer));
    CHECK(t.arcs[0].status == Status::outside_usable_window &&
          t.arcs[4].status == Status::outside_validity);
    CHECK(t.arcs[2].profile == Profile::linear && t.arcs[2].covariance.first == 1 &&
          std::get<conjkit::Covariance6>(t.arcs[2].covariance.samples[0])[2][4] == -.25);
    CHECK(t.arcs[3].impulse_at_start && t.arcs[3].profile == Profile::cubic &&
          t.arcs[3].covariance_status == Status::missing_covariance);
    CHECK(t.transitions.size() == 1 && t.transitions[0].delta_checked);
    auto pin = req;
    pin.expected_identity = ledger->identity();
    // Numerically identical position blocks must not conflate absent and zero velocity data.
    const auto original = left.covariances;
    Covariance3 p{};
    Covariance6 q{};
    for (int k = 0; k < 3; ++k)
        p[k][k] = q[k][k] = 3.;
    for (auto& knot : left.covariances)
        knot.matrix_si = p;
    const auto reduced = normalize(inputs, req).value();
    const auto& reduced_track = reduced.tracks().front();
    CHECK(reduced_track.position_covariances == 3 && reduced_track.state_covariances == 0);
    CHECK(std::get<Covariance3>(reduced_track.arcs[2].covariance.samples[1]) == p);
    for (auto& knot : left.covariances)
        knot.matrix_si = q;
    const auto certain_velocity = normalize(inputs, req).value();
    CHECK(reduced.identity() != certain_velocity.identity());
    CHECK(std::get<Covariance6>(certain_velocity.tracks()[0].arcs[2].covariance.samples[1]) == q);
    left.covariances = original;
    std::get<conjkit::Covariance6>(left.covariances[1].matrix_si)[4][2] = .5;
    CHECK(normalize(inputs, pin) == std::unexpected(Error::stale));
    auto changed = normalize(inputs, req);
    CHECK(changed && changed->tracks()[0].arcs[2].covariance_status == Status::invalid_covariance);
    right.samples[0].state.position_m[0] = 1.;
    CHECK(normalize(inputs, req) == std::unexpected(Error::position_discontinuity));
}

/// @brief Mix a native SI trajectory with a UTC OEM without changing either interpolation result.
void mixed() {
    auto a = product();
    NativeProduct b;
    b.object_id = "B";
    auto& s = b.segments.emplace_back();
    s.frame = Frame::gcrf;
    s.samples = {{at(0s), {{-20., 0., 0.}, {6., 0., 0.}}},
                 {at(10s), {{40., 0., 0.}, {6., 0., 0.}}}};
    const std::array<Input, 2> inputs{trajectory::Source{a, 1, 1}, NativeSource{b, 2, 1}};
    const auto pair = normalize_mixed(inputs, table, request);
    CHECK(pair && digest::hex(pair->identity()) ==
                      "817f6a452923006d44fe9b0f26940ed5e16ac95bad03e4dc919e4896315cae13");
    CHECK(pair && pair->tracks().size() == 2);
    if (!pair) return;
    CHECK(pair->tracks()[0].arcs[0].control_m == pair->tracks()[1].arcs[0].control_m);
    CHECK(normalize_mixed(inputs, {}, request) == std::unexpected(Error::invalid_epoch));
    b.object_id = "A";
    CHECK(normalize_mixed(inputs, table, request) == std::unexpected(Error::invalid_identity));
}
} // namespace

/// @brief Run the independent trajectory normalization checks.
/// @return Nonzero on failure.
int main() {
    grids();
    boundaries();
    leap();
    bounds();
    identity();
    native();
    mixed();
    return finish();
}
