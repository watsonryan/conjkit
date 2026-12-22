/**
 * @file native.cpp
 * @brief Run a supplied campaign across the TAI epoch with no UTC schedule or serialized product.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/study/execution.hpp>
#include <cmath>
#include <concepts>
#include <type_traits>

namespace {
using namespace conjkit;
using namespace std::chrono_literals;
namespace tr = trajectory;
namespace st = study;

/// @brief True when some field of a product's archive record can be assigned in place.
/// @tparam P Product type under test.
template <class P>
concept EditableRecord = requires(P& p) { p.id = 0; } || requires(P& p) { p->id = 0; } ||
                         requires(P& p) { p.metadata().revision = 0; };
// A product keeps the metadata its factory checked. No field can change afterward.
static_assert(!EditableRecord<st::Product>);
static_assert(EditableRecord<st::ProductMetadata>);
static_assert(!std::is_convertible_v<st::Product&, st::ProductMetadata&>);
static_assert(std::same_as<decltype(std::declval<const st::Product&>().metadata()),
                           const st::ProductMetadata&>);

/// @brief Two 1 ms intervals with a centered crossing at 7 ns TAI.
/// @param id The primary follows the y axis. The secondary crosses it at 12 km/s.
/// @return An owned native product with independent position variance 0.5 m² per axis.
st::Product product(unsigned id) {
    st::ProductMetadata p;
    p.id = id;
    p.revision = 1;
    p.created = p.received = Instant{-2'000'000};
    p.expires = Instant{2'000'000};
    p.trusted = true;
    p.error = schedule::ErrorBounds{0., 0.};
    p.conditioning = "independent";
    tr::NativeProduct track;
    track.object_id = id == 1 ? "A" : "B";
    p.source = digest::sha256(track.object_id);
    track.created = p.created;
    auto& segment = track.segments.emplace_back();
    segment.frame = tr::Frame::gcrf;
    segment.profile = tr::Profile::cubic;
    const double speed = id == 1 ? 0. : 12000.;
    for (int i : {-1, 0, 1}) {
        const Instant epoch{7 + i * 1'000'000};
        segment.samples.push_back(
            {epoch, {{7.e6 + speed * i / 1000., 7.5 * i, 0.}, {speed, 7500., 0.}}});
        Covariance6 cov{};
        for (int k = 0; k < 3; ++k)
            cov[k][k] = .5;
        segment.covariances.push_back({epoch, segment.frame, cov});
    }
    return st::Product::from_native(std::move(p), std::move(track)).value();
}
} // namespace

/// @brief Check the crossing against the isotropic Gaussian disk and reject ambiguous products.
/// @return Nonzero if a native input, its ownership or its declared source was mishandled.
int main() {
    static_assert(!std::is_default_constructible_v<st::Product>);
    static_assert(std::is_same_v<st::Product::Input, std::variant<io::Oem, tr::NativeProduct>>);
    static_assert(
        std::is_same_v<decltype(std::declval<st::Product&>().input()), const st::Product::Input&>);
    st::Campaign c;
    c.catalog = {product(1), product(2)};
    c.scenarios = {{"coast"}};
    c.protected_id = 1;
    c.cutoff = Instant{-1'500'000};
    c.window = {Instant{-999'993}, Instant{1'000'007}, tr::Frame::gcrf, 1ms};
    c.radius_m = 1.;
    c.screen_m = 5.;
    c.refinement = {1.e-7, 40, 8191};
    c.dependence = st::Dependence::independent;
    using M = methods::Method;
    auto prepare = [&] {
        return st::prepare(
            {c, {{{M::ephemeris_pc_evaluate}, true, {.max_step_s = 5.e-6}}, {{M::disk}}}});
    };
    auto& first = c.catalog.front();
    CHECK(first.object_id() == "A" && std::holds_alternative<tr::NativeProduct>(first.input()));
    auto altered = std::get<tr::NativeProduct>(first.input());
    altered.created = Instant{-3'000'000};
    CHECK(st::Product::from_native(first.metadata(), altered) ==
          std::unexpected(st::Error::unavailable_revision));
    altered.object_id.clear();
    const auto unnamed = st::Product::from_native(first.metadata(), altered);
    CHECK(unnamed == std::unexpected(st::Error::invalid_inventory));
    CHECK(!unnamed && unnamed.error().input == "object_id" && unnamed.error().object == first->id &&
          !unnamed.error().epoch && st::error_name(unnamed.error().reason) == "invalid_inventory");
    // An issue equals an error exactly when that error is its reason.
    static_assert(st::PreparationIssue{st::Error::invalid_lineage, "scenario"} ==
                  st::Error::invalid_lineage);
    static_assert(st::PreparationIssue{st::Error::invalid_lineage, "scenario"} !=
                  st::Error::invalid_input);
    // An edited record goes back through the factory, which rejects a creation time that
    // contradicts the trajectory. The product in the catalog is unchanged.
    const auto original = first.metadata();
    auto edited = original;
    edited.created = Instant{-3'000'000};
    const auto inconsistent = first.rebind(edited);
    CHECK(inconsistent == std::unexpected(st::Error::unavailable_revision));
    CHECK(!inconsistent && inconsistent.error().object == first->id &&
          inconsistent.error().epoch == Instant{-2'000'000} &&
          inconsistent.error().input == "native.created");
    CHECK(first->created == original.created);
    // The factory has no campaign. Preparation still checks receipt against the cutoff.
    edited = original;
    edited.received = Instant{c.cutoff.tai_ns + 1};
    first = first.rebind(edited).value();
    CHECK(first->received == edited.received && first->revision == original.revision);
    const auto late = prepare();
    CHECK(late == std::unexpected(st::Error::unavailable_revision));
    CHECK(!late && late.error().object == first->id && late.error().epoch == first->received &&
          late.error().input == "received");
    first = first.rebind(original).value();
    const auto frozen = prepare();
    CHECK(frozen && frozen->duties().size() == 1);
    c.catalog.clear();
    if (!frozen) return finish();
    st::Workspace w;
    const auto result = st::execute(*frozen, w);
    CHECK(result && result->complete() && result->rows.size() == 2);
    if (!result || result->rows.size() != 2) return finish();
    const auto& rate = result->rows[0];
    const auto& plane = result->rows[1];
    const double center = -std::expm1(-.5);
    CHECK(rate.intervals == 2 && rate.measurement() &&
          std::abs(std::get<st::ExpectedEntryCount>(*rate.measurement()).value - center) <= 1.e-6);
    CHECK(plane.visit == 0 && plane.disk_point() &&
          std::abs(plane.disk_point()->probability.value - center) <= center * 1.e-12);
    // Remove only the primary velocity blocks. The local disk still has all its inputs.
    c.catalog = {product(1), product(2)};
    auto partial = std::get<tr::NativeProduct>(c.catalog.front().input());
    for (auto& knot : partial.segments.front().covariances)
        knot.matrix_si = position_block(knot.matrix_si);
    c.catalog.front() =
        st::Product::from_native(c.catalog.front().metadata(), std::move(partial)).value();
    const auto mixed = prepare();
    CHECK(mixed);
    if (!mixed) return finish();
    const auto evaluated = st::execute(*mixed, w);
    CHECK(evaluated && !evaluated->complete() && evaluated->rows.size() == 2);
    if (!evaluated || evaluated->rows.size() != 2) return finish();
    const auto& unavailable = evaluated->rows[0];
    CHECK(unavailable.status() == st::Status::missing_velocity_covariance &&
          !unavailable.measurement() && unavailable.missing == 2);
    CHECK(evaluated->rows[1].measurement() == plane.measurement());
    return finish();
}
