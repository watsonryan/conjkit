/**
 * @file comparison.cpp
 * @brief Assess typed evidence and compare frozen references without invoking any estimator.
 * @author Watson
 */
#include "prepared.hpp"
#include <algorithm>
#include <cmath>

namespace conjkit::study {
Status Row::status() const noexcept {
    if (const auto* other = std::get_if<NonScalar>(&result_)) return other->status;
    return Status::computed;
}

Quantity Row::quantity() const noexcept {
    if (const auto* other = std::get_if<NonScalar>(&result_)) return other->quantity;
    return std::visit(
        []<class T>(const T&) {
            if constexpr (std::is_same_v<T, CollisionProbability>) return Quantity::plane_pc;
            if constexpr (std::is_same_v<T, ExpectedEntryCount>)
                return Quantity::expected_inward_entries;
            if constexpr (std::is_same_v<T, ProbabilityUpperBound>) return Quantity::upper_bound;
            if constexpr (std::is_same_v<T, SampleFraction>) return Quantity::sample_fraction;
        },
        std::get<Measurement>(result_));
}

std::optional<Measurement> Row::measurement() const noexcept {
    if (const auto* scalar = std::get_if<Measurement>(&result_)) return *scalar;
    return std::nullopt;
}

std::optional<DiskPoint> Row::disk_point() const noexcept {
    if (!plane || !plane->outcome || scope_ == digest::Hash{}) return std::nullopt;
    if (disk_method_ != plane->request.method) return std::nullopt;
    const auto scalar = measurement();
    const auto* point = scalar ? std::get_if<CollisionProbability>(&*scalar) : nullptr;
    if (!point) return std::nullopt;
    return DiskPoint{*point, *disk_method_, scope_};
}

digest::Hash detail::point_scope(const PreparedStudy& prepared, const Row& row,
                                 const Visit* visit) noexcept {
    digest::Sha256 hash;
    // This identity only compares native points in memory. Each field has a fixed width.
    const auto append = [&hash](const auto& value) {
        hash.update(std::as_bytes(std::span{&value, 1}));
    };
    const auto& spec = prepared.spec();
    if (const auto* plane = std::get_if<Plane>(&spec.source)) {
        append(plane->radius_m);
        append(plane->moments.mean_m);
        append(plane->moments.xx_m2);
        append(plane->moments.xy_m2);
        append(plane->moments.yy_m2);
    } else {
        const auto* campaign = std::get_if<Campaign>(&spec.source);
        if (!campaign || !visit || !visit->minimum || !row.visit ||
            row.duty >= prepared.duties().size())
            return {};
        // A duty binds source revisions, conditioning, scenario, ordered pair and ledger.
        append(prepared.duties()[row.duty].identity);
        append(campaign->radius_m);
        append(*row.visit);
        append(visit->begin.tai_ns);
        append(visit->end.tai_ns);
        append(visit->confirmed);
        if (visit->inside) {
            append(visit->inside->begin.tai_ns);
            append(visit->inside->end.tai_ns);
        }
        append(visit->minimum->earliest().tai_ns);
        append(visit->minimum->latest().tai_ns);
    }
    if (!row.plane) return {};
    const auto* audit = row.plane->covariance_audit();
    append(audit && audit->remediated ? audit->floor_m2 : row.plane->request.minimum_variance_m2());
    return hash.finish();
}

namespace {
/// @brief Test the common threshold range for point estimates and independent bounds.
/// @param cut Inclusive probability threshold.
/// @return True for probabilities in (0, 1].
constexpr bool valid_cut(CollisionProbability cut) noexcept {
    return cut.value > 0. && cut.value <= 1.;
}
} // namespace

Result<Comparison> assess(CollisionProbability cut, std::span<const DiskPoint> points) noexcept {
    if (!valid_cut(cut) || points.empty()) return std::unexpected(Error::invalid_input);
    Comparison result;
    bool below = false;
    for (const auto& point : points) {
        const auto* entry = methods::describe(point.method);
        if (!entry || !entry->is_disk() || point.scope == digest::Hash{} ||
            point.scope != points.front().scope)
            return std::unexpected(Error::wrong_input);
        const double value = point.probability.value;
        if (!(value >= 0. && value <= 1.)) return std::unexpected(Error::invalid_input);
        result.high_point |= value >= cut.value;
        below |= value < cut.value;
    }
    result.disagreement = result.high_point && below;
    return result;
}

Result<Comparison> assess(CollisionProbability cut, Support support) noexcept {
    if (!valid_cut(cut)) return std::unexpected(Error::invalid_input);
    Comparison result;
    const auto& [expected, actual, now] = support;
    if (const auto bounds = evidence::bound(expected, actual, now)) {
        result.planning = bounds->low >= cut.value   ? Match::yes
                          : bounds->high < cut.value ? Match::no
                                                     : Match::unknown;
        result.post = evidence::post(expected, actual, cut.value, now);
        result.review = result.planning == Match::unknown || result.post == Match::unknown;
    }
    return result;
}

Result<Verification> verify(std::optional<double> actual, Reference reference) noexcept {
    const auto [expected, absolute, relative, strict] = reference;
    if (!std::isfinite(expected) || !std::isfinite(absolute) || !std::isfinite(relative) ||
        absolute < 0. || relative < 0. || (actual && !std::isfinite(*actual)))
        return std::unexpected(Error::invalid_input);
    const auto bound = std::max(absolute, relative * std::abs(expected));
    if (!std::isfinite(bound)) return std::unexpected(Error::invalid_input);
    if (!actual) return Verification{bound, false};
    const auto error = std::abs(*actual - expected);
    return Verification{bound, strict ? error < bound : error <= bound};
}
} // namespace conjkit::study
