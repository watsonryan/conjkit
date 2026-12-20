/**
 * @file assessment.cpp
 * @brief Combine interval comparisons and urgency factors for a study policy.
 * @author Watson
 */
#include <conjkit/assessment.hpp>

#include <cerrno>
#include <charconv>
#include <cstdlib>
#include <limits>

namespace conjkit::assessment {
namespace {
/// @brief Extract only a caller-validated enclosure, never infer hidden precision.
/// @tparam T Checked measurement type.
/// @param value Optional measurement with its source representation.
/// @return Enclosure in the original units or no bounds for missing or point data.
template <class T> std::optional<Enclosure> bounds(const std::optional<T>& value) noexcept {
    if (value) {
        const auto evidence = value->evidence();
        if (auto b = std::get_if<Enclosure>(&evidence)) return *b;
    }
    return {};
}
/**
 * @brief Convert a provider decimal once for the local binary64 priority comparison.
 * @param decimal Nonnegative probability token validated by the contracts layer.
 * @return Rounded point estimate for escalation only. Underflow cannot establish a negative.
 * @note Integer digits and an exponent avoid a locale-dependent decimal separator.
 */
double point_value(Decimal decimal) noexcept {
    if (decimal.coefficient == 0) return 0;
    // Reserve disjoint capacity for the coefficient, 'e', signed exponent
    // and a trailing zero. The coefficient is already known to be positive.
    constexpr auto coefficient_width = std::numeric_limits<std::int64_t>::digits10 + 1;
    constexpr auto exponent_width = std::numeric_limits<int>::digits10 + 2;
    char digits[coefficient_width + 1 + exponent_width + 1]{};
    auto exponent = std::to_chars(digits, digits + coefficient_width, decimal.coefficient).ptr;
    *exponent++ = 'e';
    std::to_chars(exponent, exponent + exponent_width, decimal.exponent);
    const auto previous = errno;
    const auto value = std::strtod(digits, nullptr);
    errno = previous;
    return value;
}
} // namespace

std::expected<Instant, Error> review_deadline(Instant latest, Margins margins) noexcept {
    // Subtract each term separately. The total may exceed a signed duration even
    // when both timestamps are representable.
    for (const auto margin : {margins.propagation, margins.trade, margins.screening,
                              margins.coordination, margins.uplink, margins.execution}) {
        if (margin.count() < 0) return std::unexpected(Error::invalid_margin);
        if (latest.tai_ns < std::numeric_limits<std::int64_t>::min() + margin.count())
            return std::unexpected(Error::time_overflow);
        latest.tai_ns -= margin.count();
    }
    return latest;
}

std::expected<Assessment, Error> evaluate(const Evidence& evidence, Policy policy,
                                          Instant now) noexcept {
    const auto cut = policy.planning_pc;
    if (!(cut > 0 && cut <= 1)) return std::unexpected(Error::invalid_policy);
    const auto pc = bounds(evidence.pc);
    const auto miss = bounds(evidence.miss);
    const auto radius = bounds(evidence.radius);
    if (radius && radius->low == 0) return std::unexpected(Error::invalid_radius);
    Assessment result{.priority = Priority::review,
                      .probability = Match::unknown,
                      .overlap = Match::unknown,
                      .high_estimate = false,
                      .possible_overlap = false,
                      .observed_emergency = evidence.observed_emergency,
                      .incomplete = !evidence.coverage_complete,
                      .stale = !evidence.valid_until || now >= *evidence.valid_until,
                      .overdue = evidence.review_by && now >= *evidence.review_by,
                      .unknown_deadline = !evidence.review_by};
    if (pc) {
        if (pc->low >= cut) result.probability = Match::yes;
        if (pc->high < cut) result.probability = Match::no;
    } else if (evidence.pc) {
        const auto value = evidence.pc->evidence();
        if (auto point = std::get_if<Binary64>(&value)) result.high_estimate = point->value >= cut;
        if (auto token = std::get_if<Decimal>(&value))
            result.high_estimate = point_value(*token) >= cut;
    }
    if (miss && radius) {
        result.possible_overlap = miss->low <= radius->high;
        if (miss->high <= radius->low) result.overlap = Match::yes;
        if (!result.possible_overlap) result.overlap = Match::no;
    }
    if (result.observed_emergency || result.possible_overlap || result.high_estimate ||
        result.probability == Match::yes || result.overdue) {
        result.priority = Priority::plan;
    } else if (!result.unknown_deadline && !result.incomplete && !result.stale &&
               result.probability == Match::no && result.overlap == Match::no) {
        result.priority = Priority::monitor;
    }
    return result;
}
} // namespace conjkit::assessment
