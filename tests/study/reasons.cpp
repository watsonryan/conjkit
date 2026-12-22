/**
 * @file reasons.cpp
 * @brief Check that each source error keeps its published name as a typed reason.
 * @author Watson
 */
#include "reporting/check.hpp"
#include "study/reasons.hpp"

#include <array>
#include <string_view>

namespace {
using namespace conjkit;
using pair_screen::Reason;
using pair_screen::reason_name;
using pair_screen::detail::reason;

/// @brief Compare the reason of each trajectory status with the name the trajectory publishes.
void support() {
    using trajectory::Status;
    CHECK(reason(Status::available) == Reason::none);
    for (int value = 0; value <= static_cast<int>(Status::arithmetic_range); ++value) {
        const auto status = static_cast<Status>(value);
        CHECK(reason_name(reason(status)) == trajectory::status_reason(status));
    }
}

/// @brief Compare the reason of each minimum diagnosis with its published name, in order.
void minimum() {
    constexpr std::array<std::string_view, 11> names{"stale",
                                                     "missing_coverage",
                                                     "work_limit",
                                                     "no_visit",
                                                     "unconfirmed",
                                                     "multiple_visits",
                                                     "plateau",
                                                     "competing_extrema",
                                                     "unsupported_boundary",
                                                     "unproved_curvature",
                                                     "time_range"};
    static_assert(names.size() == unsigned(orbital_fleet::MinimumIssue::time_range) + 1);
    for (unsigned value = 0; value < names.size(); ++value)
        CHECK(reason_name(reason(static_cast<orbital_fleet::MinimumIssue>(value))) == names[value]);
}

/// @brief Compare each projection and integration error with its name less the component prefix.
void estimators() {
    for (int value = 0; value <= static_cast<int>(encounter::Error::missing_dependence); ++value) {
        const auto error = static_cast<encounter::Error>(value);
        CHECK(reason_name(reason(error)) == encounter::error_name(error).substr(10));
        CHECK(encounter::error_name(error).starts_with("encounter."));
    }
    for (int value = 0; value <= static_cast<int>(pc::Error::saturation); ++value) {
        const auto error = static_cast<pc::Error>(value);
        CHECK(reason_name(reason(error)) == pc::error_name(error).substr(3));
        CHECK(pc::error_name(error).starts_with("pc."));
    }
    for (int value = 0; value <= static_cast<int>(pc::FosterError::no_convergence); ++value) {
        const auto error = static_cast<pc::FosterError>(value);
        CHECK(reason_name(reason(error)) == pc::error_name(error));
    }
    // Two estimators that fail for the same cause share one reason.
    CHECK(reason(pc::Error::numerical_range) == reason(pc::FosterError::numerical_range) &&
          reason(pc::Error::numerical_range) == reason(encounter::Error::numerical_range));
    CHECK(reason(pc::Error::invalid_input) == reason(pc::FosterError::invalid_input));
}
} // namespace

/// @brief Run the reason checks.
/// @return Zero if every check passes.
int main() {
    support();
    minimum();
    estimators();
    return finish();
}
