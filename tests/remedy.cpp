/**
 * @file remedy.cpp
 * @brief Check the advice that each reason and field fault selects, and the exit statuses.
 * @author Watson
 */
#include "apps/case_io/remedy.hpp"
#include "reporting/check.hpp"

#include <string_view>

namespace {
using namespace conjkit;
using case_io::Remedy;
using case_io::remedy_of;
using pair_screen::Reason;

/// @brief Derive the advice from the words of an identifier, as earlier releases did.
/// @param name Published identifier of a reason.
/// @return Remedy that the wording of the identifier calls for.
constexpr Remedy named(std::string_view name) {
    const auto has = [&](std::string_view word) { return name.find(word) != name.npos; };
    if (has("covariance")) return Remedy::covariance;
    if (has("dependence")) return Remedy::dependence;
    if (has("radius")) return Remedy::radii;
    if (has("spacing") || has("gap")) return Remedy::spacing;
    if (has("frame")) return Remedy::frame;
    if (has("slow")) return Remedy::slow_encounter;
    if (has("linear")) return Remedy::velocity;
    if (has("boundary") || has("window")) return Remedy::coverage;
    return Remedy::unspecified;
}

/// @brief Require the typed choice to agree with the wording of every published reason.
void reasons() {
    unsigned specific{};
    for (int value = 0; value < 256; ++value) {
        const auto reason = static_cast<Reason>(value);
        const auto name = pair_screen::reason_name(reason);
        if (name == "unknown") {
            CHECK(remedy_of(reason) == Remedy::unspecified);
            continue;
        }
        CHECK(remedy_of(reason) == named(name));
        specific += remedy_of(reason) != Remedy::unspecified;
    }
    CHECK(specific == 17);
    static_assert(remedy_of(Reason::none) == Remedy::unspecified);
    static_assert(remedy_of(Reason::not_requested) == Remedy::unspecified);
    static_assert(remedy_of(Reason::bad_joint_covariance) == Remedy::covariance);
    static_assert(remedy_of(Reason::slow_encounter) == Remedy::slow_encounter);
}

/// @brief Match a field fault by its whole identifier and ignore the detail after it.
void fields() {
    static_assert(remedy_of("asymmetric_covariance") == Remedy::covariance);
    static_assert(remedy_of("invalid_covariance row 2") == Remedy::covariance);
    static_assert(remedy_of("undersized_screen") == Remedy::radii);
    static_assert(remedy_of("frame_mismatch") == Remedy::frame);
    static_assert(remedy_of("invalid_window") == Remedy::coverage);
    // A longer identifier that only contains a known one is not that fault.
    static_assert(remedy_of("frame_mismatched") == Remedy::unspecified);
    static_assert(remedy_of("expected a number") == Remedy::unspecified);
    static_assert(remedy_of("") == Remedy::unspecified);
}

/// @brief Keep the published integer of each exit status, which scripts and reports read.
void statuses() {
    using case_io::Exit;
    static_assert(static_cast<int>(Exit::success) == 0 && static_cast<int>(Exit::usage) == 2 &&
                  static_cast<int>(Exit::input) == 3 && static_cast<int>(Exit::incomplete) == 4 &&
                  static_cast<int>(Exit::disagreement) == 5 && static_cast<int>(Exit::output) == 6);
    // A diagnostic raised without a status is a fault of the request.
    static_assert(case_io::Diagnostic{}.code == Exit::usage);
    CHECK(case_io::Diagnostic{Exit::input, "unavailable input"}.code == Exit::input);
}
} // namespace

/// @brief Run the advice checks.
/// @return Zero if every check passes.
int main() {
    reasons();
    fields();
    statuses();
    return finish();
}
