/**
 * @file error_names.cpp
 * @brief Require a distinct stable name for every public error value and check propagation.
 * @author Watson
 */
#include <conjkit/adapters.hpp>
#include <conjkit/analysis.hpp>
#include <conjkit/assessment.hpp>
#include <conjkit/audit.hpp>
#include <conjkit/bfmc.hpp>
#include <conjkit/conditional.hpp>
#include <conjkit/credibility.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/ephemeris.hpp>
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/errors.hpp>
#include <conjkit/fleet.hpp>
#include <conjkit/foster.hpp>
#include <conjkit/ground.hpp>
#include <conjkit/hall.hpp>
#include <conjkit/history.hpp>
#include <conjkit/io/transport.hpp>
#include <conjkit/manifest.hpp>
#include <conjkit/methods.hpp>
#include <conjkit/multistep.hpp>
#include <conjkit/orbital_rescreen.hpp>
#include <conjkit/orbital_sampling.hpp>
#include <conjkit/pair_screen.hpp>
#include <conjkit/pc.hpp>
#include <conjkit/rates.hpp>
#include <conjkit/refine.hpp>
#include <conjkit/rescreen.hpp>
#include <conjkit/sampling.hpp>
#include <conjkit/scaling.hpp>
#include <conjkit/schedule.hpp>
#include <conjkit/screen.hpp>
#include <conjkit/sequence.hpp>
#include <conjkit/shards.hpp>
#include <conjkit/study.hpp>
#include <conjkit/tiles.hpp>
#include <conjkit/trajectory.hpp>
#include <conjkit/trajectory_mc.hpp>
#include <conjkit/uncertainty.hpp>
#include "reporting/check.hpp"

#include <cstddef>
#include <expected>
#include <set>
#include <string_view>

namespace {
using namespace conjkit;

/// @brief Accept lowercase words joined by underscores, with an optional component prefix.
/// @param name Candidate identifier.
/// @return True for a nonempty identifier safe to persist in a record.
bool identifier(std::string_view name) {
    if (name.empty() || name.front() == '.' || name.back() == '.') return false;
    for (const char c : name)
        if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '.'))
            return false;
    return true;
}

/// @brief Count the named values of an error type over the whole byte range.
/// @tparam E Error enumeration with an error_name overload in its own namespace.
/// @return Number of values with a name of their own. Every such name is distinct.
template <class E> std::size_t named() {
    std::set<std::string_view> names;
    std::size_t count = 0;
    for (int value = 0; value < 256; ++value) {
        const std::string_view name = error_name(static_cast<E>(value));
        if (name == "unknown" || name.ends_with(".unknown")) continue;
        ++count;
        CHECK(identifier(name) && names.insert(name).second);
    }
    return count;
}
/// @brief Check that a failed result hands its error to a caller with another value type.
void propagation() {
    const std::expected<int, pc::Error> failed = std::unexpected(pc::Error::underflow);
    static_assert(noexcept(error_of(failed)));
    const auto same = [&]() -> std::expected<double, pc::Error> {
        if (!failed) return error_of(failed);
        return 1.;
    };
    const auto result = same();
    CHECK(!result && result.error() == pc::Error::underflow);
    // A caller whose failure is a variant accepts the narrower error unchanged.
    const auto wider = [&]() -> std::expected<double, uncertainty::Failure> {
        return error_of(failed);
    };
    const auto widened = wider();
    const auto* kept = widened ? nullptr : std::get_if<pc::Error>(&widened.error());
    CHECK(kept && *kept == pc::Error::underflow);
    constexpr std::expected<int, Fault> fault = std::unexpected(Fault::bad_time);
    static_assert(error_of(fault).error() == Fault::bad_time);
}
} // namespace

/// @brief Check each error type against its declared number of enumerators.
/// @return Zero if every check passes.
int main() {
    CHECK(named<assessment::Error>() == 2 &&
          error_name(assessment::Error::invalid_policy) == "invalid_policy" &&
          error_name(assessment::Error::invalid_radius) == "invalid_radius");
    CHECK(named<audit::Error>() == 4 &&
          error_name(audit::Error::different_cutoff) == "different_cutoff" &&
          error_name(audit::Error::invalid_limit) == "invalid_limit");
    CHECK(named<history::Error>() == 3 &&
          error_name(history::Error::invalid_limit) == "invalid_limit" &&
          error_name(history::Error::duplicate_key) == "duplicate_key");
    CHECK(named<manifest::Error>() == 14 &&
          error_name(manifest::Error::bad_record) == "bad_record" &&
          error_name(manifest::Error::outside_support) == "outside_support");
    CHECK(named<Fault>() == 8 && error_name(Fault::unsupported_profile) == "unsupported_profile" &&
          error_name(Fault::bad_probability) == "bad_probability");
    CHECK(named<io::TransportError>() == 11 &&
          error_name(io::TransportError::invalid_table) == "invalid_table" &&
          error_name(io::TransportError::range) == "range");
    CHECK(named<bfmc::Error>() == 12 && error_name(bfmc::Error::request) == "request" &&
          error_name(bfmc::Error::trailing) == "trailing");
    CHECK(named<conditional::Error>() == 12 &&
          error_name(conditional::Error::unjustified) == "unjustified" &&
          error_name(conditional::Error::numerical) == "numerical");
    CHECK(named<credibility::Error>() == 7 &&
          error_name(credibility::Error::invalid_input) == "invalid_input" &&
          error_name(credibility::Error::sample_limit) == "sample_limit");
    CHECK(named<ephemeris_pc::Error>() == 8 &&
          error_name(ephemeris_pc::Error::invalid_pair) == "invalid_pair" &&
          error_name(ephemeris_pc::Error::numerical_range) == "numerical_range");
    CHECK(named<pc::FosterError>() == 5 &&
          error_name(pc::FosterError::invalid_input) == "invalid_input" &&
          error_name(pc::FosterError::no_convergence) == "no_convergence");
    CHECK(named<hall::Error>() == 9 && error_name(hall::Error::invalid_input) == "invalid_input" &&
          error_name(hall::Error::numerical_range) == "numerical_range");
    CHECK(named<methods::LookupError>() == 2 &&
          error_name(methods::LookupError::unknown_method) == "unknown_method" &&
          error_name(methods::LookupError::wrong_revision) == "wrong_revision");
    CHECK(named<methods::PlanError>() == 3 &&
          error_name(methods::PlanError::empty_plan) == "empty_plan" &&
          error_name(methods::PlanError::insufficient_storage) == "insufficient_storage");
    CHECK(named<methods::Error>() == 6 && error_name(methods::Error::unwritten) == "unwritten" &&
          error_name(methods::Error::wrong_input) == "wrong_input");
    CHECK(named<multistep::Error>() == 5 &&
          error_name(multistep::Error::invalid_study) == "invalid_study" &&
          error_name(multistep::Error::invalid_result) == "invalid_result");
    CHECK(named<orbital_sampling::Error>() == 9 &&
          error_name(orbital_sampling::Error::invalid_input) == "invalid_input" &&
          error_name(orbital_sampling::Error::incomplete) == "incomplete");
    CHECK(named<pc::Error>() == 8 && error_name(pc::Error::invalid_input) == "pc.invalid_input" &&
          error_name(pc::Error::saturation) == "pc.saturation");
    CHECK(named<rates::Error>() == 7 &&
          error_name(rates::Error::invalid_input) == "invalid_input" &&
          error_name(rates::Error::work_limit) == "work_limit");
    CHECK(named<sampling::Error>() == 6 &&
          error_name(sampling::Error::invalid_input) == "invalid_input" &&
          error_name(sampling::Error::incomplete) == "incomplete");
    CHECK(named<scaling::Error>() == 5 &&
          error_name(scaling::Error::empty_request) == "empty_request" &&
          error_name(scaling::Error::covariance) == "covariance");
    CHECK(named<sequence::Error>() == 2 &&
          error_name(sequence::Error::invalid_plan) == "invalid_plan" &&
          error_name(sequence::Error::invalid_result) == "invalid_result");
    CHECK(named<uncertainty::Error>() == 4 &&
          error_name(uncertainty::Error::invalid) == "invalid" &&
          error_name(uncertainty::Error::numerical) == "numerical");
    CHECK(named<encounter::Error>() == 11 &&
          error_name(encounter::Error::invalid_limits) == "encounter.invalid_limits" &&
          error_name(encounter::Error::missing_dependence) == "encounter.missing_dependence");
    CHECK(named<ephemeris::Error>() == 6 &&
          error_name(ephemeris::Error::invalid_pair) == "invalid_pair" &&
          error_name(ephemeris::Error::no_storage) == "no_storage");
    CHECK(named<fleet::Error>() == 6 && error_name(fleet::Error::invalid_grid) == "invalid_grid" &&
          error_name(fleet::Error::no_capacity) == "no_capacity");
    CHECK(named<rescreen::BoundedError>() == 6 &&
          error_name(rescreen::BoundedError::primary_required) == "primary_required" &&
          error_name(rescreen::BoundedError::worker_failure) == "worker_failure");
    CHECK(named<screen::RefineError>() == 6 &&
          error_name(screen::RefineError::invalid_motion) == "invalid_motion" &&
          error_name(screen::RefineError::arithmetic_range) == "arithmetic_range");
    CHECK(named<rescreen::Error>() == 8 &&
          error_name(rescreen::Error::protected_required) == "protected_required" &&
          error_name(rescreen::Error::unsupported_environment) == "unsupported_environment");
    CHECK(named<schedule::Error>() == 5 &&
          error_name(schedule::Error::invalid_grid) == "invalid_grid" &&
          error_name(schedule::Error::unsupported_environment) == "unsupported_environment");
    CHECK(named<screen::Error>() == 4 &&
          error_name(screen::Error::invalid_motion) == "invalid_motion" &&
          error_name(screen::Error::unsupported_environment) == "unsupported_environment");
    CHECK(named<shards::Error>() == 3 &&
          error_name(shards::Error::missing_context) == "missing_context" &&
          error_name(shards::Error::invalid_task) == "invalid_task");
    CHECK(named<tiles::Error>() == 7 && error_name(tiles::Error::invalid_plan) == "invalid_plan" &&
          error_name(tiles::Error::interrupted) == "interrupted");
    CHECK(named<adapters::Error>() == 6 &&
          error_name(adapters::Error::unknown_method) == "unknown_method" &&
          error_name(adapters::Error::trial_budget) == "trial_budget");
    CHECK(named<analysis::Error>() == 5 && error_name(analysis::Error::bad_epoch) == "bad_epoch" &&
          error_name(analysis::Error::invalid_radius) == "invalid_radius");
    CHECK(named<ground::Error>() == 10 && error_name(ground::Error::revision) == "revision" &&
          error_name(ground::Error::audit) == "audit");
    CHECK(named<pair_screen::Error>() == 3 &&
          error_name(pair_screen::Error::invalid_input) == "invalid_input" &&
          error_name(pair_screen::Error::screening_failure) == "screening_failure");
    CHECK(named<study::Error>() == 10 &&
          error_name(study::Error::invalid_input) == "invalid_input" &&
          error_name(study::Error::inconsistent_inventory) == "inconsistent_inventory");
    CHECK(named<trajectory_mc::Error>() == 7 &&
          error_name(trajectory_mc::Error::invalid_plan) == "invalid_plan" &&
          error_name(trajectory_mc::Error::statistics_failure) == "statistics_failure");
    CHECK(named<trajectory::Error>() == 11 &&
          error_name(trajectory::Error::invalid_request) == "invalid_request" &&
          error_name(trajectory::Error::unsupported_environment) == "unsupported_environment");
    propagation();
    return finish();
}
