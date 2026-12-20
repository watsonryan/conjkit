/**
 * @file replay.cpp
 * @brief Replay a near-Earth observation at the Basic reporting thresholds.
 * @author Watson
 */
#include <conjkit/reporting/near_earth.hpp>

#include <cstdio>
#include <string>

using namespace conjkit;

/// Host archive entry pairing an original message excerpt with its decoded evidence.
struct ArchivedEvent {
    std::string bytes;   ///< Received text with source spelling and line endings preserved.
    ProviderEvent event; ///< Decoded synthetic observation and measurements.
};

/**
 * @brief Check routine and emergency criteria for an eligible event three days from TCA.
 * @return Zero on success, one for invalid measurements, two for a replay fault or
 * three if the observed matches differ from the expected pair.
 */
int main() {
    const auto profile = ReportingProfile::near_earth_v17(Service::basic, Source::hac);
    const auto pc = Probability::decimal(1, -7);
    const auto miss = MissMeters::decimal(1000, 0);
    if (!pc || !miss) return 1;

    const ArchivedEvent received{
        "MISS_DISTANCE = 1000 [m]\r\nCOLLISION_PROBABILITY = 1.0E-7\r\n",
        {.observation =
             {.primary = 1, .secondary = 2, .message_id = 42, .revision = 1, .cdm_received = true},
         .screen = ScreenEvidence{profile, Match::yes},
         .screened_at = Instant{1'800'000'000'000'000'000LL},
         .tca = TcaWindow::point(Instant{1'800'259'200'000'000'000LL}), // +3 days
         .miss = *miss,
         .pc = *pc}};

    const auto result = reporting::replay(received.event, profile);
    if (!result) return 2;
    if (result->routine.match != Match::yes || result->emergency.match != Match::no) return 3;
    std::puts("Routine CDM matches. Emergency criteria do not match.");
}
