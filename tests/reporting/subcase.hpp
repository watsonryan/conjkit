/**
 * @file subcase.hpp
 * @brief Emit assertion counts per named acceptance case in verbose CTest and JUnit output.
 * @author Watson
 */
#pragma once
#include "check.hpp"

/// @brief Report a trusted literal identifier and assertion deltas in one JSON object.
/// @param id Handoff identifier using only ASCII letters, numbers, underscores and periods.
/// @param initial_checks Assertion count on entry.
/// @param initial_failures Failed assertion count on entry.
inline void report_subcase(const char* id, unsigned initial_checks, unsigned initial_failures) {
    if (checks == initial_checks) CHECK(false && "empty named test case");
    std::printf("{\"id\":\"%s\",\"checks\":%u,\"failures\":%u}\n", id, checks - initial_checks,
                failures - initial_failures);
}

/// @brief Keep every assertion in its original test process and emit a named result.
/// @tparam F Callable test block.
/// @param id Handoff identifier.
/// @param run Function containing one or more checks.
template <typename F> void subcase(const char* id, F run) {
    const unsigned before = checks, failed = failures;
    run();
    report_subcase(id, before, failed);
}
