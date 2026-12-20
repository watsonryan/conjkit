/**
 * @file check.hpp
 * @brief Count regression checks and report failures in optimized builds.
 * @author Watson
 */
#pragma once

#include <cstdio>

/// Number of checks evaluated by this test process.
inline unsigned checks = 0;
/// Number of failed checks recorded by this process.
inline unsigned failures = 0;

/**
 * @brief Count one assertion and print a diagnostic when it fails.
 * @param passed Result of evaluating the assertion.
 * @param condition Source text of the asserted expression.
 * @param line One-based source line that invoked the check.
 */
inline void check(bool passed, const char* condition, int line) {
    ++checks;
    if (!passed) {
        ++failures;
        std::fprintf(stderr, "Line %d, check %u failed: %s\n", line, checks, condition);
    }
}

/**
 * @brief Evaluate the expression once and record its text and source line.
 * @param ... Expression convertible to bool.
 */
#define CHECK(...) check(static_cast<bool>((__VA_ARGS__)), #__VA_ARGS__, __LINE__)

/**
 * @brief Print the total checks and failures for the current test executable.
 * @return Zero if all checks passed and one otherwise.
 */
inline int finish() {
    std::printf("%u checks, %u failures\n", checks, failures);
    return failures != 0;
}
