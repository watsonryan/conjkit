/**
 * @file fail_fast.hpp
 * @brief Stop parser and history tests before they dereference a failed prerequisite.
 * @author Watson
 */
#pragma once
#include <cstdio>
#include <cstdlib>

/// @brief Evaluate once and exit with the failed expression, even in release builds.
/// @param ... Expression convertible to bool.
#define CHECK(...)                                                                                 \
    do {                                                                                           \
        if (!static_cast<bool>((__VA_ARGS__))) {                                                   \
            std::fprintf(stderr, "%s:%d failed: %s\n", __FILE__, __LINE__, #__VA_ARGS__);          \
            std::exit(1);                                                                          \
        }                                                                                          \
    } while (false)
