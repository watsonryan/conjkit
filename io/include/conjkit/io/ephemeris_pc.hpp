/**
 * @file ephemeris_pc.hpp
 * @brief Count expected entries directly on two decoded Orbit Ephemeris Messages.
 * @author Watson
 */
#pragma once
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/io/trajectory.hpp>
#include <conjkit/radius.hpp>

#include <cstdint>

namespace conjkit::ephemeris_pc {
/// @brief Evaluate the common usable window of two inertial OEM products.
/// @param primary First OEM, in meters and seconds after parsing.
/// @param secondary Second OEM with a distinct object identifier.
/// @param offsets UTC offset table covering both products.
/// @param radius Positive combined hard-body radius in meters.
/// @param independent Explicit independent-error declaration.
/// @param options Integration and model controls.
/// @param primary_id Archive ID assigned to the first object for external comparison.
/// @param secondary_id Archive ID assigned to the second object for external comparison.
/// @return Report retaining gaps and failures, or a metadata or time error.
[[nodiscard]] std::expected<Report, Error>
evaluate(const io::Oem& primary, const io::Oem& secondary, io::OffsetTable offsets,
         HardBodyRadius radius, encounter::Independent independent, Options options,
         std::uint64_t primary_id = 1, std::uint64_t secondary_id = 2);
} // namespace conjkit::ephemeris_pc
