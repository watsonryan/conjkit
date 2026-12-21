/**
 * @file ocm.hpp
 * @brief Decode CCSDS orbit comprehensive messages for the trajectory commands.
 * @author Watson
 */
#pragma once

#include "inputs/trajectory.hpp"

namespace conjkit::case_io::pair {
/// @brief Resolve an OCM time tag without rounding elapsed seconds through binary64.
/// @param zero UTC time origin expressed on the continuous TAI scale.
/// @param tag Absolute UTC label or signed decimal seconds from EPOCH_TZERO.
/// @return Absolute instant within the pinned UTC table.
Instant ocm_epoch(Instant zero, std::string_view tag);

/// @brief Convert one CCSDS OCM 3.0 KVN product to the native trajectory representation.
/// @param contents KVN bytes starting with CCSDS_OCM_VERS.
/// @return Owned state and covariance samples in SI with usable limits and source identity.
Product read_ocm(std::string_view contents);
} // namespace conjkit::case_io::pair
