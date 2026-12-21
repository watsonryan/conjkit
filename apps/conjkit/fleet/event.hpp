/**
 * @file event.hpp
 * @brief Pairwise nominal minima exchanged by the fleet and TraCSS commands.
 * @author Watson
 */
#pragma once
#include <conjkit/fleet_minima.hpp>

namespace conjkit::case_io::tracss {
/// @brief One physical minimum with both directions of the screening test retained.
using Event = fleet_minima::Event;
} // namespace conjkit::case_io::tracss
