/**
 * @file readers.hpp
 * @brief Decode CSV time series and CCSDS OCM messages into native SI trajectories.
 * @author Watson
 */
#pragma once
#include <conjkit/io/products.hpp>
#include <conjkit/io/transport.hpp>
#include <conjkit/trajectory/states.hpp>

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace conjkit::io {
/// @brief Time convention of one CSV column, command option or message tag.
enum class Clock {
    utc,      ///< ISO calendar or ordinal UTC label resolved through the offset table.
    tai_ns,   ///< Signed integer nanoseconds since 1970-01-01 TAI.
    elapsed_s ///< Signed decimal seconds from an origin shared by every file in a study.
};

/**
 * @brief Convert one written time to integer nanoseconds without rounding through binary64.
 * @param clock Convention of the text.
 * @param text Timestamp, integer nanoseconds or decimal seconds with up to nine decimals.
 * @param table Pinned UTC schedule, used only for UTC labels.
 * @return Absolute TAI instant, or elapsed nanoseconds held in an Instant for Clock::elapsed_s.
 *         A rejected text reports line zero.
 */
[[nodiscard]] Parsed<Instant> parse_epoch(Clock clock, std::string_view text, OffsetTable table);

/**
 * @brief Restore the UTC date and time of a TAI instant, including positive leap seconds.
 * @param instant Absolute TAI epoch.
 * @param table Pinned UTC schedule.
 * @return Label that resolves back to the same instant, or no value outside the table.
 */
[[nodiscard]] std::optional<Utc> utc_label(Instant instant, OffsetTable table);

/// @brief One continuous CSV track with any covariance columns it carried.
struct CsvTrajectory {
    trajectory::NativeSegment segment; ///< Ordered SI samples in the caller's frame.
    bool elapsed;                      ///< True for t_s, false for absolute tai_ns or utc.
};

/// @brief Covariance samples from a file without states, on their own time grid.
struct CsvCovariance {
    std::vector<trajectory::NativeCovariance> rows; ///< Ordered position or full-state blocks.
    bool elapsed;                                   ///< True for t_s, false for absolute epochs.
};

/**
 * @brief Read `t_s|tai_ns|utc,x_m,y_m,z_m[,vx_mps,vy_mps,vz_mps][,covariance]` rows.
 * @details Positions alone select linear interpolation. Velocities leave the profile
 * unspecified for the normalization request to decide. Covariance columns are either
 * `xx_m2,xy_m2,xz_m2,yy_m2,yz_m2,zz_m2` or the 21 lower-triangle entries `c11` to `c66`.
 * Blank lines and lines starting with `#` are skipped.
 * @param bytes Complete file contents.
 * @param frame Common inertial axes of every state and covariance.
 * @param table Pinned UTC schedule, used only for a utc column.
 * @return At least two states with strictly increasing epochs, or the first rejected line.
 *         Line zero marks a fault of the whole file.
 */
[[nodiscard]] Parsed<CsvTrajectory> parse_csv_trajectory(std::string_view bytes,
                                                         ReferenceFrame frame, OffsetTable table);

/**
 * @brief Read `t_s|tai_ns|utc` followed by position or full-state covariance columns.
 * @param bytes Complete file contents.
 * @param frame Inertial axes of every matrix.
 * @param table Pinned UTC schedule, used only for a utc column.
 * @return At least one covariance with strictly increasing epochs, or the first rejected line.
 */
[[nodiscard]] Parsed<CsvCovariance> parse_csv_covariance(std::string_view bytes,
                                                         ReferenceFrame frame, OffsetTable table);

/// @brief One decoded Orbit Comprehensive Message with its identity and usable limits.
struct Ocm {
    trajectory::NativeProduct trajectory; ///< Designator, originator, creation time and arcs.
    ReferenceFrame frame{};               ///< GCRF or EME2000, shared by every TRAJ block.
    std::string catalog;                  ///< CATALOG_NAME, empty when absent.
    std::string international_designator; ///< INTERNATIONAL_DESIGNATOR, empty when absent.
    std::string object_name;              ///< OBJECT_NAME, empty when absent.
    std::optional<Instant> od_epoch{};    ///< OD_EPOCH of the orbit determination block.
    Instant first{};                      ///< Usable start of the first TRAJ block.
    Instant last{};                       ///< Usable stop of the last TRAJ block.
};

/**
 * @brief Decode a CCSDS OCM 3.0 KVN message with Earth-centered Cartesian histories.
 * @details Each TRAJ block needs CARTPV or CARTPVA states in km and km/s with cubic Hermite
 * interpolation. An optional COV block per TRAJ supplies CARTP or CARTPV lower triangles in
 * the trajectory frame or in RSW_INERTIAL or TNW_INERTIAL axes, which are rotated at each
 * state. State epochs must increase strictly across all blocks.
 * @param bytes KVN text starting at CCSDS_OCM_VERS.
 * @param table Pinned UTC schedule covering every epoch in the message.
 * @return SI states and covariances with TAI epochs, or the first rejected line.
 */
[[nodiscard]] Parsed<Ocm> parse_ocm_kvn(std::string_view bytes, OffsetTable table);
} // namespace conjkit::io
