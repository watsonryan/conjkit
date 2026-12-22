/**
 * @file transport.hpp
 * @brief Resolve UTC labels and transform Cartesian states and covariances at a common epoch.
 * @author Watson
 */
#pragma once
#include <conjkit/io/products.hpp>
#include <span>
#include <string_view>

namespace conjkit::io {
/// @brief Effective UTC midnight and subsequent offset.
struct Offset {
    std::chrono::year_month_day effective; ///< First day at the new offset.
    std::chrono::seconds tai_minus_utc;    ///< Whole SI seconds to add to ordinary UTC labels.
};
/// @brief Caller-pinned post-1971 UTC data with an explicit coverage end.
struct OffsetTable {
    std::span<const Offset> changes; ///< Baseline followed by chronological unit changes.
    std::chrono::year_month_day end; ///< First excluded UTC day.
};
/// @brief Failures before or during state or time preparation.
enum class TransportError {
    invalid_table,      ///< Invalid coverage, offset, order or leap step.
    invalid_utc,        ///< Outside coverage or invalid label for that UTC day.
    wrong_offset,       ///< Claimed offset disagrees with table.
    invalid_epoch,      ///< Rotation and state epochs differ.
    invalid_frame,      ///< Unknown or mismatched axes.
    invalid_rotation,   ///< Nonfinite, improper or inconsistent rotation and derivative.
    invalid_eop,        ///< Missing or inconsistent terrestrial orientation data.
    invalid_state,      ///< Nonfinite input or degenerate RTN geometry.
    invalid_covariance, ///< Nonfinite, asymmetric or non-positive matrix.
    ill_conditioned,    ///< Scaled covariance pivot or RTN separation too small.
    range               ///< Arithmetic overflow or underflow prevented transport.
};

/// @brief Name a time or frame transport failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(TransportError error) noexcept {
    switch (error) {
    case TransportError::invalid_table:
        return "invalid_table";
    case TransportError::invalid_utc:
        return "invalid_utc";
    case TransportError::wrong_offset:
        return "wrong_offset";
    case TransportError::invalid_epoch:
        return "invalid_epoch";
    case TransportError::invalid_frame:
        return "invalid_frame";
    case TransportError::invalid_rotation:
        return "invalid_rotation";
    case TransportError::invalid_eop:
        return "invalid_eop";
    case TransportError::invalid_state:
        return "invalid_state";
    case TransportError::invalid_covariance:
        return "invalid_covariance";
    case TransportError::ill_conditioned:
        return "ill_conditioned";
    case TransportError::range:
        return "range";
    }
    return "unknown";
}
/// @brief Checked preparation result.
/// @tparam T Successful result type.
template <class T> using Prepared = std::expected<T, TransportError>;
/**
 * @brief Convert UTC to TAI using a finite table with positive or negative leap seconds.
 * @param utc UTC date and elapsed nanoseconds, including any positive leap second.
 * @param table Pinned offset schedule with exclusive end.
 * @param claimed Optional independent TAI minus UTC offset in seconds to verify.
 * @return Absolute TAI nanoseconds or a coverage, leap or offset error.
 */
[[nodiscard]] Prepared<Instant> resolve(Utc utc, OffsetTable table,
                                        std::optional<std::chrono::seconds> claimed = {}) noexcept;

/**
 * @brief Parse an ISO calendar or ordinal UTC label with leap validation.
 * @param text Timestamp with optional Z and an optional fraction of one to nine digits.
 * @param table Finite caller-supplied offset schedule.
 * @return UTC label validated against the actual day length or a parse error.
 */
[[nodiscard]] Parsed<Utc> parse_utc_label(std::string_view text, OffsetTable table);
/// @brief Three Cartesian rows of a rotation or rotation derivative.
using conjkit::Matrix3;
/// @brief Cartesian position then velocity covariance in m², m²/s and m²/s².
using conjkit::Matrix6;
/// @brief Earth orientation evidence for a supplied terrestrial rotation.
struct EarthOrientation {
    Utc utc;                     ///< UTC interpolation epoch.
    std::chrono::seconds offset; ///< TAI minus UTC at this epoch.
    double ut1_minus_utc_s;      ///< UT1 minus UTC in seconds.
    double xp_rad;               ///< Pole X in radians.
    double yp_rad;               ///< Pole Y in radians.
    double excess_lod_s;         ///< Excess duration of day in SI seconds.
};
/// @brief Caller-supplied proper rotation about a shared geocenter.
struct Rotation {
    Frame from;    ///< Input coordinate axes.
    Frame to;      ///< Output coordinate axes.
    Instant epoch; ///< Exact TAI evaluation time.
    Matrix3 r;     ///< Dimensionless rotation mapping source columns to target columns.
    Matrix3 rate;  ///< Derivative of r per SI second.
    std::optional<EarthOrientation> earth{}; ///< Required whenever terrestrial axes participate.
};
/// @brief Common-epoch Cartesian state and optional Cartesian uncertainty.
struct Cartesian {
    Frame frame;   ///< Axes of state and matrix.
    Instant epoch; ///< Absolute TAI epoch.
    State state;   ///< Position in meters and coordinate derivative in m/s.
    std::optional<Covariance6> covariance{}; ///< Full SI covariance in the same frame.
};
/**
 * @brief Transform position, velocity and the entire Cartesian covariance at one epoch.
 * @param input State and optional covariance with explicit source frame.
 * @param transform Supplied rotation and derivative at input epoch.
 * @param table UTC schedule for terrestrial orientation evidence.
 * @return Transformed Cartesian product or validation failure.
 */
[[nodiscard]] Prepared<Cartesian> transport(const Cartesian& input, const Rotation& transform,
                                            OffsetTable table = {}) noexcept;
/**
 * @brief Rotate instantaneous RTN position and velocity error projections to Cartesian axes.
 * @param object Inertial CDM state and optional unscaled RTN covariance.
 * @param epoch TAI instant of the CDM closest approach.
 * @param allow_deterministic Permit explicit zero velocity rows with zero matching columns.
 * @return Inertial Cartesian state and optional covariance, or geometry or conditioning error.
 * @pre Velocity errors must be projections of inertial velocity perturbations. Rotating-frame
 *      coordinate rates require a separate basis derivative.
 */
[[nodiscard]] Prepared<Cartesian> inertial_cartesian(const CdmObject& object, Instant epoch,
                                                     bool allow_deterministic = false) noexcept;
} // namespace conjkit::io
