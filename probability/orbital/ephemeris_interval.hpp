/**
 * @file ephemeris_interval.hpp
 * @brief Mean and covariance brackets and private entry points for ephemeris integration.
 * @author Watson
 */
#pragma once
#include <conjkit/ephemeris_pc.hpp>

namespace conjkit::ephemeris_pc::detail {
using trajectory::Profile;

/// @brief Source step bracketing one merged segment.
struct Step {
    const Sample& left;  ///< Earlier source sample.
    const Sample& right; ///< Later source sample.
    double duration;     ///< Full source spacing in SI seconds.
    double first;        ///< Interpolation parameter at the segment start.
    double last;         ///< Interpolation parameter at the segment end.
    Profile profile{};   ///< Mean interpolation declared by the source, if any.

    /**
     * @brief Evaluate the mean and its derivative relative to a local position origin.
     * @param u Fraction of the original source step, from zero to one.
     * @param origin Inertial reference position in meters to subtract before interpolation.
     * @return Mean Cartesian state with the one-sided velocity on linear steps.
     */
    CartesianState mean(double u, Vec3 origin) const noexcept;
};

/// @brief Original mean and covariance supports of one object, clipped to the same interval.
struct Supports {
    const Step& state;       ///< State interpolation, including the original mean profile.
    const Step& uncertainty; ///< Covariance interpolation on its own source time grid.

    /// @brief Evaluate linear position covariance independently of the nominal state.
    /// @param f Fraction of the merged segment.
    /// @param origin Common inertial position to subtract.
    /// @return Mean, linear position covariance and half its derivative.
    rates::Flow interpolate(double f, Vec3 origin) const noexcept;
};

/**
 * @brief Preserve the complete source step while clipping its domain to a segment.
 * @param track Ordered ephemeris with both bracketing knots available.
 * @param i Index of the later source sample.
 * @param s Subinterval covered by the two source samples.
 * @param profile Optional declared mean interpolation.
 * @return Source step and clipped parameter range.
 */
Step step(Track track, std::size_t i, const Segment& s,
          Profile profile = Profile::unspecified) noexcept;

/**
 * @brief Combine independent positional marginals under deterministic relative error transport.
 * @param a Primary source step.
 * @param b Secondary source step.
 * @param fraction Time fraction on the common segment.
 * @return Relative mean, covariance and conditional velocity field.
 */
rates::Flow relative(Supports a, Supports b, double fraction) noexcept;

/// @brief Check all four original uncertainty knots before clipping or constructing a model.
/// @param a Primary covariance bracket.
/// @param b Secondary covariance bracket.
/// @param transport Explicit choice of uncertainty model.
/// @param[out] s Segment receiving the two source dimension flags.
/// @param orbital Allow singular source modes for orbital conditioning only.
/// @return The first missing, mismatched or invalid input, if any.
std::optional<Status> covariance_issue(const Step& a, const Step& b, Transport transport,
                                       Segment& s, bool orbital = false);

/// @brief Integrate the requested nonorbital transport after checking both original brackets.
/// @param a Primary mean and covariance supports.
/// @param b Secondary mean and covariance supports.
/// @param radius Combined hard-body radius in meters.
/// @param options Explicit model and integration limits.
/// @param[in,out] s Merged segment receiving the history or failure reason.
/// @return Coverage status for this segment.
Status integrate_sampled(Supports a, Supports b, double radius, const Options& options, Segment& s);

/// @brief Integrate a merged interval using orbital covariance transport.
/// @param a Primary orbit source.
/// @param i Right primary index.
/// @param b Secondary orbit source.
/// @param j Right secondary index.
/// @param radius Hard-body radius in meters.
/// @param options Timing and orbital settings.
/// @param[in,out] s Merged segment receiving screening and diagnostic data.
/// @return Blended rate history or typed numerical error.
std::expected<rates::History, rates::Error> orbital_history(Track a, std::size_t i, Track b,
                                                            std::size_t j, double radius,
                                                            const Options& options, Segment& s);

/// @brief Accumulate available counts and publish whole-window statements only for complete
/// coverage.
/// @param result Complete ordered interval inventory.
/// @param options Requested probability assumptions.
/// @return Final study or arithmetic failure.
std::expected<Report, Error> aggregate(Report result, const Options& options);
} // namespace conjkit::ephemeris_pc::detail
