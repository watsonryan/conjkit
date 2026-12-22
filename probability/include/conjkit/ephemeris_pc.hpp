/**
 * @file ephemeris_pc.hpp
 * @brief Integrate Gaussian inward crossing rates from two inertial ephemerides.
 * @author Watson
 */
#pragma once

#include <conjkit/bfmc.hpp>
#include <conjkit/encounter.hpp>
#include <conjkit/rates.hpp>
#include <conjkit/trajectory.hpp>
#include <conjkit/radius.hpp>

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

/// @brief Ground studies on independently sampled inertial position distributions.
namespace conjkit::ephemeris_pc {

/// @brief Velocity blocks completing a full Cartesian state covariance.
struct Velocity {
    Covariance3 cross_m2ps{};     ///< Velocity rows, position columns in square meters per second.
    Covariance3 marginal_m2ps2{}; ///< Velocity covariance in square meters per square second.
};
/// @brief One inertial state sample with optional position covariance in the same axes.
struct Sample {
    Instant epoch{};        ///< Time in TAI.
    CartesianState state{}; ///< Mean position and velocity in meters and meters per second.
    std::optional<Covariance3>
        position_m2;   ///< Position covariance in square meters, when supplied.
    bool gap_before{}; ///< Prohibit interpolation from the previous knot to this sample.
    std::optional<Velocity>
        velocity{}; ///< Present at all four endpoints for full-state integration.
};

/// @brief Time-ordered samples for one object in one inertial frame.
struct Track {
    std::uint64_t object{};          ///< Nonzero object identifier within this study.
    encounter::Frame frame{};        ///< Inertial coordinate convention.
    std::span<const Sample> samples; ///< At least two knots in strictly increasing TAI order.
};

/// @brief Weighted five-point orbital interpolation with optional time screening.
struct Orbital {
    double mu_m3_s2{3.986004418e14}; ///< Central gravitational parameter in SI.
    double tail_sigma{12.};  ///< Approximate time-window cutoff, or zero to disable screening.
    unsigned iterations{64}; ///< Maximum linearizations per peak-overlap calculation.
    bool diagnostics{true};  ///< Reevaluate four unblended endpoint combinations per final node.
    rates::Conditioning conditioning{rates::Conditioning::cara}; ///< Orbital covariance policy.
};

/// @brief Covariance interpolation used when estimating the time interval of interest.
struct Search {
    std::size_t lagrange{}; ///< Five-point covariance interpolations with zero velocity-block sum.
    std::size_t transported{}; ///< Stencils with two transported covariance brackets.
    std::size_t exact{};       ///< Requests matching original source epochs.
};
/// @brief Sensitivity to choosing individual interpolants instead of the blended estimate.
struct Interpolation {
    double minimum_nc{};  ///< Integral of the smallest sampled rate at each time.
    double maximum_nc{};  ///< Integral of the largest sampled rate at each time.
    double uncertainty{}; ///< Root sum of squared weighted sample deviations on this mesh.
};
/// @brief Assumption about the evolution of sampled state errors.
enum class Transport {
    sampled,      ///< Full state with cubic position covariance and matched derivatives.
    ballistic,    ///< Full state with constant random velocity and verified far-knot closure.
    position_only ///< Position covariance only, linear in time with deterministic conditional flow.
};
/// @brief Time coverage and per-interval work controls.
struct Options {
    std::chrono::nanoseconds max_spacing{}; ///< Maximum allowed source step before clipping.
    std::size_t max_intervals{1024};        ///< Maximum number of merged intervals, including gaps.
    rates::Options integration{};     ///< Angular and temporal controls applied on each interval.
    bool single_entry_per_segment{};  ///< Caller asserts at most one inward crossing per interval.
    bool single_entry_per_passage{};  ///< Assert at most one entry between consecutive rate minima.
    std::optional<Orbital> orbital{}; ///< Require full covariances and use orbital interpolation.
    Transport transport{
        Transport::sampled}; ///< Orbital interpolation requires sampled full states.
    std::size_t max_covariance_splits{
        4095}; ///< Maximum positivity bisections per original bracket per cell.
};

/// @brief Structural faults invalidating the whole comparison.
enum class Error {
    invalid_pair,    ///< Missing object identity or repeated object.
    invalid_frame,   ///< Unknown or mismatched inertial axes.
    invalid_track,   ///< Fewer than two samples or unordered knot times.
    invalid_options, ///< Empty window, invalid radius, spacing or integration settings.
    invalid_utc,     ///< Source epoch cannot be resolved with the supplied leap table.
    invalid_product, ///< External product scope or sample is inconsistent.
    interval_limit,  ///< More merged intervals than the declared limit.
    numerical_range  ///< The accumulated count is unrepresentable.
};

/// @brief Name an ephemeris pc failure for a diagnostic or a saved record.
/// @param error Value to name.
/// @return Stable identifier with static storage, or "unknown" for any other value.
[[nodiscard]] constexpr std::string_view error_name(Error error) noexcept {
    switch (error) {
    case Error::invalid_pair:
        return "invalid_pair";
    case Error::invalid_frame:
        return "invalid_frame";
    case Error::invalid_track:
        return "invalid_track";
    case Error::invalid_options:
        return "invalid_options";
    case Error::invalid_utc:
        return "invalid_utc";
    case Error::invalid_product:
        return "invalid_product";
    case Error::interval_limit:
        return "interval_limit";
    case Error::numerical_range:
        return "numerical_range";
    }
    return "unknown";
}

/// @brief Coverage of one positive-length part of the requested window.
enum class Status {
    missing_both,        ///< Neither ephemeris spans this interval.
    missing_primary,     ///< Primary data lack one or both bracketing samples.
    missing_secondary,   ///< Secondary data lack one or both bracketing samples.
    gap_primary,         ///< Primary explicitly disallows interpolation on the source step.
    gap_secondary,       ///< Secondary explicitly disallows interpolation on the source step.
    spacing_limit,       ///< A source step is too long for interpolation.
    missing_covariance,  ///< At least one endpoint lacks its position covariance.
    invalid_sample,      ///< A supplied endpoint failed state or covariance checks.
    rate_failure,        ///< Numerical integration failed. See the recorded rate fault.
    integrated,          ///< History available and included in covered_nc.
    invalid_interpolant, ///< The joint covariance curve failed the whole-step positivity check.
    unsupported_interpolation, ///< OEM mean interpolation is unsupported by the requested model.
    unsupported_frame,         ///< Original inertial axes require a transformation.
    unresolved_interpolant, ///< Positivity could not be proved within the numerical or work budget.
    inconsistent_transport, ///< A ballistic endpoint disagrees with the supplied covariance.
    missing_velocity_covariance,   ///< A full-state model received a position-only covariance.
    unexpected_velocity_covariance ///< The position-only model received a full covariance.
};

/// @brief Name the coverage of one segment for a diagnostic or report.
/// @param status Disposition of a merged interval.
/// @return Stable identifier with static storage.
[[nodiscard]] constexpr std::string_view status_name(Status status) noexcept {
    constexpr std::array<std::string_view, 17> names{"missing_both",
                                                     "missing_primary",
                                                     "missing_secondary",
                                                     "gap_primary",
                                                     "gap_secondary",
                                                     "spacing_limit",
                                                     "missing_covariance",
                                                     "invalid_sample",
                                                     "rate_failure",
                                                     "integrated",
                                                     "invalid_interpolant",
                                                     "unsupported_interpolation",
                                                     "unsupported_frame",
                                                     "unresolved_interpolant",
                                                     "inconsistent_transport",
                                                     "missing_velocity_covariance",
                                                     "unexpected_velocity_covariance"};
    const auto index = static_cast<std::size_t>(status);
    return index < names.size() ? names[index] : std::string_view{"unknown"};
}

/// @brief One cell on the merged time grid, including any requested uncovered edges.
struct Segment {
    Instant begin{}; ///< Exact TAI start.
    Instant end{};   ///< Exact TAI end.
    bool screened{}; ///< Entire interval outside the selected approximate orbital time support.
    std::optional<Interpolation>
        interpolation{};                   ///< Final-mesh endpoint interpolation diagnostics.
    Status status{};                       ///< Coverage and calculation state.
    std::optional<rates::History> history; ///< Times in seconds relative to this segment's begin.
    std::optional<rates::Error> fault;     ///< Numerical error when rate evaluation failed.
    std::array<trajectory::Status, 2>
        geometry_status{}; ///< Original ledger support, in track order.
    std::array<trajectory::Status, 2>
        covariance_status{};                     ///< Original covariance coverage, before dynamics.
    std::vector<trajectory::Transition> joins{}; ///< One-sided diagnostics at the lower edge.
    std::array<bool, 2> covariance_mismatch{};   ///< Source dimension conflicts, in track order.
    Search search{}; ///< Search evaluations, separate from orbital rate evaluations.
    rates::Remediation remediation{}; ///< Covariance changes and directional limits in this cell.
};

/// @brief Cumulative evidence at one of the final time integration nodes.
struct Cumulative {
    std::size_t segment{};            ///< Source segment in the report.
    std::size_t sample{};             ///< Index in that segment's rate history.
    double nc{};                      ///< Expected entries since the beginning of the window.
    double pc_upper{};                ///< Model upper limit min(1,Nc).
    std::optional<double> pc_lower{}; ///< Largest passage mass under single-entry per passage.
    std::optional<double> pc_independent{}; ///< Union probability if passages are independent.
};
/// @brief One sampled peak between successive minima in the merged rate curve.
struct Passage {
    std::size_t first{}; ///< Left edge in the cumulative curve.
    std::size_t peak{};  ///< First node attaining the maximum rate.
    std::size_t last{};  ///< Right edge in the cumulative curve.
    double nc{};         ///< Expected entries between the bounding minima.
};
/// @brief External Monte Carlo frequency and marginal binomial limits.
struct Comparison {
    double frequency;        ///< Hit count divided by trial count.
    sampling::Limits limits; ///< One-sided Clopper-Pearson limits at the product confidence.
    bfmc::Product external;  ///< External evidence and scope, kept separate from the flux model.
};
/// @brief Complete interval inventory, with whole-window evidence only for full coverage.
struct Report {
    std::uint64_t primary{};         ///< Ordered primary archive ID.
    std::uint64_t secondary{};       ///< Ordered secondary archive ID.
    double radius_m{};               ///< Combined hard-body radius in meters.
    std::vector<Cumulative> curve{}; ///< Merged cumulative curve, absent for incomplete coverage.
    std::vector<Passage> passages{}; ///< Contiguous peak regions across input knots.
    std::optional<double>
        pc_independent{}; ///< Independent-passage union under the passage assertion.
    std::optional<Interpolation> interpolation{}; ///< Mesh-sensitive interpolation diagnostics.
    std::vector<Segment> segments; ///< Ordered, disjoint interiors covering the requested interval.
    std::size_t unavailable{};     ///< Number of segments without successful histories.
    double covered_nc{};           ///< Sum of successful segment counts alone.
    std::optional<rates::Evidence>
        total; ///< Available for complete segments and compatible transitions.
    std::optional<double>
        pc_lower;            ///< Largest segment or passage mass under the selected assumption.
    digest::Hash identity{}; ///< Source ledger identity. Zero for direct sampled tracks.
    Transport transport{};   ///< Selected sampled error model, unused in orbital mode.
    std::vector<trajectory::Transition> transitions{}; ///< Both objects, before any combination.
    std::vector<sequence::Interval> evaluated{}; ///< Actual integral offsets about segment starts.
    std::vector<sequence::Interval> omitted{};   ///< Missing support or discarded orbital tails.
    rates::Quality quality{};         ///< Independent of whether a model estimate is available.
    std::optional<Orbital> orbital{}; ///< Present when orbital covariance transport was requested.
    Search search{};                  ///< Search interpolations over all cells.
    rates::Remediation remediation{}; ///< Aggregated orbital covariance diagnostics.
};

/**
 * @brief Evaluate a sampled pair on the merged, clipped time grid under relative Gaussian
 * transport.
 * @param primary First object's inertial samples.
 * @param secondary Second object's inertial samples.
 * @param window Positive-duration TAI study window.
 * @param radius Combined hard-body radius in meters.
 * @param independent Declare the two objects' errors independent at each time.
 * @param options Source spacing, model assumptions and work limits.
 * @return Ordered report retaining gaps and numerical faults, or a structural fault.
 * @note By default the mean follows Hermite cubics and both tracks need full state
 *       covariances. Orbital mode uses five-knot interpolation for the mean.
 *       Select Transport::position_only only when all used covariances are position marginals.
 *       This assumes linear covariance and deterministic conditional velocity at each position.
 */
[[nodiscard]] std::expected<Report, Error> evaluate(Track primary, Track secondary,
                                                    TcaWindow window, HardBodyRadius radius,
                                                    encounter::Independent independent,
                                                    Options options);

/// @brief Evaluate the entire intersection of the two sampled time domains.
/// @param primary First ordered ephemeris.
/// @param secondary Second ordered ephemeris.
/// @param radius Positive combined hard-body radius in meters.
/// @param independent Explicit independent-error declaration.
/// @param options Integration and model controls.
/// @return Full overlap report or invalid coverage.
[[nodiscard]] std::expected<Report, Error> evaluate(Track primary, Track secondary,
                                                    HardBodyRadius radius,
                                                    encounter::Independent independent,
                                                    Options options);
/// @brief Integrate over the exact same two-track source domain used for geometric contacts.
/// @param ledger Frozen trajectory, including all original state and covariance brackets.
/// @param radius Positive combined hard-body radius.
/// @param independent Explicit independence between the two state distributions.
/// @param options Numerical controls, with spacing equal to the frozen request.
/// @return Ordered coverage, typed failures and any completed entry-count evidence.
[[nodiscard]] std::expected<Report, Error> evaluate(const trajectory::Ledger& ledger,
                                                    HardBodyRadius radius,
                                                    encounter::Independent independent,
                                                    Options options);
/// @brief Check the controls shared by every evaluation before building its inputs.
/// @param radius Combined hard-body radius in meters.
/// @param options Requested physical and numerical controls.
/// @return True for a positive finite radius and a consistent set of options.
[[nodiscard]] bool valid(HardBodyRadius radius, const Options& options) noexcept;

/// @brief Diagnostic comparison of a verified fixed-trial product with a completed report.
/// @note This does not join an event or manifest. Use bfmc::requested and evidence::matches
/// with the independently pinned roster before any assessment.
/// @param report Full interval analysis including the ordered archive IDs.
/// @param product Evidence returned by bfmc::read for the same window and radius.
/// @return Binomial comparison, or a scope or statistical error.
[[nodiscard]] std::expected<Comparison, Error> compare(const Report& report,
                                                       const bfmc::Product& product) noexcept;
} // namespace conjkit::ephemeris_pc
