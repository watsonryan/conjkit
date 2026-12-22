/**
 * @file campaign.hpp
 * @brief Owned products, scenario lineage and supplied trajectory controls.
 * @author Watson
 */
#pragma once

#include <conjkit/digest.hpp>
#include <conjkit/io/trajectory.hpp>
#include <conjkit/schedule.hpp>
#include <conjkit/study/errors.hpp>
#include <conjkit/trajectory.hpp>

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace conjkit::study {
/// @brief Study role of an immutable supplied product set.
enum class Role {
    nominal,        ///< Unmodified prediction.
    candidate,      ///< Proposed replacement already propagated.
    dispersion,     ///< Unweighted stress case.
    reconstruction, ///< Measured replacement after execution.
};
/// @brief Explicit dependence choice, with no independence default.
enum class Dependence {
    unknown,     ///< No statistical assumption provided.
    independent, ///< Explicitly independent object errors.
    correlated,  ///< Known cross-object dependence.
};
/// @brief Archive identity and uncertainty ownership shared by both trajectory formats.
struct ProductMetadata {
    std::uint64_t id{};       ///< Nonzero object key.
    std::uint64_t revision{}; ///< Positive source revision.
    Instant created{};        ///< Time the producer created this revision.
    Instant received{};       ///< Trusted receipt time, inclusive at the cutoff.
    Instant expires{};        ///< First instant this product is no longer valid.
    bool trusted{};           ///< Receipt belongs to the study archive.
    std::optional<schedule::ErrorBounds> error{};   ///< No bound means no certified geometry.
    digest::Hash source{};                          ///< Source bytes or synthetic fixture identity.
    std::vector<trajectory::Boundary> boundaries{}; ///< Original one-sided limits.
    std::string conditioning{};              ///< Orbit determination and conditioning record.
    std::vector<std::string> marginalized{}; ///< Error sources integrated into the covariance.
    std::vector<std::string> perturbed{};    ///< Error sources sampled in this trajectory.
    bool canceled{};                         ///< Unavailable at this cutoff.
};

/// @brief One supplied Cartesian trajectory with its archive metadata.
/// @details Creation checks identity and provenance, and nothing can change the metadata
/// afterward. Preparation rechecks it against the campaign cutoff, UTC schedule and other
/// products.
class Product final {
  public:
    /// @brief Exactly one owned UTC or TAI trajectory.
    using Input = std::variant<io::Oem, trajectory::NativeProduct>;

    /// @brief Bind a UTC trajectory to its archive record.
    /// @param metadata Receipt, revision, source digest and uncertainty owners.
    /// @param oem Decoded OEM with original bytes when available.
    /// @return Owned product, or the first field that fails validation.
    [[nodiscard]] static Checked<Product> from_oem(ProductMetadata metadata, io::Oem oem);

    /// @brief Bind an SI trajectory with TAI epochs to its archive record.
    /// @param metadata Receipt, revision, source digest and uncertainty owners.
    /// @param native Supplied states and covariances.
    /// @return Owned product, or the first field that fails validation.
    [[nodiscard]] static Checked<Product> from_native(ProductMetadata metadata,
                                                      trajectory::NativeProduct native);

    /// @brief Bind the same trajectory to an edited archive record through the same checks.
    /// @param metadata Complete replacement record, usually a copy of metadata() with a change.
    /// @return A new product, or the first field of the edited record that fails validation.
    [[nodiscard]] Checked<Product> rebind(ProductMetadata metadata) const;

    /// @return The archive record that the factory checked.
    [[nodiscard]] const ProductMetadata& metadata() const noexcept { return metadata_; }
    /// @return The checked archive record, for reading one field as `product->id`.
    [[nodiscard]] const ProductMetadata* operator->() const noexcept { return &metadata_; }
    /// @return Original trajectory in its supplied representation.
    [[nodiscard]] const Input& input() const noexcept { return input_; }
    /// @return Object identifier of the selected source.
    [[nodiscard]] const std::string& object_id() const noexcept {
        return std::visit([](const auto& p) -> const std::string& { return p.object_id; }, input_);
    }

  private:
    /// @brief Retain a single source for validation by the named factories.
    /// @param metadata Supplied archive record.
    /// @param input Owned trajectory.
    Product(ProductMetadata metadata, Input input)
        : metadata_(std::move(metadata)), input_(std::move(input)) {}
    ProductMetadata metadata_; ///< Checked archive record. Read through metadata().
    Input input_;              ///< Supplied trajectory, independent of caller storage.
};
/// @brief Distinguish frozen historical studies from planning and measured execution.
enum class Workflow {
    pre_execution,     ///< Proposals and unweighted dispersions only.
    post_execution,    ///< Require evidence for every supplied flown trajectory.
    historical_replay, ///< Only what was known at the recorded cutoff.
};
/// @brief Independent measurement of one command already represented in a reconstructed arc.
struct Execution {
    std::uint64_t object{};     ///< Protected or other spacecraft actually maneuvered.
    std::uint64_t command{};    ///< Nonzero executed command identifier.
    Instant epoch{};            ///< Measured execution time.
    Instant created{};          ///< Time the measurement was produced.
    Instant received{};         ///< Receipt no later than receipt of the reconstructed arc.
    Instant expires{};          ///< First instant the measurement is no longer valid.
    digest::Hash plan{};        ///< Exact proposed maneuver record.
    digest::Hash measurement{}; ///< Independently archived execution measurement.
    bool trusted{};             ///< Archive attests the measurement.
};
/// @brief A sparse replacement of one or more already propagated products.
struct Scenario {
    std::string id{};                     ///< Unique immutable name.
    Role role{};                          ///< Role within the comparison.
    std::string parent{};                 ///< Empty only for the baseline.
    std::vector<Product> overlay{};       ///< Complete replacement arcs by object.
    digest::Hash maneuver_history{};      ///< Modeled history or measurement identity.
    std::optional<Execution> execution{}; ///< Required only for reconstructed products.
};
/// @brief Independently expected object identity in an execution roster.
struct ProductRef {
    std::uint64_t id{};       ///< Catalog object key.
    std::uint64_t revision{}; ///< Required product revision.
    digest::Hash source{};    ///< Expected hash of the supplied product.
};
/// @brief One independently specified outcome, including inherited changes.
struct ExecutionCase {
    std::string id{};                   ///< Required scenario.
    Role role{};                        ///< Nominal, candidate, dispersion or reconstruction.
    std::string parent{};               ///< Required parent identity.
    digest::Hash maneuver_history{};    ///< Expected history for this outcome.
    std::vector<ProductRef> products{}; ///< Full baseline or all effective replacements.
};
/// @brief Required scenarios and products specified independently of the available arcs.
/// @details Enumerate every allowed outcome explicitly. No combination is inferred.
struct ExecutionRoster {
    std::uint64_t protected_id{};       ///< Catalog role under review.
    Instant cutoff{};                   ///< Trusted availability epoch.
    Instant begin{};                    ///< Start of the required prediction window.
    Instant end{};                      ///< End of the required prediction window.
    std::vector<ExecutionCase> cases{}; ///< Nominal and every required alternative.
};
/// @brief Comparison of already realized trajectories over one requested time window.
struct Campaign {
    std::vector<Product> catalog{};            ///< Unique baseline objects.
    std::vector<Scenario> scenarios{};         ///< Nominal plus supplied alternatives.
    std::uint64_t protected_id{};              ///< Retained role even for secondary changes.
    Instant cutoff{};                          ///< Information available at this TAI instant.
    trajectory::Request window{};              ///< Original support, model and spacing contract.
    std::vector<io::Offset> offsets{};         ///< Pinned UTC conversions, required for OEMs only.
    std::chrono::year_month_day offsets_end{}; ///< Exclusive coverage limit.
    double radius_m{};                         ///< Combined hard-body radius in meters.
    double screen_m{};                         ///< Screening sphere radius in meters.
    screen::RefinementOptions refinement{};    ///< Explicit geometric work limits.
    Dependence dependence{};                   ///< Required input to statistical calculations.
    std::size_t max_pairs{100000};             ///< Maximum prepared scenario-pair duties.
    std::optional<ExecutionRoster>
        required_executions{};                  ///< Absent for comparison of supplied cases alone.
    Workflow workflow{Workflow::pre_execution}; ///< Historical, proposed or measured workflow.
};
} // namespace conjkit::study
