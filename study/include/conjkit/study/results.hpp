/**
 * @file results.hpp
 * @brief Visit support, coverage and typed native method attempts.
 * @author Watson
 */
#pragma once

#include <conjkit/adapters.hpp>
#include <conjkit/ephemeris_pc.hpp>
#include <conjkit/study/errors.hpp>
#include <conjkit/study/measurement.hpp>
#include <conjkit/study/preparation.hpp>

#include <cstddef>
#include <memory>
#include <optional>
#include <variant>
#include <vector>

namespace conjkit::study {
/// @brief A closed interval of guaranteed interior contact in integer TAI nanoseconds.
struct VisitSupport {
    Instant begin{}; ///< First definite instant after inward rounding.
    Instant end{};   ///< Final definite instant after inward rounding.
};
/// @brief Per-visit evidence, including a possible failure to isolate a unique minimum.
struct Visit {
    Instant begin{};                      ///< Lower TAI bound on entry, rounded outward.
    Instant end{};                        ///< Upper TAI bound on exit, rounded outward.
    bool confirmed{};                     ///< Definite geometric witness exists.
    std::optional<TcaWindow> minimum{};   ///< Unique nominal minimum when established.
    std::optional<VisitSupport> inside{}; ///< Proved contact for unambiguous time matching.
};
/// @brief Geometric coverage independent of the stochastic calculations.
struct Geometry {
    std::size_t duty{};          ///< Index in the frozen inventory.
    Status status{};             ///< Completeness of this pair's geometry.
    std::vector<Visit> visits{}; ///< All retained visits in chronological order.
    std::size_t removed{};       ///< Parent visits with no match in this scenario.
    std::size_t introduced{};    ///< Visits in this scenario with no parent match.
    bool associated{};           ///< False for ambiguous or missing parent coverage.
};
/// @brief Derive a one-to-one visit comparison from two ordered same-pair ledgers.
/// @param[in,out] next Candidate geometry. Existing association counts are reset.
/// @param parent Parent geometry over the same interval. Ambiguous matches retain a hold.
void associate(Geometry& next, const Geometry& parent);
/// @brief A typed calculation attempt, including an unavailable or failed one.
struct Row {
    std::size_t duty{};                     ///< Index of the pair in the prepared inventory.
    std::size_t ordinal{};                  ///< Index of the method in request order.
    std::optional<std::size_t> visit{};     ///< Local visit index, absent for an entire window.
    std::size_t intervals{};                ///< Number of source intervals in the rate report.
    std::size_t missing{};                  ///< Source intervals without a usable result.
    std::optional<methods::Record> plane{}; ///< Full native estimate and any sampling evidence.
    std::optional<ephemeris_pc::Report> history{}; ///< Original segment diagnostics and support.
    std::shared_ptr<const adapters::Outcome> specialized{}; ///< Lossless non-plane result.
    /// @return Computed for a measurement or successful native result, else the failure.
    [[nodiscard]] Status status() const noexcept;
    /// @return Meaning of a measurement or the requested quantity for an unavailable attempt.
    [[nodiscard]] Quantity quantity() const noexcept;
    /// @return Typed scalar for a successful finite calculation, absent for other outcomes.
    [[nodiscard]] std::optional<Measurement> measurement() const noexcept;
    /// @return A scoped diagnostic only for an available circular probability estimate.
    [[nodiscard]] std::optional<DiskPoint> disk_point() const noexcept;

  private:
    /// @brief A failure, an unavailable request or a method with a native outcome only.
    struct NonScalar {
        Status status;     ///< Attempt disposition.
        Quantity quantity; ///< Requested quantity or native result.
    };
    std::variant<NonScalar, Measurement> result_{
        NonScalar{Status::calculation_failure, Quantity::unavailable}}; ///< Single row outcome.
    std::weak_ptr<const Method> request_; ///< Frozen method and preparation, without owning inputs.
    std::size_t attempt_{};               ///< Immutable position in the original output sequence.
    std::size_t plane_kind_{std::variant_npos}; ///< Native estimate or failure alternative.
    bool had_history_{}; ///< A rate report was delivered, even on a partial calculation.
    std::shared_ptr<const adapters::Outcome> native_; ///< Original immutable adapter result.
    friend struct RunSummary;
    digest::Hash scope_{}; ///< Comparison identity for a computed plane point.
    std::optional<methods::Method> disk_method_{}; ///< Original circular method before any edits.
    friend struct Executor;
};
/// @brief Owned native results. No operational disposition is inferred from point estimates.
struct RunSummary {
    std::vector<Geometry> geometry{}; ///< Exactly one per campaign duty.
    std::vector<Row> rows{};          ///< Ordered attempts.
    std::size_t expected{};           ///< Number of required method attempts.
    std::size_t incomplete{};         ///< Mandatory failures and unresolved geometry or matches.
    /// @brief Check ordered output keys and counters against the separately frozen obligations.
    /// @details This checks inventory integrity. It does not repeat geometry or numerical work.
    /// @param prepared Original preparation or a copy sharing its frozen inputs.
    /// Separately prepared studies have distinct identities, even for identical inputs.
    /// @return True for a consistent inventory, including a faithfully recorded partial result.
    [[nodiscard]] bool reconciles(const PreparedStudy& prepared) const noexcept;
    /// @return True only when all required methods and coverage succeeded.
    [[nodiscard]] bool complete() const noexcept { return incomplete == 0; }

  private:
    std::weak_ptr<const StudySpec> origin_; ///< Also binds inventories with zero attempts.
    std::size_t attempts_{}; ///< Includes optional attempts, independent of editable visits.
    friend struct Executor;
};
} // namespace conjkit::study
