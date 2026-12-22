/**
 * @file execution.hpp
 * @brief Execute frozen studies in memory or through a transactional sink.
 * @author Watson
 */
#pragma once

#include <conjkit/study/preparation.hpp>
#include <conjkit/study/results.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace conjkit::study {
/// @brief Per-execution work counters. Supplied campaigns never generate a new trajectory.
struct Workspace {
    std::size_t geometry_calls{};    ///< Geometry evaluations.
    std::size_t rate_calls{};        ///< Entry-rate evaluations.
    std::size_t plane_calls{};       ///< Local plane evaluations.
    std::uint64_t trials{};          ///< Completed sampling trials.
    std::size_t specialized_calls{}; ///< Typed adapter calls, including numerical failures.
    std::size_t generated_calls{};   ///< Requested trial generation or attempted sampling stages.
    std::size_t imported_calls{};    ///< Archive reads, separate from simulated trials.
    std::size_t pair_views{};        ///< Temporary per-pair views constructed across both stages.
};
/// @brief Transactional destination accepting one completed row.
/// @details A false result aborts execution. The caller publishes only after successful return.
using ResultSink = std::function<bool(const Row&)>;
/// @brief Execute the immutable preparation, retaining every failed duty.
/// @param prepared Owner of the input records.
/// @param workspace Separate counters per execution.
/// @param sink Optional transaction writer.
/// @return Owned results or an input-independent transaction error.
[[nodiscard]] Result<RunSummary> execute(const PreparedStudy& prepared, Workspace& workspace,
                                         const ResultSink& sink = {});

/// @brief Reconciled counters for one execution, independent of result storage.
struct StreamSummary {
    std::size_t attempts{};   ///< Rows delivered in duty, method and visit order.
    std::size_t expected{};   ///< Required method attempts, including failures.
    std::size_t incomplete{}; ///< Mandatory failures and unresolved geometry or matches.
    /// @return True when every mandatory calculation and coverage check succeeded.
    [[nodiscard]] bool complete() const noexcept { return incomplete == 0; }
};

/// @brief One output transaction. Implementations own their staging area.
class ResultWriter {
  public:
    virtual ~ResultWriter() = default;
    /// @brief Stage one attempt, including unavailable values. Publish only on commit.
    /// @param row Move any data needed after this call into the writer.
    /// @param visit Local geometric support, valid during the call, or null for nonlocal rows.
    /// @return False to stop execution and discard staged output.
    virtual bool stage(Row&& row, const Visit* visit) = 0;
    /// @brief Publish the reconciled inventory once. Partial runs retain their failure counts.
    /// @param summary Counters checked against the prepared inventory.
    /// @param geometry Ordered coverage, empty for sources without trajectories.
    /// @param work Actual execution counters.
    /// @return True only after publication succeeds.
    virtual bool commit(const StreamSummary& summary, std::vector<Geometry>&& geometry,
                        const Workspace& work) = 0;
    /// @brief Discard any staged output after a rejection, failed check or exception.
    virtual void rollback() noexcept = 0;
};

/// @brief Deliver one row at a time, retaining geometry for visit matching and reconciliation.
/// @param prepared Immutable sources and inventory.
/// @param workspace Work counters reset on entry.
/// @param writer Single-use transaction. Exceptions propagate after rollback.
/// @return Committed counters, a transaction rejection or an inventory error.
[[nodiscard]] Result<StreamSummary> execute_streaming(const PreparedStudy& prepared,
                                                      Workspace& workspace, ResultWriter& writer);
} // namespace conjkit::study
