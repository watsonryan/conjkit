/**
 * @file preparation.hpp
 * @brief Frozen inputs and ordered pair obligations.
 * @author Watson
 */
#pragma once

#include <conjkit/study/errors.hpp>
#include <conjkit/study/specification.hpp>

#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <utility>

namespace conjkit::study {
/// @brief One frozen per-scenario, ordered object-pair obligation.
struct Duty {
    std::string scenario{};             ///< Scenario identifier.
    std::string parent{};               ///< Parent identifier, empty for the baseline.
    std::string primary{};              ///< Primary object name.
    std::string secondary{};            ///< Secondary object name.
    std::uint64_t primary_revision{};   ///< Primary product revision.
    std::uint64_t secondary_revision{}; ///< Secondary product revision.
    digest::Hash identity{};            ///< Frozen pair source identity.
    Instant begin{};                    ///< Start of requested coverage in TAI.
    Instant end{};                      ///< End of requested coverage in TAI, including gaps.
};
/// @brief An immutable owning preparation safe to execute after parser destruction.
class PreparedStudy {
  public:
    /// @return Immutable, resolved inputs.
    [[nodiscard]] const StudySpec& spec() const noexcept;
    /// @return Predeclared work independent of estimator outcomes.
    [[nodiscard]] std::span<const Duty> duties() const noexcept;

  private:
    struct Data;
    std::shared_ptr<const Data> data_; ///< Shared frozen products and normalized pair views.
    /// @brief Retain immutable preparation data.
    /// @param data Owning normalized inventory.
    explicit PreparedStudy(std::shared_ptr<const Data> data) : data_(std::move(data)) {}
    friend Checked<PreparedStudy> prepare(StudySpec);
    friend struct Executor;
};
/// @brief Resolve inputs without dispatching estimators or generating trajectories.
/// @param spec Owning study specification.
/// @return Immutable preparation, or the first input that fails validation.
[[nodiscard]] Checked<PreparedStudy> prepare(StudySpec spec);
} // namespace conjkit::study
