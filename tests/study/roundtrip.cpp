/**
 * @file roundtrip.cpp
 * @brief Emit exact native observation bits independently of the saved-run JSON writer.
 * @author Watson
 */
#include <conjkit/case_io.hpp>
#include <bit>
#include <cstdint>
#include <iostream>

namespace {
/// @brief Destroy the parser, input buffers and case immediately after preparation.
/// @param source Path of one generated fixture.
/// @return Prepared native state for repeated execution.
conjkit::study::Checked<conjkit::study::PreparedStudy> prepare_fixture(const char* source) {
    auto loaded = conjkit::case_io::read(source);
    if (!loaded)
        return std::unexpected(
            conjkit::study::PreparationIssue{conjkit::study::Error::invalid_input, "case"});
    return conjkit::study::prepare(std::move(loaded->spec));
}
/// @brief Preserve all 64 bits of a number, including the sign of zero.
/// @param value Optional direct estimator result.
/// @return Decimal encoding of the IEEE bit pattern or an absent token.
std::string bits(std::optional<double> value) {
    return value ? std::to_string(std::bit_cast<std::uint64_t>(*value)) : "-";
}
} // namespace

/// @brief Write independent tabular measurements for comparison by the Python test.
/// @param argc Expected to be two.
/// @param argv Program and path to a fixture.
/// @return Zero only for a complete observation stream, including partial study results.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const auto frozen = prepare_fixture(argv[1]);
    if (!frozen) return 3;
    conjkit::study::Workspace workspace;
    auto run = conjkit::study::execute(*frozen, workspace);
    if (!run) return 4;
    const auto duties = frozen->duties();
    std::cout << "work " << run->expected << ' ' << run->incomplete << ' ' << workspace.trials
              << '\n';
    for (const auto& r : run->rows) {
        const auto& method =
            *conjkit::methods::describe(frozen->spec().methods.at(r.ordinal).request.method);
        std::cout << "attempt ";
        if (duties.empty())
            std::cout << "- - - ";
        else {
            const auto& duty = duties[r.duty];
            std::cout << duty.scenario << ' ' << duty.primary << ' ' << duty.secondary << ' ';
        }
        const auto scalar = r.measurement();
        std::cout << r.ordinal << ' ' << (r.visit ? std::to_string(*r.visit) : "-") << ' '
                  << method.name << ' ' << method.revision << ' '
                  << static_cast<unsigned>(r.quantity()) << ' ' << static_cast<unsigned>(r.status())
                  << ' ' << r.intervals << ' ' << r.missing << ' '
                  << (scalar ? std::visit([](auto x) { return bits(x.value); }, *scalar) : "-")
                  << '\n';
        if (r.history)
            for (const auto& cell : r.history->segments) {
                std::cout << "cell " << cell.begin.tai_ns << ' ' << cell.end.tai_ns << ' '
                          << static_cast<unsigned>(cell.status) << ' '
                          << bits(cell.history ? std::optional<double>{cell.history->evidence.nc}
                                               : std::nullopt)
                          << '\n';
            }
    }
    for (const auto& g : run->geometry) {
        std::cout << "pair " << g.duty << ' ' << g.removed << ' ' << g.introduced << ' '
                  << g.associated << '\n';
        for (const auto& visit : g.visits) {
            if (!visit.minimum) return 5;
            std::cout << "visit " << visit.begin.tai_ns << ' ' << visit.end.tai_ns << ' '
                      << visit.confirmed << ' ' << visit.minimum->earliest().tai_ns << ' '
                      << visit.minimum->latest().tai_ns << '\n';
        }
    }
    return std::cout ? 0 : 6;
}
