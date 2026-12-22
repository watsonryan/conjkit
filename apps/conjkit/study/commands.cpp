/**
 * @file commands.cpp
 * @brief Validate, run, compare, reassess and verify studies and list method contracts.
 * @author Watson
 */
#include "study/commands.hpp"
#include "study/reports.hpp"
#include "publication.hpp"
#include <iostream>

namespace conjkit::case_io {
using namespace json;
namespace st = study;

Exit study_command(std::span<const std::string> args) {
    const auto size = args.size();
    if (size == 2 && args[0] == "methods" && (args[1] == "--help" || args[1] == "--markdown")) {
        std::cout << reports::method_help(args[1] == "--markdown");
        return Exit::success;
    }
    if (size == 2 && args[0] == "methods" && args[1] == "--json") {
        std::cout << reports::capabilities() << '\n';
        return Exit::success;
    }
    if ((size == 3 && args[0] == "validate" && args[2] == "--json") ||
        ((size == 4 || (size == 5 && args[4] == "--stream")) && args[0] == "run" &&
         args[2] == "--out")) {
        auto c = read(args[1]);
        if (!c) throw c.error();
        auto p = st::prepare(std::move(c->spec));
        if (!p) {
            const auto& issue = p.error();
            std::string message{st::error_name(issue.reason)};
            message += " input=" + std::string(issue.input);
            if (issue.object) message += " object=" + std::to_string(*issue.object);
            if (issue.epoch) message += " tai_ns=" + std::to_string(issue.epoch->tai_ns);
            fail(issue == st::Error::unavailable_revision ? Exit::input : Exit::usage, message);
        }
        if (args[0] == "validate") {
            std::cout << obj(manifest(*c, *p)) << '\n';
            return Exit::success;
        }
        const auto receipt = run(*c, *p, args[3], size == 5);
        std::cout << obj({{"complete", flag(receipt.work.complete())},
                          {"scientific_sha256", q(receipt.scientific)},
                          {"rows", std::to_string(receipt.work.attempts)}})
                  << '\n';
        return receipt.work.complete() ? Exit::success : Exit::incomplete;
    }
    if (size == 5 && args[0] == "verify" && args[2] == "--reference" && args[4] == "--json") {
        auto run = load(args[1]);
        const auto result = reports::verify(run, parse(bytes(args[3])));
        std::cout << result.json << '\n';
        if (!result.values_passed) return Exit::disagreement;
        return result.coverage_complete ? Exit::success : Exit::incomplete;
    }
    if (size == 4 && args[0] == "compare" && args[3] == "--json") {
        std::cout << reports::compare(load(args[1]), load(args[2])) << '\n';
        return Exit::success;
    }
    if (size == 8 && args[0] == "assess" && args[2] == "--policy" && args[4] == "--as-of" &&
        args[6] == "--out") {
        reassess(load(args[1]), args[3], args[5], args[7]);
        return Exit::success;
    }
    fail(Exit::usage, "invalid arguments, use conjkit --help");
}
} // namespace conjkit::case_io
