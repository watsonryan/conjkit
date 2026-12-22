/**
 * @file yaml_fields.hpp
 * @brief Parse strict YAML mappings shared by study and two-object input files.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include "remedy.hpp"

#include <yaml-cpp/eventhandler.h>
#include <yaml-cpp/parser.h>
#include <yaml-cpp/exceptions.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <set>
#include <sstream>

namespace conjkit::case_io::yaml {
using Text = std::string_view;      ///< Non-owning field slice.
using Path = std::filesystem::path; ///< Host case or input path.
using Mark = YAML::Mark;            ///< YAML document location.

/// @brief Keep the source path, line and column through all semantic checks.
/// @param path Document and logical field.
/// @param mark Parser location.
/// @param why Machine-readable reason and optional detail.
/// @param code Command exit class.
/// @throws Diagnostic The first input fault.
[[noreturn]] inline void error(const std::string& path, Mark mark, Text why,
                               Exit code = Exit::usage) {
    throw Diagnostic{code,
                     path + ":" + std::to_string(mark.line + 1) + ":" +
                         std::to_string(mark.column + 1) + " " + std::string(why),
                     remedy_of(why)};
}

/// @brief Recognize an unquoted decimal token without converting it or rejecting IDs like E1.
/// @param magnitude Scalar with at most one leading sign removed.
/// @return True for a complete decimal literal, including a fractional or exponential form.
inline bool decimal(Text magnitude) {
    auto digits = [&] {
        const auto n = magnitude.find_first_not_of("0123456789");
        const bool any = n != 0 && !magnitude.empty();
        magnitude.remove_prefix(std::min(n, magnitude.size()));
        return any;
    };
    bool mantissa = digits();
    if (magnitude.starts_with('.')) {
        magnitude.remove_prefix(1);
        mantissa = digits() || mantissa;
    }
    if (!mantissa) return false;
    if (magnitude.starts_with('e') || magnitude.starts_with('E')) {
        magnitude.remove_prefix(1);
        if (magnitude.starts_with('+') || magnitude.starts_with('-')) magnitude.remove_prefix(1);
        if (!digits()) return false;
    }
    return magnitude.empty();
}

/// @brief Typed parser node. Keep quoted scalars distinct from plain numerals and booleans.
struct Field {
    /// @brief Supported input forms.
    enum class Form {
        plain,  ///< Plain scalar.
        quoted, ///< Explicit string.
        object, ///< Mapping.
        array   ///< Ordered list.
    };
    Form type{};         ///< Original scalar style or collection.
    Mark mark{};         ///< Position of the field.
    std::string path{};  ///< Original path and logical index.
    std::string value{}; ///< Exact decoded scalar.
    std::map<std::string, std::size_t, std::less<>> keys{}; ///< Unique properties.
    std::vector<Field> items{};                             ///< Children in input order.

    /// @brief Fail at the current value.
    /// @param why Stable reason identifier.
    /// @param code Invalid request or missing authentication.
    [[noreturn]] void fail(Text why, Exit code = Exit::usage) const {
        error(path, mark, why, code);
    }
    /// @brief Resolve a required child without inserting missing fields.
    /// @param key Field name.
    /// @return Owned child.
    const Field& operator[](Text key) const {
        const auto it = keys.find(key);
        if (it == keys.end()) error(path + "." + std::string(key), mark, "missing_field");
        return items[it->second];
    }
    /// @brief Require a closed mapping.
    /// @param names Exact allowlist, including optional fields.
    void object(std::initializer_list<Text> names) const {
        if (type != Form::object) fail("expected_mapping");
        for (const auto& [name, i] : keys)
            if (std::ranges::find(names, name) == names.end()) items[i].fail("unknown_field");
    }
    /// @brief Access a typed list with optional exact dimension.
    /// @param size Allowed length or zero for variable size.
    /// @return Elements in declaration order.
    const std::vector<Field>& list(std::size_t size = 0) const {
        if (type != Form::array || (size && items.size() != size)) fail("invalid_dimension");
        return items;
    }
    /// @return Original string without implicit scalar conversions.
    const std::string& text() const {
        if ((type != Form::plain && type != Form::quoted) ||
            value.find_first_not_of(" \r\n\t") == Text::npos ||
            value.find('\0') != std::string::npos)
            fail("expected_string");
        if (type == Form::plain) {
            const auto magnitude =
                Text{value}.substr(value.starts_with('-') || value.starts_with('+'));
            if (value == "true" || value == "True" || value == "TRUE" || value == "false" ||
                value == "False" || value == "FALSE" || magnitude == ".inf" ||
                magnitude == ".Inf" || magnitude == ".INF" || magnitude == ".nan" ||
                magnitude == ".NaN" || magnitude == ".NAN" ||
                (magnitude.starts_with("0x") && magnitude.size() > 2 &&
                 magnitude.find_first_not_of("0123456789abcdefABCDEF", 2) == Text::npos) ||
                (magnitude.starts_with("0o") && magnitude.size() > 2 &&
                 magnitude.find_first_not_of("01234567", 2) == Text::npos) ||
                decimal(magnitude))
                fail("expected_string");
        }
        return value;
    }
    /// @brief Check an exact enum or schema tag.
    /// @param expected Required literal.
    void require(Text expected) const {
        if (text() != expected) fail("unsupported_value");
    }
    /// @return Explicit lowercase, unquoted boolean.
    bool flag() const {
        if (type != Form::plain || (value != "true" && value != "false")) fail("expected_boolean");
        return value == "true";
    }
    /// @brief Parse a decimal integer without signs, bases, separators or wraparound.
    /// @param low Inclusive lower bound.
    /// @param high Inclusive upper bound.
    /// @return Exact unsigned value.
    std::uint64_t integer(std::uint64_t low = 1, std::uint64_t high = UINT64_MAX) const {
        std::uint64_t n{};
        const auto end = value.data() + value.size();
        const auto [last, ec] = std::from_chars(value.data(), end, n);
        if (type != Form::plain || ec != std::errc{} || last != end || n < low || n > high ||
            (value.size() > 1 && value.front() == '0'))
            fail("invalid_integer");
        return n;
    }
    /// @brief Convert finite decimal input under a fixed locale.
    /// @param positive Require a strictly positive value.
    /// @return SI scalar or dimensionless option.
    double real(bool positive = false) const {
        if (type != Form::plain || value.empty() || value.size() > 128 ||
            value.find_first_not_of("0123456789eE+-.") != std::string::npos)
            fail("invalid_number");
        auto digits = Text{value}.substr(0, value.find_first_of("eE"));
        if (digits.starts_with('-')) digits.remove_prefix(1);
        if (digits.empty() || digits.starts_with('+') || digits.starts_with('.') ||
            digits.ends_with('.') ||
            (digits.size() > 1 && digits.front() == '0' && digits[1] != '.'))
            fail("invalid_number");
        std::istringstream in(value);
        in.imbue(std::locale::classic());
        double x{};
        if (!(in >> x) || !in.eof() || !std::isfinite(x) || (positive && x <= 0.) ||
            (x == 0. && digits.find_first_of("123456789") != Text::npos))
            fail("invalid_number");
        return x;
    }
};

/// @brief Consume parser events directly so duplicate keys and aliases cannot be resolved away.
struct Document final : YAML::EventHandler {
    std::string file;                     ///< Display name for diagnostics.
    Field root{};                         ///< Single root.
    std::vector<Field*> stack{};          ///< Only open collections.
    std::optional<std::string> pending{}; ///< Name of the next mapping value.
    /// @brief Parse exactly one document.
    /// @param name File path for diagnostics.
    /// @param raw Frozen bytes.
    Document(std::string name, const std::string& raw) : file(std::move(name)) {
        try {
            std::istringstream stream(raw);
            YAML::Parser parser(stream);
            if (!parser.HandleNextDocument(*this)) error(file, {}, "empty_document");
            if (parser.HandleNextDocument(*this)) error(file, {}, "multiple_documents");
        } catch (const YAML::Exception& e) {
            error(file, e.mark, "yaml_syntax " + e.msg);
        }
    }
    /// @brief Insert one field, preserving its logical source path.
    /// @param mark Location of the node.
    /// @param tag Non-specific YAML tag.
    /// @param type Input form.
    /// @return Mutable entry under construction.
    Field& add(Mark mark, Text tag, Field::Form type) {
        if (tag != "?" && tag != "!") error(file, mark, "unsupported_tag");
        if (stack.size() > 64) error(file, mark, "excessive_depth");
        Field* entry = &root;
        std::string path = file;
        if (!stack.empty()) {
            auto& parent = *stack.back();
            path = parent.path;
            if (parent.type == Field::Form::object) {
                if (!pending) error(path, mark, "invalid_mapping_key");
                path += "." + *pending;
                parent.keys.emplace(*pending, parent.items.size());
                pending.reset();
            } else
                path += "[" + std::to_string(parent.items.size()) + "]";
            entry = &parent.items.emplace_back();
        }
        entry->path = std::move(path);
        entry->mark = mark;
        entry->type = type;
        return *entry;
    }
    /// @brief Reject multiple documents before appending any later nodes.
    /// @param m Original document position.
    void OnDocumentStart(const Mark& m) override {
        if (!root.path.empty()) error(file, m, "multiple_documents");
    }
    /// @brief yaml-cpp has already balanced the document.
    void OnDocumentEnd() override {}
    /// @brief Missing data uses an omitted optional property.
    /// @param m Original document position.
    void OnNull(const Mark& m, YAML::anchor_t) override { error(file, m, "unexpected_null"); }
    /// @brief Forbid indirection in an authenticated case.
    /// @param m Original document position.
    void OnAlias(const Mark& m, YAML::anchor_t) override { error(file, m, "unsupported_alias"); }
    /// @brief Reject anchor declaration even when it is never used.
    /// @param m Original document position.
    void OnAnchor(const Mark& m, const std::string&) override {
        error(file, m, "unsupported_anchor");
    }
    /// @brief Check each key before accepting a mapped value.
    /// @param m Original document position.
    /// @param tag Node type marker.
    /// @param value Decoded key or value.
    void OnScalar(const Mark& m, const std::string& tag, YAML::anchor_t,
                  const std::string& value) override {
        if (!stack.empty() && stack.back()->type == Field::Form::object && !pending) {
            const auto& parent = *stack.back();
            if (value.empty() || value == "<<" || (tag != "?" && tag != "!"))
                error(parent.path, m, "invalid_mapping_key");
            if (parent.keys.contains(value)) error(parent.path + "." + value, m, "duplicate_key");
            pending = value;
        } else
            add(m, tag, tag == "!" ? Field::Form::quoted : Field::Form::plain).value = value;
    }
    /// @brief Begin an ordered list.
    /// @param m Original document position.
    /// @param tag Node type marker.
    void OnSequenceStart(const Mark& m, const std::string& tag, YAML::anchor_t,
                         YAML::EmitterStyle::value) override {
        stack.push_back(&add(m, tag, Field::Form::array));
    }
    /// @brief Finish the current list.
    void OnSequenceEnd() override { stack.pop_back(); }
    /// @brief Begin a unique-key object.
    /// @param m Original document position.
    /// @param tag Node type marker.
    void OnMapStart(const Mark& m, const std::string& tag, YAML::anchor_t,
                    YAML::EmitterStyle::value) override {
        stack.push_back(&add(m, tag, Field::Form::object));
    }
    /// @brief Finish the current object.
    void OnMapEnd() override { stack.pop_back(); }
};

} // namespace conjkit::case_io::yaml
