/**
 * @file json.hpp
 * @brief Strict JSON values and checked access for offline study artifacts.
 * @author Watson
 */
#pragma once
#include <conjkit/case_io.hpp>
#include <rapidjson/document.h>
#include <rapidjson/writer.h>
#include <rapidjson/stringbuffer.h>
#include <charconv>
#include <cmath>
#include <fstream>
#include <set>
#include <stdexcept>

/// @brief Private JSON utilities for host I/O only.
namespace conjkit::case_io::json {
using namespace std::string_literals;
/// @brief Borrowed JSON node.
using Value = rapidjson::Value;
/// @brief Owning parsed payload.
using Document = rapidjson::Document;
/// @brief Host filesystem path.
using Path = std::filesystem::path;
/// @brief Sorted keys and serialized JSON values.
using Object = std::map<std::string, std::string>;
/// @brief Ordered serialized JSON elements.
using List = std::vector<std::string>;

/// @brief Stop a command with a typed process boundary diagnostic.
/// @param code Exit status of the process.
/// @param text Diagnostic including the affected field or path.
/// @param remedy What to check, when it is more specific than the exit status.
[[noreturn]] inline void fail(Exit code, std::string text, Remedy remedy = Remedy::unspecified) {
    throw Diagnostic{code, std::move(text), remedy};
}

/// @brief Read one complete local file without following paths from untrusted checksums.
/// @param path Explicit file name.
/// @return Original bytes, including trailing whitespace.
inline std::string bytes(const Path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in || !std::filesystem::is_regular_file(path))
        fail(Exit::input, "unavailable input " + path.string(), Remedy::input);
    std::string data{std::istreambuf_iterator<char>(in), {}};
    if (in.bad()) fail(Exit::input, "read failed " + path.string());
    return data;
}

/// @brief Reject duplicate member names at every level.
/// @param value Parsed JSON subtree.
/// @param depth Number of nested containers in the document.
inline void unique(const Value& value, unsigned depth = 0) {
    if (depth > 64) fail(Exit::input, "excessive JSON nesting");
    if (value.IsArray())
        for (const auto& v : value.GetArray())
            unique(v, depth + 1);
    if (!value.IsObject()) return;
    std::set<std::string> names;
    for (const auto& member : value.GetObject()) {
        if (!names.emplace(member.name.GetString(), member.name.GetStringLength()).second)
            fail(Exit::input, "duplicate JSON member");
        unique(member.value, depth + 1);
    }
}
/// @brief Parse an exact UTF-8 record and reject trailing data or duplicate names.
/// @param source Original serialized bytes.
/// @return Owning document.
inline Document parse(const std::string& source) {
    Document d;
    if (source.find('\0') != std::string::npos ||
        d.Parse<rapidjson::kParseIterativeFlag | rapidjson::kParseValidateEncodingFlag |
                rapidjson::kParseFullPrecisionFlag>(source.data(), source.size())
            .HasParseError())
        fail(Exit::input, "malformed JSON");
    unique(d);
    return d;
}
/// @brief Serialize an arbitrary parsed JSON value.
/// @param v Immutable value.
/// @return Compact JSON bytes.
inline std::string dump(const Value& v) {
    rapidjson::StringBuffer b;
    rapidjson::Writer<rapidjson::StringBuffer> writer(b);
    if (!v.Accept(writer)) fail(Exit::output, "JSON serialization failed");
    return {b.GetString(), b.GetSize()};
}
/// @brief Encode an exact, escaped JSON string.
/// @param x Text, never executable instructions.
/// @return Quoted string.
inline std::string q(std::string_view x) {
    if (x.empty()) return "\"\"";
    return dump(Value{rapidjson::StringRef(x.data(), static_cast<rapidjson::SizeType>(x.size()))});
}
/// @brief Encode a finite binary64 value without decimal precision loss.
/// @param x Finite numerical observation.
/// @return Locale-independent round-trip JSON number.
inline std::string number(double x) {
    if (!std::isfinite(x)) fail(Exit::output, "nonfinite output");
    char b[64];
    const auto [end, ec] = std::to_chars(b, b + sizeof b, x);
    if (ec != std::errc{}) fail(Exit::output, "number conversion failed");
    return {b, end};
}
/// @brief Encode a JSON boolean.
/// @param x Boolean value.
/// @return Literal.
inline std::string flag(bool x) {
    return x ? "true" : "false";
}
/// @brief Preserve full integer precision on JSON boundaries.
/// @tparam T Integral type.
/// @param x Large integer or TAI nanoseconds.
/// @return Decimal string.
template <class T> std::string integer(T x) {
    return q(std::to_string(x));
}
/// @brief Encode a sorted object of already serialized values.
/// @param fields UTF-8 field names and validated values.
/// @return Compact JSON object.
inline std::string obj(const Object& fields) {
    std::string out = "{";
    for (const auto& [key, value] : fields) {
        if (out.size() > 1) out += ',';
        out += q(key) + ":" + value;
    }
    return out + "}";
}
/// @brief Encode an ordered array of already serialized values.
/// @param entries Validated values.
/// @return JSON array.
inline std::string list(const List& entries) {
    std::string out = "[";
    for (const auto& value : entries) {
        if (out.size() > 1) out += ',';
        out += value;
    }
    return out + "]";
}
/// @brief Require a named JSON member.
/// @param v Parent object.
/// @param key Required field.
/// @return Immutable value tied to the owning document.
inline const Value& field(const Value& v, const char* key) {
    if (!v.IsObject() || !v.HasMember(key)) fail(Exit::input, "missing field "s + key);
    return v[key];
}
/// @brief Read an exact string without type coercion.
/// @param v String value.
/// @return UTF-8 contents.
inline std::string text(const Value& v) {
    if (!v.IsString()) fail(Exit::input, "expected string");
    return {v.GetString(), v.GetStringLength()};
}
/// @brief Require a named string.
/// @param v Parent.
/// @param k Name.
/// @return Raw string.
inline std::string str(const Value& v, const char* k) {
    return text(field(v, k));
}
/// @brief Require a finite JSON number.
/// @param v Numeric node.
/// @return Binary64 value.
inline double real(const Value& v) {
    if (!v.IsNumber() || !std::isfinite(v.GetDouble())) fail(Exit::input, "expected finite number");
    return v.GetDouble();
}
/// @brief Require an unsigned index.
/// @param v Parent.
/// @param k Field name.
/// @return Exact index.
inline unsigned index(const Value& v, const char* k) {
    const auto& x = field(v, k);
    if (!x.IsUint()) fail(Exit::input, "invalid index "s + k);
    return x.GetUint();
}
/// @brief Require an encoded signed TAI nanosecond count.
/// @param v Parent.
/// @param k Field name.
/// @return Parsed integer.
inline std::int64_t ns(const Value& v, const char* k) {
    auto s = str(v, k);
    std::int64_t n{};
    const auto result = std::from_chars(s.data(), s.data() + s.size(), n);
    if (result.ec != std::errc{} || result.ptr != s.data() + s.size())
        fail(Exit::input, "invalid epoch "s + k);
    return n;
}
/// @brief Require a named array.
/// @param v Parent.
/// @param k Name.
/// @return Checked array view.
inline auto array(const Value& v, const char* k) {
    const auto& x = field(v, k);
    if (!x.IsArray()) fail(Exit::input, "expected array "s + k);
    return x.GetArray();
}
/// @brief Require a boolean field.
/// @param v Parent.
/// @param k Field name.
/// @return Boolean without coercion.
inline bool boolean(const Value& v, const char* k) {
    const auto& x = field(v, k);
    if (!x.IsBool()) fail(Exit::input, "expected boolean "s + k);
    return x.GetBool();
}
/// @brief Digest exact bytes.
/// @param data Raw payload.
/// @return Lowercase SHA-256.
inline std::string hash(std::string_view data) {
    return digest::hex(digest::sha256(data));
}
} // namespace conjkit::case_io::json
