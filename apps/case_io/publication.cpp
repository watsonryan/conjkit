/**
 * @file publication.cpp
 * @brief Publish immutable study artifacts without buffering complete result histories.
 * @author Watson
 */
#include "publication.hpp"
#include <algorithm>
#include <cstdlib>
#include <random>

namespace conjkit::case_io {
namespace {
namespace fs = std::filesystem;
using namespace json;

/// @brief Fold an exact slice of serialized JSON into an incremental digest.
/// @param state Running checksum.
/// @param bytes UTF-8 payload, including any separators.
void update(digest::Sha256& state, std::string_view bytes) {
    state.update(std::as_bytes(std::span(bytes)));
}
} // namespace

Publication::Publication(const json::Path& destination) : destination_(destination) {
    if (destination.empty() || fs::exists(destination))
        fail(Exit::output, "output already exists or is empty");
    temp_ = destination.parent_path() / ("." + destination.filename().string() + ".partial-" +
                                         std::to_string(std::random_device{}()));
    if (!fs::create_directory(temp_)) fail(Exit::output, "cannot create output transaction");
}
Publication::~Publication() {
    rollback();
}
void Publication::rollback() noexcept {
    if (temp_.empty()) return;
    std::error_code ignored;
    fs::remove_all(temp_, ignored);
    if (!ignored) temp_.clear();
}
void Publication::seal_rows(const digest::Hash& checksum) {
    sums_["results.jsonl"] = q(digest::hex(checksum));
}
void Publication::commit(const json::Object& files, bool seal) {
    const auto write = [&](const std::string& name, const std::string& data) {
        std::ofstream stream(temp_ / name, std::ios::binary);
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        stream.write(data.data(), static_cast<std::streamsize>(data.size()));
        stream.close();
    };
    for (const auto& [name, data] : files) {
        write(name, data);
        if (seal) sums_[name] = q(hash(data));
    }
    if (std::getenv("CONJKIT_TEST_WRITE_FAILURE")) fail(Exit::output, "injected write failure");
    if (seal) write("checksums.json", obj(sums_) + "\n");
    if (fs::exists(destination_)) fail(Exit::output, "output was concurrently published");
    fs::rename(temp_, destination_);
    temp_.clear();
}

RowFile::RowFile(Publication& tx) : tx_(tx), output_(tx.rows(), std::ios::binary) {
    output_.exceptions(std::ios::badbit | std::ios::failbit);
}

void RowFile::discard() noexcept {
    output_.exceptions(std::ios::goodbit);
    if (output_.is_open()) output_.close();
}

void RowFile::append(const std::string& key, const std::string& value) {
    if (!index_.emplace(key, Range{output_.tellp(), value.size()}).second)
        fail(Exit::output, "duplicate native row");
    output_ << value << '\n';
    update(digest_, value);
    update(digest_, "\n");
}

std::string RowFile::finish() {
    output_.close();
    tx_.seal_rows(digest_.finish());
    std::ifstream file(tx_.rows(), std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    digest::Sha256 scientific;
    update(scientific, "{");
    std::array<char, 32768> buffer;
    for (const auto& [key, range] : index_) {
        if (key != index_.begin()->first) update(scientific, ",");
        update(scientific, q(key));
        update(scientific, ":");
        file.seekg(range.offset);
        for (auto left = range.length; left;) {
            const auto length = std::min(left, buffer.size());
            file.read(buffer.data(), static_cast<std::streamsize>(length));
            update(scientific, {buffer.data(), length});
            left -= length;
        }
    }
    update(scientific, "}");
    return digest::hex(scientific.finish());
}
} // namespace conjkit::case_io
