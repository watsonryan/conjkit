/**
 * @file digest.cpp
 * @brief Pin SHA-256 behavior for run identity, streaming and block padding.
 * @author Watson
 */
#include "reporting/check.hpp"
#include <conjkit/digest.hpp>
#include <string>

using namespace conjkit::digest;

/// @brief Exercise standard empty, short, multiblock and million-byte test vectors.
/// @return Nonzero if any digest differs.
int main() {
    Sha256 hash;
    CHECK(hex(hash.finish()) == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    const std::string abc = "abc";
    hash.update(std::as_bytes(std::span{abc}));
    CHECK(hex(hash.finish()) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    std::string rest = "dbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
    hash.update(std::as_bytes(std::span{rest}));
    CHECK(hex(hash.finish()) == "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
    CHECK(hash.finish() == sha256(abc + rest));
    Sha256 million;
    std::string block(1000, 'a');
    for (int i = 0; i < 1000; ++i)
        million.update(std::as_bytes(std::span{block}));
    CHECK(hex(million.finish()) ==
          "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
    return finish();
}
