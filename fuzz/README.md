<!--
@file README.md
@brief How the decoders are fuzzed and how a failing input becomes a regression.
@author Watson
-->

# Fuzzing the decoders

Each decoder in `conjkit::io` takes untrusted bytes and returns a value or
a located reason. [decoders.cpp](decoders.cpp) gives arbitrary bytes to one
decoder family and stops the process on a crash, a sanitizer report or a
rejection that names no reason.

| Target | Decoders |
| --- | --- |
| `cdm_kvn` | `parse_cdm_kvn`, `parse_provider_cdm_kvn` |
| `oem_kvn` | `parse_oem_kvn`, `parse_provider_oem_kvn` |
| `cdm_xml` | `parse_cdm_xml`, `parse_provider_cdm_xml` |
| `oem_xml` | `parse_oem_xml`, `parse_provider_oem_xml` |
| `ocm_kvn` | `parse_ocm_kvn` |
| `csv` | `parse_csv_trajectory`, `parse_csv_covariance` |
| `epoch` | `parse_epoch` for each clock, `parse_utc_label` |

## Replay in every test run

`ctest -L fuzz` runs `fuzz.replay.<target>` for each row. It passes the
bundled example messages and every file under [corpus](corpus) through the
same entry point, with any compiler and under the sanitizer presets. No
fuzzing engine is needed.

## Fuzz with libFuzzer

The fuzz preset needs Clang with libFuzzer. It instruments every library
with AddressSanitizer and builds one `fuzz_<target>` program per row.

```sh
CXX=clang++ cmake --preset fuzz
cmake --build --preset fuzz
ctest --preset fuzz
```

Each `fuzz.run.<target>` test copies the seed inputs to a working corpus
under the build directory and runs for `CONJKIT_FUZZ_SECONDS`, 60 by
default. A single input may take at most 20 seconds and 2 GiB.

## Keep a failing input

libFuzzer writes the input that stopped a run under
`build/presets/fuzz/fuzz/<target>/artifacts`. Copy it to
`fuzz/corpus/<target>/` with a name that says what it exposed, fix the
decoder, and the replay test keeps it fixed.
