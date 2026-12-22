## @file revision.cmake
# @brief Refresh the CLI build identity without recompiling when its contents are unchanged.
# @author Watson
cmake_minimum_required(VERSION 3.23)
set(revision "source")
if(EXISTS "${ROOT}/.git")
  execute_process(COMMAND git describe --always --dirty --abbrev=12
                  WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE status OUTPUT_VARIABLE description
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(status EQUAL 0 AND description MATCHES "^[A-Za-z0-9._+-]+$")
    set(revision "${description}")
  endif()
endif()
file(CONFIGURE OUTPUT "${OUTPUT}" CONTENT [=[
#pragma once
namespace conjkit::case_io::resources {
inline constexpr auto build = "@RELEASE@ @revision@ (@COMPILER@)";
}
]=] @ONLY)
