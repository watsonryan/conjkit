## @file check_profile.cmake
# @brief Verify the pinned profile bytes and SHA-256 digest.
# @author Watson
# Hash the canonical raw string independently, without a runtime crypto library.
cmake_minimum_required(VERSION 3.23)
file(READ "${CMAKE_CURRENT_LIST_DIR}/../core/include/conjkit/profiles.hpp" header)
string(REGEX MATCH "R\"rules\\(([^)]*)\\)rules\"" record "${header}")
if(NOT record)
  message(FATAL_ERROR "Missing canonical reporting rules")
endif()
string(SHA256 digest "${CMAKE_MATCH_1}")
if(NOT header MATCHES "sha256 =[ \r\n]*\"${digest}\"")
  message(FATAL_ERROR "Expected reporting profile SHA-256 ${digest}")
endif()
