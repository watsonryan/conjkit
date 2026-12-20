## @file dependencies.cmake
# @brief Resolve parsers for the host CLI without adding them to the numerical package.
# @author Watson
include_guard(DIRECTORY)
set(CONJKIT_DEPENDENCIES "SYSTEM" CACHE STRING
    "Use installed CLI parsers (SYSTEM) or download pinned sources (FETCH)")
set_property(CACHE CONJKIT_DEPENDENCIES PROPERTY STRINGS SYSTEM FETCH)

if(CONJKIT_DEPENDENCIES STREQUAL "SYSTEM")
  find_package(yaml-cpp 0.9.0 EXACT CONFIG REQUIRED)
  find_path(CONJKIT_RAPIDJSON_INCLUDE rapidjson/document.h REQUIRED)
  set(conjkit_json_path "${CONJKIT_RAPIDJSON_INCLUDE}")
elseif(CONJKIT_DEPENDENCIES STREQUAL "FETCH")
  set(YAML_CPP_INSTALL OFF)
  include("${CMAKE_CURRENT_LIST_DIR}/dependencies/fetch.cmake")
  set(conjkit_json_path "${conjkit_rapidjson_SOURCE_DIR}/include")
else()
  message(FATAL_ERROR "CONJKIT_DEPENDENCIES must be SYSTEM or FETCH")
endif()

include("${CMAKE_CURRENT_LIST_DIR}/rapidjson.cmake")
add_library(conjkit_json INTERFACE)
target_include_directories(conjkit_json SYSTEM INTERFACE "${conjkit_json_path}")
