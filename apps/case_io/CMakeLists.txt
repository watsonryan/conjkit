## @file CMakeLists.txt
# @brief Build the host adapters that read study cases and publish study archives.
# @author Watson
# The including project supplies CONJKIT_RELEASE, the parser targets and conjkit::study.
add_library(conjkit_case_io STATIC read.cpp)
add_library(conjkit::case_io ALIAS conjkit_case_io)
target_link_libraries(conjkit_case_io PUBLIC conjkit::study PRIVATE yaml-cpp::yaml-cpp)
target_include_directories(conjkit_case_io PUBLIC include)
conjkit_configure_target(conjkit_case_io)

add_library(conjkit_archive STATIC records.cpp write.cpp publication.cpp)
target_link_libraries(conjkit_archive PUBLIC conjkit::study conjkit_json)
target_include_directories(conjkit_archive PUBLIC . include)
target_compile_definitions(conjkit_archive PUBLIC CONJKIT_VERSION="${CONJKIT_RELEASE}"
  PRIVATE CONJKIT_COMPILER="${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}")
conjkit_configure_target(conjkit_archive)
