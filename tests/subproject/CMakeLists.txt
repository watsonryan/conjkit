## @file CMakeLists.txt
# @brief Verify that an embedded Conjkit leaves the parent's test targets alone.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_parent LANGUAGES CXX)

add_executable(test_ephemeris_pc ../../examples/replay.cpp)
add_subdirectory(../.. conjkit EXCLUDE_FROM_ALL)
get_target_property(libraries test_ephemeris_pc LINK_LIBRARIES)
if(libraries OR TARGET test_trajectory_consumers)
  message(FATAL_ERROR "Embedded Conjkit changed the parent's tests")
endif()
target_link_libraries(test_ephemeris_pc PRIVATE conjkit::reporting)
