## @file CMakeLists.txt
# @brief Build the maneuver comparison example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(maneuver_comparison LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS study)
add_executable(maneuver_comparison maneuver_comparison.cpp)
target_link_libraries(maneuver_comparison PRIVATE conjkit::study)
enable_testing()
add_test(NAME example.maneuver_comparison COMMAND maneuver_comparison)
