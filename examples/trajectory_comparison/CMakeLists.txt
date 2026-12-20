## @file CMakeLists.txt
# @brief Build the trajectory comparison example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(trajectory_comparison LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS study)
add_executable(trajectory_comparison trajectory_comparison.cpp)
target_link_libraries(trajectory_comparison PRIVATE conjkit::study)
enable_testing()
add_test(NAME example.trajectory_comparison COMMAND trajectory_comparison)
