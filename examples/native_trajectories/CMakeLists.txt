## @file CMakeLists.txt
# @brief Build the native trajectories example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(installed_trajectory LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS trajectory)
add_executable(installed_trajectory trajectory.cpp)
target_link_libraries(installed_trajectory PRIVATE conjkit::trajectory)
enable_testing()
add_test(NAME installed.trajectory COMMAND installed_trajectory)
