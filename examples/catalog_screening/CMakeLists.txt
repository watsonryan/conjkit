## @file CMakeLists.txt
# @brief Build the catalog screening example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(fleet_study LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS geometry assessment probability)
add_executable(fleet_study fleet_study.cpp)
target_link_libraries(fleet_study PRIVATE conjkit::geometry conjkit::assessment conjkit::probability)
enable_testing()
add_test(NAME example.fleet_study COMMAND fleet_study)
