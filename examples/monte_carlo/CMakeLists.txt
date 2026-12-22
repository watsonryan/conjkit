## @file CMakeLists.txt
# @brief Build the monte carlo example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(monte_carlo LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS probability)
add_executable(monte_carlo monte_carlo.cpp)
target_link_libraries(monte_carlo PRIVATE conjkit::probability)
enable_testing()
add_test(NAME example.monte_carlo COMMAND monte_carlo)
