## @file CMakeLists.txt
# @brief Build the quickstart example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(quickstart LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS probability)
add_executable(quickstart quickstart.cpp)
target_link_libraries(quickstart PRIVATE conjkit::probability)
enable_testing()
add_test(NAME example.quickstart COMMAND quickstart)
