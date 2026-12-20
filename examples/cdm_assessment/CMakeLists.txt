## @file CMakeLists.txt
# @brief Build the cdm assessment example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjunction LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS analysis assessment screen)
add_executable(conjunction conjunction.cpp)
target_link_libraries(conjunction PRIVATE conjkit::analysis conjkit::assessment conjkit::screen)
enable_testing()
add_test(NAME example.conjunction COMMAND conjunction "${CMAKE_CURRENT_SOURCE_DIR}/../synthetic.cdm")
