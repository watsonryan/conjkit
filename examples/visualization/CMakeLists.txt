## @file CMakeLists.txt
# @brief Build the visualization example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(orbital_study LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS multistep elrod)
add_executable(orbital_study orbital_study.cpp)
target_link_libraries(orbital_study PRIVATE conjkit::multistep conjkit::elrod)
enable_testing()
add_test(NAME example.orbital_study COMMAND orbital_study)
add_test(NAME example.orbital_plot COMMAND orbital_study --svg)
set_tests_properties(example.orbital_plot PROPERTIES PASS_REGULAR_EXPRESSION "</svg>")
