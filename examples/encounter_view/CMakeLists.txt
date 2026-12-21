## @file CMakeLists.txt
# @brief Build the CDM encounter exporter against an installed ground package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_encounter_view LANGUAGES CXX)
find_package(conjkit CONFIG REQUIRED COMPONENTS cdm_multistep)
add_executable(encounter_view ../encounter_view.cpp)
# The multistep interface links the two-body propagator transitively.
target_link_libraries(encounter_view PRIVATE conjkit::cdm_multistep)
