## @file CMakeLists.txt
# @brief Build the optional encounter and maneuver data exporters against an installed ground package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_encounter_view LANGUAGES CXX)
find_package(conjkit CONFIG REQUIRED COMPONENTS multistep orbital_sampling encounter pc io)
add_executable(encounter_view ../encounter_view.cpp)
# The multistep interface links the two-body propagator transitively.
target_link_libraries(encounter_view PRIVATE conjkit::multistep)
add_executable(maneuver maneuver.cpp)
target_link_libraries(maneuver PRIVATE conjkit::orbital_sampling conjkit::encounter conjkit::pc conjkit::io)
