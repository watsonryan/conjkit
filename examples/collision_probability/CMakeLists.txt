## @file CMakeLists.txt
# @brief Build the collision probability example with an installed package.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(encounter_pc LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS probability)
add_executable(encounter_pc encounter_pc.cpp)
target_link_libraries(encounter_pc PRIVATE conjkit::probability)
enable_testing()
add_test(NAME example.encounter_pc COMMAND encounter_pc)
