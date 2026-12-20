## @file CMakeLists.txt
# @brief Build installed Conjkit examples separately from the library source tree.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_examples LANGUAGES CXX)
find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS core ground audit manifest shards pc sequence)
enable_testing()
if(NOT CMAKE_RUNTIME_OUTPUT_DIRECTORY)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin")
endif()
add_subdirectory(quickstart)
add_subdirectory(collision_probability)
add_subdirectory(native_trajectories)
add_subdirectory(cdm_assessment)
add_subdirectory(catalog_screening)
add_subdirectory(trajectory_comparison)
add_subdirectory(monte_carlo)
add_subdirectory(visualization)

if(NOT TARGET replay)
  add_executable(replay replay.cpp)
  target_link_libraries(replay PRIVATE conjkit::core)
  add_test(NAME example.replay COMMAND replay)
endif()
add_executable(ground_replay ground_replay.cpp)
target_link_libraries(ground_replay PRIVATE conjkit::ground)
add_test(NAME example.ground_replay COMMAND ground_replay
         "${CMAKE_CURRENT_SOURCE_DIR}/synthetic.cdm")

add_executable(replay_study replay_study.cpp)
target_link_libraries(replay_study PRIVATE conjkit::audit conjkit::manifest conjkit::shards)
add_test(NAME example.replay_study COMMAND replay_study)

add_executable(rate_study rate_study.cpp)
target_link_libraries(rate_study PRIVATE conjkit::pc conjkit::sequence)
add_test(NAME example.rate_study COMMAND rate_study)
