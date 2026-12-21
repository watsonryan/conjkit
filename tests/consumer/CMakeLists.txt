## @file CMakeLists.txt
# @brief Exercise the installed package from a separate build.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_consumer LANGUAGES CXX)

# Failed component probes must leave the caller free to try a different installation.
if(EXPECT_FLIGHT)
  find_package(conjkit CONFIG QUIET COMPONENTS pc)
  if(conjkit_FOUND OR TARGET conjkit::types)
    message(FATAL_ERROR "The reporting package accepted a request for the ground pc library")
  endif()
endif()
find_package(conjkit CONFIG QUIET COMPONENTS reproduction)
if(conjkit_FOUND OR TARGET conjkit::types)
  message(FATAL_ERROR "The package accepted a request for a retired component")
endif()
find_package(conjkit CONFIG REQUIRED COMPONENTS types reporting core OPTIONAL_COMPONENTS pc reproduction)
if(NOT conjkit_types_FOUND OR NOT conjkit_reporting_FOUND OR conjkit_reproduction_FOUND)
  message(FATAL_ERROR "Incorrect required or optional component status")
endif()
if((TARGET conjkit::pc AND NOT conjkit_pc_FOUND) OR (conjkit_pc_FOUND AND NOT TARGET conjkit::pc))
  message(FATAL_ERROR "The optional pc component status disagrees with the installed targets")
endif()
find_package(conjkit CONFIG REQUIRED)
if(TARGET conjkit::reproduction)
  message(FATAL_ERROR "The installed package exposes a retired Pc2D arithmetic profile")
endif()
if(TARGET conjkit::dispersion)
  message(FATAL_ERROR "The installed package still exposes impulse generation")
endif()
if(NOT TARGET conjkit::types OR NOT TARGET conjkit::reporting)
  message(FATAL_ERROR "The installed package must provide conjkit::types and conjkit::reporting")
endif()

add_executable(replay ../../examples/replay.cpp)
target_link_libraries(replay PRIVATE conjkit::core)

enable_testing()
add_test(NAME example.replay COMMAND replay)

if(NOT DEFINED EXPECT_FLIGHT)
  if(TARGET conjkit::analysis)
    set(EXPECT_FLIGHT OFF)
  else()
    set(EXPECT_FLIGHT ON)
  endif()
endif()
foreach(component IN ITEMS
    analysis assessment audit bfmc credibility diagnostics digest
    encounter ephemeris ephemeris_pc evidence fleet foster ground history index
    io manifest methods orbital_fleet orbital_shards orbital_rescreen orbital_sampling pc rates refine
    rescreen sampling scaling schedule screen sequence shards
    conditional uncertainty elrod hall sdmc simulation multistep trajectory oem_trajectory trajectory_readers
    cdm_multistep oem_ephemeris_pc
    study probability screening)
  if(EXPECT_FLIGHT AND TARGET conjkit::${component})
    message(FATAL_ERROR "Unexpected ground library ${component} in reporting installation")
  elseif(NOT EXPECT_FLIGHT AND NOT TARGET conjkit::${component})
    message(FATAL_ERROR "Missing installed ground library ${component}")
  endif()
endforeach()

if(NOT EXPECT_FLIGHT)
  find_package(conjkit CONFIG REQUIRED COMPONENTS probability screening trajectory oem_trajectory study io)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
  add_subdirectory(../../examples public_examples)
  add_executable(installed_study ../study.cpp)
  target_link_libraries(installed_study PRIVATE conjkit::study)
  add_test(NAME installed.study COMMAND installed_study)
  add_executable(installed_pair_screen ../pair_screen.cpp)
  target_link_libraries(installed_pair_screen PRIVATE conjkit::study)
  add_test(NAME installed.pair_screen COMMAND installed_pair_screen)
  add_executable(installed_pair_geometry ../pair_geometry.cpp)
  target_link_libraries(installed_pair_geometry PRIVATE conjkit::study)
  add_test(NAME installed.pair_geometry COMMAND installed_pair_geometry)
  add_executable(installed_fleet_search ../fleet_search.cpp)
  target_link_libraries(installed_fleet_search PRIVATE conjkit::study)
  add_test(NAME installed.fleet_search COMMAND installed_fleet_search)
  add_executable(installed_adapters ../study/adapters.cpp)
  target_link_libraries(installed_adapters PRIVATE conjkit::study)
  # The harness is named from tests/. No library source directory is on the include path.
  target_include_directories(installed_adapters PRIVATE ..)
  add_test(NAME installed.adapters COMMAND installed_adapters)

  add_executable(installed_conditional ../conditional.cpp)
  target_link_libraries(installed_conditional PRIVATE conjkit::conditional conjkit::io)
  add_test(NAME installed.conditional COMMAND installed_conditional)

  add_executable(installed_readers ../readers.cpp)
  target_link_libraries(installed_readers PRIVATE conjkit::trajectory_readers)
  add_test(NAME installed.readers COMMAND installed_readers
           "${CMAKE_CURRENT_SOURCE_DIR}/../../examples/tracss/tracks/001.ocm")
endif()
