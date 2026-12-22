## @file CMakeLists.txt
# @brief Exercise the installed package from a separate build.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_consumer LANGUAGES CXX)

# Failed component probes must leave the caller free to try a different installation.
if(EXPECT_FLIGHT)
  find_package(conjkit CONFIG QUIET COMPONENTS probability)
  if(conjkit_FOUND OR TARGET conjkit::types)
    message(FATAL_ERROR "The reporting package accepted a request for the ground probability library")
  endif()
endif()
# One archive is installed per domain. A component inside one is not a package component.
foreach(retired IN ITEMS reproduction pc multistep oem_trajectory analysis)
  find_package(conjkit CONFIG QUIET COMPONENTS ${retired})
  if(conjkit_FOUND OR TARGET conjkit::types)
    message(FATAL_ERROR "The package accepted a request for the retired component ${retired}")
  endif()
endforeach()
find_package(conjkit CONFIG REQUIRED COMPONENTS types reporting core
             OPTIONAL_COMPONENTS probability reproduction)
if(NOT conjkit_types_FOUND OR NOT conjkit_reporting_FOUND OR conjkit_reproduction_FOUND)
  message(FATAL_ERROR "Incorrect required or optional component status")
endif()
if((TARGET conjkit::probability AND NOT conjkit_probability_FOUND) OR
   (conjkit_probability_FOUND AND NOT TARGET conjkit::probability))
  message(FATAL_ERROR "The optional probability component status disagrees with the installed targets")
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
  if(TARGET conjkit::study)
    set(EXPECT_FLIGHT OFF)
  else()
    set(EXPECT_FLIGHT ON)
  endif()
endif()
foreach(component IN ITEMS
    digest encounter trajectory probability io assessment screening study geometry decoders provenance)
  if(EXPECT_FLIGHT AND TARGET conjkit::${component})
    message(FATAL_ERROR "Unexpected ground library ${component} in reporting installation")
  elseif(NOT EXPECT_FLIGHT AND NOT TARGET conjkit::${component})
    message(FATAL_ERROR "Missing installed ground library ${component}")
  endif()
endforeach()
# Private components must stay private.
foreach(component IN ITEMS
    analysis audit bfmc catalog cdm_multistep conditional credibility diagnostics elrod
    ephemeris ephemeris_pc evidence fleet foster ground hall history index manifest methods
    multistep oem_ephemeris_pc oem_trajectory orbital_fleet orbital_rescreen orbital_sampling
    orbital_shards pc rates refine rescreen sampling scaling schedule screen sdmc sequence
    shards simulation trajectory_readers uncertainty)
  if(TARGET conjkit::${component})
    message(FATAL_ERROR "The package still installs the component ${component} as a target")
  endif()
endforeach()

if(NOT EXPECT_FLIGHT)
  include(fp.cmake)
  find_package(conjkit CONFIG REQUIRED COMPONENTS probability screening trajectory study io
               geometry decoders provenance)
  # These programs link from installed public headers with only their named dependencies.
  add_executable(installed_geometry ../shards.cpp)
  target_link_libraries(installed_geometry PRIVATE conjkit::geometry)
  add_test(NAME installed.geometry COMMAND installed_geometry)
  add_executable(installed_provenance ../manifest.cpp)
  target_link_libraries(installed_provenance PRIVATE conjkit::provenance)
  add_test(NAME installed.provenance COMMAND installed_provenance)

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
  target_link_libraries(installed_conditional PRIVATE conjkit::io)
  add_test(NAME installed.conditional COMMAND installed_conditional)

  add_executable(installed_readers ../readers.cpp)
  target_link_libraries(installed_readers PRIVATE conjkit::decoders)
  add_test(NAME installed.readers COMMAND installed_readers
           "${CMAKE_CURRENT_SOURCE_DIR}/../../examples/tracss/tracks/001.ocm")
endif()

# A separate translation unit per installed header catches missing includes and order dependencies.
option(CHECK_PUBLIC_HEADERS "Compile every installed library header in isolation" OFF)
if(CHECK_PUBLIC_HEADERS)
  get_target_property(roots conjkit::types HEADER_DIRS)
  foreach(root IN LISTS roots)
    if(IS_DIRECTORY "${root}/conjkit")
      file(GLOB_RECURSE headers RELATIVE "${root}" "${root}/conjkit/*.hpp")
      break()
    endif()
  endforeach()
  if(NOT headers)
    message(FATAL_ERROR "No installed Conjkit headers found")
  endif()
  add_library(installed_headers OBJECT)
  target_link_libraries(installed_headers PRIVATE conjkit::types)
  foreach(header IN LISTS headers)
    string(MAKE_C_IDENTIFIER "${header}" unit)
    set(path "${CMAKE_CURRENT_BINARY_DIR}/headers/${unit}.cpp")
    file(GENERATE OUTPUT "${path}" CONTENT "#include <${header}>\n")
    target_sources(installed_headers PRIVATE "${path}")
  endforeach()
endif()
