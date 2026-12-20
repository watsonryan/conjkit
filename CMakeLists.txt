## @file CMakeLists.txt
# @brief Build and install the standalone conjkit libraries and tests.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit VERSION 0.4.0 LANGUAGES CXX)

if(PROJECT_IS_TOP_LEVEL)
  include(CTest)
endif()
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
option(CONJKIT_VALIDATION "Build optional plane and orbital validation drivers" OFF)
option(CONJKIT_FLIGHT "Build without exceptions or RTTI and audit the reporting archive" OFF)
option(CONJKIT_BUILD_CLI "Build the host study CLI and resolve its parser dependencies" OFF)
if(CONJKIT_FLIGHT AND CONJKIT_BUILD_CLI)
  message(FATAL_ERROR "CONJKIT_BUILD_CLI requires the full ground profile")
endif()
option(CONJKIT_UBSAN "Instrument conjkit with the undefined behavior sanitizer" OFF)

add_library(conjkit_types INTERFACE)
add_library(conjkit::types ALIAS conjkit_types)
set_target_properties(conjkit_types PROPERTIES EXPORT_NAME types)
target_compile_features(conjkit_types INTERFACE cxx_std_23)
target_sources(conjkit_types INTERFACE FILE_SET HEADERS BASE_DIRS core/include FILES
  core/include/conjkit/errors.hpp
  core/include/conjkit/time.hpp
  core/include/conjkit/units.hpp
  core/include/conjkit/contracts.hpp
  core/include/conjkit/profiles.hpp
  core/include/conjkit/geometry.hpp
  core/include/conjkit/covariance_policy.hpp
  core/include/conjkit/motion.hpp
  core/include/conjkit/plane.hpp)

add_library(conjkit_reporting STATIC assessment/reporting/near_earth.cpp)
add_library(conjkit::reporting ALIAS conjkit_reporting)
set_target_properties(conjkit_reporting PROPERTIES EXPORT_NAME reporting)
target_sources(conjkit_reporting PUBLIC FILE_SET HEADERS BASE_DIRS assessment/include FILES
  assessment/include/conjkit/reporting/near_earth.hpp
  assessment/include/conjkit/reporting/bounded.hpp)
target_link_libraries(conjkit_reporting PUBLIC conjkit::types)

## @brief Apply strict floating point and configuration flags to one local target.
function(conjkit_configure_target target)
  set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)
  if(CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
    target_compile_options(${target} PRIVATE
      -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off)
    if(CONJKIT_FLIGHT)
      target_compile_options(${target} PRIVATE -fno-exceptions -fno-rtti)
    endif()
    if(CONJKIT_UBSAN)
      target_compile_options(${target} PRIVATE
        -fsanitize=undefined,float-divide-by-zero -fno-sanitize-recover=all)
    endif()
  elseif(CONJKIT_FLIGHT OR CONJKIT_UBSAN)
    message(FATAL_ERROR "CONJKIT_FLIGHT and CONJKIT_UBSAN require GCC or Clang")
  elseif(MSVC)
    target_compile_options(${target} PRIVATE /fp:strict)
  endif()
endfunction()
conjkit_configure_target(conjkit_reporting)
if(CONJKIT_UBSAN)
  # Executables linking this instrumented static library need the sanitizer runtime.
  target_link_options(conjkit_reporting INTERFACE -fsanitize=undefined,float-divide-by-zero)
endif()

if(PROJECT_IS_TOP_LEVEL)
  if(BUILD_TESTING)
    foreach(test IN ITEMS contracts reporting bounded)
      add_executable(test_${test} tests/reporting/test_${test}.cpp)
      target_link_libraries(test_${test} PRIVATE conjkit::reporting)
      conjkit_configure_target(test_${test})
      add_test(NAME conjkit.${test} COMMAND test_${test})
    endforeach()
    add_test(NAME conjkit.trace COMMAND ${CMAKE_COMMAND}
      "-DDRIVER=$<TARGET_FILE:test_bounded>" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_trace.cmake")
    add_test(NAME conjkit.profile_digest COMMAND ${CMAKE_COMMAND}
      -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_profile.cmake")
    if(CONJKIT_FLIGHT)
      target_compile_options(conjkit_reporting PRIVATE -fstack-usage)
      if(APPLE)
        target_link_options(test_bounded PRIVATE "LINKER:-map,${CMAKE_CURRENT_BINARY_DIR}/bounded.map")
      else()
        target_link_options(test_bounded PRIVATE "LINKER:-Map=${CMAKE_CURRENT_BINARY_DIR}/bounded.map")
      endif()
      set(CONJKIT_FRAME_LIMIT "" CACHE STRING "Optional limit on a single compiled frame in bytes")
      add_test(NAME conjkit.resources COMMAND ${CMAKE_COMMAND}
        "-DBUILD=${CMAKE_CURRENT_BINARY_DIR}" "-DLIMIT=${CONJKIT_FRAME_LIMIT}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_resources.cmake")
      add_test(NAME conjkit.flight_dependencies COMMAND ${CMAKE_COMMAND}
        "-DNM=${CMAKE_NM}" "-DARCHIVE=$<TARGET_FILE:conjkit_reporting>"
        "-DMACHO=${APPLE}" "-DUBSAN=${CONJKIT_UBSAN}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_flight.cmake")
    endif()
  endif()
endif()

## @brief Register a ground library, its installed header and its focused tests.
function(conjkit_ground_component component source)
  string(REGEX MATCH "^[^/]+" domain "${source}")
  set(target conjkit_${component})
  add_library(${target} STATIC ${source})
  list(APPEND conjkit_install ${target})
  set(conjkit_install "${conjkit_install}" PARENT_SCOPE)
  add_library(conjkit::${component} ALIAS ${target})
  set_target_properties(${target} PROPERTIES EXPORT_NAME ${component})
  target_sources(${target} PUBLIC FILE_SET HEADERS BASE_DIRS ${domain}/include
                 FILES ${domain}/include/conjkit/${component}.hpp)
  target_link_libraries(${target} PUBLIC conjkit::types ${ARGN})
  conjkit_configure_target(${target})
  if(CONJKIT_UBSAN)
    target_link_options(${target} INTERFACE -fsanitize=undefined,float-divide-by-zero)
  endif()
  if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
    add_executable(test_${component} tests/${component}.cpp)
    if(component STREQUAL "evidence")
      # The assessment boundary test calls audit, which already links evidence.
      target_link_libraries(test_evidence PRIVATE conjkit::audit)
    elseif(component STREQUAL "trajectory")
      # Mixed-source tests use the adapter. The native client links only trajectory.
      target_link_libraries(test_trajectory PRIVATE conjkit::oem_trajectory)
    else()
      target_link_libraries(test_${component} PRIVATE ${target})
    endif()
    conjkit_configure_target(test_${component})
    if(component STREQUAL "analysis" OR component STREQUAL "ground")
      add_test(NAME conjkit.${component} COMMAND test_${component}
               "${CMAKE_CURRENT_SOURCE_DIR}/examples/synthetic.cdm")
    else()
      add_test(NAME conjkit.${component} COMMAND test_${component})
    endif()
  endif()
endfunction()

set(conjkit_install conjkit_types conjkit_reporting)
## @brief Expose a named domain as an installable group of independently usable targets.
function(conjkit_domain name)
  add_library(conjkit_${name} INTERFACE)
  add_library(conjkit::${name} ALIAS conjkit_${name})
  set_target_properties(conjkit_${name} PROPERTIES EXPORT_NAME ${name})
  target_link_libraries(conjkit_${name} INTERFACE ${ARGN})
  list(APPEND conjkit_install conjkit_${name})
  set(conjkit_install "${conjkit_install}" PARENT_SCOPE)
endfunction()

conjkit_domain(core conjkit::types conjkit::reporting)
if(NOT CONJKIT_FLIGHT)
  include(cmake/domains.cmake)

  if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
    add_executable(test_tiles tests/tiles.cpp)
    target_link_libraries(test_tiles PRIVATE conjkit::orbital_fleet conjkit::ephemeris_pc)
    conjkit_configure_target(test_tiles)
    add_test(NAME scale.exact COMMAND test_tiles --exact)
    add_test(NAME scale.shards COMMAND test_tiles --shards)
    set_tests_properties(scale.exact scale.shards PROPERTIES LABELS review_regression)
    target_link_libraries(test_conditional PRIVATE conjkit::io)
    set_tests_properties(conjkit.conditional PROPERTIES LABELS "review_regression;study")
    target_link_libraries(test_ephemeris_pc PRIVATE conjkit::ephemeris)
    foreach(name IN ITEMS transition sphere_checks)
      add_executable(test_${name} tests/${name}.cpp)
      target_link_libraries(test_${name} PRIVATE conjkit::orbital_rescreen conjkit::ephemeris_pc)
      conjkit_configure_target(test_${name})
      add_test(NAME conjkit.${name} COMMAND test_${name})
      set_tests_properties(conjkit.${name} PROPERTIES LABELS review_regression)
    endforeach()
    add_executable(test_trajectory_consumers tests/trajectory_consumers.cpp)
    target_link_libraries(test_trajectory_consumers PRIVATE conjkit::ephemeris_pc conjkit::ephemeris)
    conjkit_configure_target(test_trajectory_consumers)
    add_test(NAME conjkit.trajectory_consumers COMMAND test_trajectory_consumers)
    add_executable(test_grid tests/grid.cpp)
    target_link_libraries(test_grid PRIVATE conjkit::ground)
    conjkit_configure_target(test_grid)
    add_test(NAME f4.grid COMMAND test_grid "${CMAKE_CURRENT_SOURCE_DIR}/examples/synthetic.cdm")
    set_tests_properties(f4.grid PROPERTIES LABELS review_regression)
    foreach(name IN ITEMS revisions_141560e units_141560e preparation_141560e)
      add_executable(test_${name} tests/${name}.cpp)
      target_link_libraries(test_${name} PRIVATE conjkit::ground)
      conjkit_configure_target(test_${name})
      if(name STREQUAL "units_141560e")
        set(test_id "f5.link")
      elseif(name STREQUAL "preparation_141560e")
        set(test_id "scale.preparation")
      else()
        set(test_id "conjkit.revisions_141560e")
      endif()
      add_test(NAME ${test_id} COMMAND test_${name} "${CMAKE_CURRENT_SOURCE_DIR}/examples/synthetic.cdm")
      set_tests_properties(${test_id} PROPERTIES LABELS review_regression)
    endforeach()
    include(cmake/review_scope.cmake)
    add_executable(test_probability tests/probability.cpp)
    target_link_libraries(test_probability PRIVATE conjkit::probability)
    conjkit_configure_target(test_probability)
    add_test(NAME conjkit.probability COMMAND test_probability)
    add_executable(test_study_native tests/study/native.cpp)
    target_link_libraries(test_study_native PRIVATE conjkit::study)
    conjkit_configure_target(test_study_native)
    add_test(NAME study.native COMMAND test_study_native)
    set_tests_properties(study.native PROPERTIES LABELS "study")
    add_executable(test_pair_screen tests/pair_screen.cpp)
    target_link_libraries(test_pair_screen PRIVATE conjkit::study)
    conjkit_configure_target(test_pair_screen)
    add_test(NAME study.pair_screen COMMAND test_pair_screen)
    set_tests_properties(study.pair_screen PROPERTIES LABELS "study;review_regression")
    add_executable(test_fleet_minima tests/study/fleet_minima.cpp)
    target_link_libraries(test_fleet_minima PRIVATE conjkit::study)
    conjkit_configure_target(test_fleet_minima)
    add_test(NAME study.fleet_minima COMMAND test_fleet_minima)
    set_tests_properties(study.fleet_minima PROPERTIES LABELS "study;review_regression")
    add_executable(test_adapters tests/study/adapters.cpp)
    target_link_libraries(test_adapters PRIVATE conjkit::study)
    conjkit_configure_target(test_adapters)
    add_test(NAME registry.coverage COMMAND test_adapters)
    add_executable(test_study_policy tests/study/policy.cpp)
    target_link_libraries(test_study_policy PRIVATE conjkit::study)
    conjkit_configure_target(test_study_policy)
    add_test(NAME study.policy COMMAND test_study_policy)
    set_tests_properties(conjkit.study registry.coverage study.policy PROPERTIES LABELS "review_regression;study")
  endif()
  if(CONJKIT_VALIDATION)
    add_executable(conjkit_sweep validation/sweep.cpp)
    target_link_libraries(conjkit_sweep PRIVATE conjkit::probability)
    conjkit_configure_target(conjkit_sweep)
    add_executable(conjkit_orbital validation/orbital.cpp)
    target_link_libraries(conjkit_orbital PRIVATE conjkit::multistep)
    conjkit_configure_target(conjkit_orbital)
    add_executable(conjkit_plane_reference validation/plane_reference.cpp)
    target_link_libraries(conjkit_plane_reference PRIVATE conjkit::elrod conjkit::foster)
    conjkit_configure_target(conjkit_plane_reference)
    add_executable(conjkit_kepler_reference validation/kepler_reference.cpp)
    target_link_libraries(conjkit_kepler_reference PRIVATE conjkit::sdmc)
    conjkit_configure_target(conjkit_kepler_reference)
    add_executable(conjkit_geometry_reference validation/geometry_reference.cpp)
    target_link_libraries(conjkit_geometry_reference PRIVATE conjkit::diagnostics)
    conjkit_configure_target(conjkit_geometry_reference)
    add_executable(conjkit_credibility_reference validation/credibility_reference.cpp)
    target_link_libraries(conjkit_credibility_reference PRIVATE conjkit::credibility)
    conjkit_configure_target(conjkit_credibility_reference)
    add_executable(conjkit_planes validation/planes.cpp)
    target_link_libraries(conjkit_planes PRIVATE conjkit::encounter conjkit::elrod conjkit::foster)
    conjkit_configure_target(conjkit_planes)
    add_executable(conjkit_candidate validation/candidate.cpp)
    target_link_libraries(conjkit_candidate PRIVATE conjkit::encounter conjkit::pc)
    conjkit_configure_target(conjkit_candidate)
    if(PROJECT_IS_TOP_LEVEL)
      add_custom_target(conjkit_verify_portable
        COMMAND ${CMAKE_COMMAND} "-DSWEEP=$<TARGET_FILE:conjkit_sweep>"
          "-DPLANES=$<TARGET_FILE:conjkit_planes>" "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/portable"
          "-DCOMPILER=${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}"
          "-DVERSION=${PROJECT_VERSION}" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/portable.cmake"
        DEPENDS conjkit_sweep conjkit_planes VERBATIM USES_TERMINAL)
      add_custom_target(conjkit_verify_selector_planes
        COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_orbital>"
          "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/evidence"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/verify_selector_planes.cmake"
        DEPENDS conjkit_orbital VERBATIM USES_TERMINAL)
      add_custom_target(conjkit_verify_octave
        COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_orbital>"
          "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/evidence"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/verify_octave.cmake"
        DEPENDS conjkit_orbital VERBATIM USES_TERMINAL)
      add_custom_target(conjkit_verify_planes
        COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_planes>"
          "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/evidence"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/verify_planes.cmake"
        DEPENDS conjkit_planes VERBATIM USES_TERMINAL)
      foreach(scope IN ITEMS numerics release)
        add_custom_target(conjkit_verify_${scope}
          COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_candidate>"
            "-DSCOPE=${scope}" "-DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/evidence"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/verify_pc.cmake"
          DEPENDS conjkit_candidate VERBATIM USES_TERMINAL)
      endforeach()
    endif()
  endif()
endif()

if(CONJKIT_BUILD_CLI)
  include(cmake/dependencies.cmake)
  find_package(ZLIB REQUIRED)
  add_library(conjkit_case_io STATIC io/case_io/read.cpp)
  add_library(conjkit::case_io ALIAS conjkit_case_io)
  target_link_libraries(conjkit_case_io PUBLIC conjkit::study PRIVATE yaml-cpp::yaml-cpp)
  target_include_directories(conjkit_case_io PUBLIC io/case_io/include)
  conjkit_configure_target(conjkit_case_io)

  add_library(conjkit_archive STATIC io/case_io/records.cpp io/case_io/write.cpp
                                     io/case_io/publication.cpp)
  target_link_libraries(conjkit_archive PUBLIC conjkit::study conjkit_json)
  target_include_directories(conjkit_archive PUBLIC io/case_io io/case_io/include)
  target_compile_definitions(conjkit_archive PUBLIC CONJKIT_VERSION="${PROJECT_VERSION}"
    PRIVATE CONJKIT_COMPILER="${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}")
  conjkit_configure_target(conjkit_archive)

  find_package(Threads REQUIRED)
  set(CONJKIT_REVISION "source")
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git")
    execute_process(COMMAND git describe --always --dirty --abbrev=12
      WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" OUTPUT_VARIABLE revision
      OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(revision MATCHES "^[A-Za-z0-9._+-]+$")
      set(CONJKIT_REVISION "${revision}")
    endif()
  endif()
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    examples/screen/A.oem examples/screen/B.oem examples/screen/encounter.yaml
    apps/conjkit/viewer.html apps/conjkit/fleet.html)
  file(READ examples/screen/A.oem CONJKIT_PRIMARY)
  file(READ examples/screen/B.oem CONJKIT_SECONDARY)
  file(READ examples/screen/encounter.yaml CONJKIT_PAIR)
  file(READ apps/conjkit/viewer.html CONJKIT_VIEWER)
  file(READ apps/conjkit/fleet.html CONJKIT_FLEET)
  configure_file(apps/conjkit/resources.hpp.in generated/resources.hpp @ONLY)
  add_executable(conjkit_cli apps/conjkit/main.cpp apps/conjkit/reports.cpp
                 apps/conjkit/fleet.cpp apps/conjkit/fleet_commands.cpp apps/conjkit/fleet_index.cpp
                 apps/conjkit/fleet_report.cpp apps/conjkit/fleet_comparison.cpp
                 apps/conjkit/ocm.cpp apps/conjkit/identity.cpp apps/conjkit/tracss.cpp
                 apps/conjkit/commands.cpp apps/conjkit/viewer.cpp apps/conjkit/geometry.cpp
                 apps/conjkit/messages.cpp apps/conjkit/advanced_pc.cpp apps/conjkit/visual_data.cpp
                 apps/conjkit/screen.cpp apps/conjkit/screen_input.cpp apps/conjkit/screen_report.cpp
                 apps/conjkit/screen_plot.cpp apps/conjkit/catalog.cpp
                 apps/conjkit/trajectory_mc.cpp apps/conjkit/ensemble.cpp)
  target_include_directories(conjkit_cli PRIVATE study "${CMAKE_CURRENT_BINARY_DIR}/generated")
  target_link_libraries(conjkit_cli PRIVATE conjkit::case_io conjkit_archive yaml-cpp::yaml-cpp
                        conjkit::analysis Threads::Threads ZLIB::ZLIB)
  set_target_properties(conjkit_cli PROPERTIES OUTPUT_NAME conjkit)
  conjkit_configure_target(conjkit_cli)
  install(TARGETS conjkit_cli RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
  if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
    find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
    add_executable(test_roundtrip tests/study/roundtrip.cpp)
    target_link_libraries(test_roundtrip PRIVATE conjkit::case_io)
    conjkit_configure_target(test_roundtrip)
    add_test(NAME cli.study COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/study/cli.py" $<TARGET_FILE:conjkit_cli>
             $<TARGET_FILE:test_roundtrip>)
    add_test(NAME cli.screen COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/screen_cli.py" $<TARGET_FILE:conjkit_cli>)
    add_test(NAME cli.trajectories COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/trajectory_commands.py" $<TARGET_FILE:conjkit_cli>)
    set_tests_properties(cli.study cli.screen cli.trajectories PROPERTIES LABELS "cli;review_regression")
    foreach(name IN ITEMS operator geometry messages advanced_pc fleet tracss ocm
                          trajectory_mc path_sampling)
      add_test(NAME cli.${name} COMMAND "${Python3_EXECUTABLE}" -B
               "${CMAKE_CURRENT_SOURCE_DIR}/tests/${name}_cli.py" $<TARGET_FILE:conjkit_cli>)
      set_tests_properties(cli.${name} PROPERTIES LABELS "cli;review_regression")
    endforeach()
  endif()
endif()

set(conjkit_package_dir "${CMAKE_INSTALL_LIBDIR}/cmake/conjkit")
set(conjkit_components "")
foreach(target IN LISTS conjkit_install)
  get_target_property(component ${target} EXPORT_NAME)
  list(APPEND conjkit_components "${component}")
endforeach()
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  include(cmake/check_domains.cmake)
endif()
configure_file(cmake/conjkitConfig.cmake.in conjkitConfig.cmake @ONLY)
write_basic_package_version_file(conjkitConfigVersion.cmake COMPATIBILITY SameMinorVersion)
install(TARGETS ${conjkit_install} EXPORT conjkitTargets
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        FILE_SET HEADERS DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT conjkitTargets FILE conjkitTargets.cmake NAMESPACE conjkit::
        DESTINATION "${conjkit_package_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/conjkitConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/conjkitConfigVersion.cmake"
        DESTINATION "${conjkit_package_dir}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/conjkit")
