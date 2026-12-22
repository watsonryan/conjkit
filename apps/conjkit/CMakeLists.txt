## @file CMakeLists.txt
# @brief Build, install and test the conjkit command-line application.
# @author Watson
cmake_minimum_required(VERSION 3.23)
# The repository root supplies the host adapters, bundled inputs and process tests.
get_filename_component(conjkit_root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
if(TARGET conjkit::study)
  set(CONJKIT_RELEASE "${PROJECT_VERSION}")
else()
  # Configured on its own, the application uses an installed conjkit package and no
  # library source directory.
  project(conjkit_cli LANGUAGES CXX)
  include(CTest)
  include(GNUInstallDirs)
  find_package(conjkit CONFIG REQUIRED COMPONENTS study io)
  set(CONJKIT_RELEASE "${conjkit_VERSION}")
  include("${conjkit_root}/cmake/components.cmake")
endif()
include("${conjkit_root}/cmake/dependencies.cmake")
add_subdirectory("${conjkit_root}/apps/case_io" case_io)
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)

# Generate once for the configure-time include check, then refresh on every CLI build.
# Only the command that reports --version includes the small, write-if-changed header.
set(revision_header "${CMAKE_CURRENT_BINARY_DIR}/generated/revision.hpp")
set(revision_command "${CMAKE_COMMAND}" "-DROOT=${conjkit_root}" "-DOUTPUT=${revision_header}"
    "-DRELEASE=${CONJKIT_RELEASE}" "-DCOMPILER=${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
    -P "${conjkit_root}/cmake/revision.cmake")
execute_process(COMMAND ${revision_command} COMMAND_ERROR_IS_FATAL ANY)
add_custom_target(conjkit_revision COMMAND ${revision_command}
                  BYPRODUCTS "${revision_header}" VERBATIM)

set(screen_examples "${conjkit_root}/examples/screen")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  "${screen_examples}/A.oem" "${screen_examples}/B.oem" "${screen_examples}/encounter.yaml"
  viewer/viewer.html viewer/fleet.html)
file(READ "${screen_examples}/A.oem" CONJKIT_PRIMARY)
file(READ "${screen_examples}/B.oem" CONJKIT_SECONDARY)
file(READ "${screen_examples}/encounter.yaml" CONJKIT_PAIR)
file(READ viewer/viewer.html CONJKIT_VIEWER)
file(READ viewer/fleet.html CONJKIT_FLEET)
configure_file(common/resources.hpp.in generated/resources.hpp @ONLY)

# Keep conjkit and test_roundtrip in the project build directory by default.
if(NOT DEFINED CMAKE_RUNTIME_OUTPUT_DIRECTORY)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
endif()
add_executable(conjkit_cli
  main.cpp
  common/commands.cpp common/configuration.cpp
  inputs/trajectory.cpp inputs/identity.cpp
  geometry/inspect.cpp geometry/closest.cpp
  screening/screen.cpp screening/options.cpp screening/catalog.cpp screening/compare.cpp
  screening/report.cpp screening/plot.cpp
  probability/pc.cpp probability/ensemble.cpp probability/trajectory_mc.cpp
  fleet/commands.cpp fleet/screening.cpp fleet/index.cpp fleet/report.cpp
  benchmark/tracss.cpp benchmark/comparison.cpp
  messages/cdm.cpp messages/history.cpp
  study/commands.cpp study/reports.cpp
  viewer/viewer.cpp viewer/visual_data.cpp)
add_dependencies(conjkit_cli conjkit_revision)
target_include_directories(conjkit_cli PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_link_libraries(conjkit_cli PRIVATE conjkit::case_io conjkit_archive yaml-cpp::yaml-cpp conjkit::study Threads::Threads ZLIB::ZLIB)
set_target_properties(conjkit_cli PROPERTIES OUTPUT_NAME conjkit)
conjkit_configure_target(conjkit_cli)
install(TARGETS conjkit_cli RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  include("${conjkit_root}/cmake/check_cli.cmake")
  find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
  add_executable(test_roundtrip "${conjkit_root}/tests/study/roundtrip.cpp")
  target_link_libraries(test_roundtrip PRIVATE conjkit::case_io)
  conjkit_configure_target(test_roundtrip)
  add_executable(test_remedy "${conjkit_root}/tests/remedy.cpp")
  target_link_libraries(test_remedy PRIVATE conjkit::case_io)
  target_include_directories(test_remedy PRIVATE "${conjkit_root}" "${conjkit_root}/tests")
  conjkit_configure_target(test_remedy)
  add_test(NAME cli.remedy COMMAND test_remedy)
  add_test(NAME cli.study COMMAND "${Python3_EXECUTABLE}" -B
           "${conjkit_root}/tests/study/cli.py" $<TARGET_FILE:conjkit_cli>
           $<TARGET_FILE:test_roundtrip>)
  add_test(NAME cli.screen COMMAND "${Python3_EXECUTABLE}" -B
           "${conjkit_root}/tests/screen_cli.py" $<TARGET_FILE:conjkit_cli>)
  add_test(NAME cli.trajectories COMMAND "${Python3_EXECUTABLE}" -B
           "${conjkit_root}/tests/trajectory_commands.py" $<TARGET_FILE:conjkit_cli>)
  set(cli_tests cli.remedy cli.study cli.screen cli.trajectories)
  foreach(name IN ITEMS operator geometry messages advanced_pc fleet tracss ocm
                        trajectory_mc path_sampling baseline)
    add_test(NAME cli.${name} COMMAND "${Python3_EXECUTABLE}" -B
             "${conjkit_root}/tests/${name}_cli.py" $<TARGET_FILE:conjkit_cli>)
    list(APPEND cli_tests cli.${name})
  endforeach()
  set_tests_properties(${cli_tests} PROPERTIES
    LABELS "cli;review_regression"
    WORKING_DIRECTORY "${PROJECT_BINARY_DIR}")
endif()
