## @file CMakeLists.txt
# @brief Build and install the standalone conjkit libraries and tests.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit VERSION 0.4.0 LANGUAGES CXX)

if(PROJECT_IS_TOP_LEVEL)
  include(CTest)
  # Keep every executable in the project build directory, whichever directory defines it.
  if(NOT DEFINED CMAKE_RUNTIME_OUTPUT_DIRECTORY)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
  endif()
endif()
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
option(CONJKIT_VALIDATION "Build optional plane and orbital validation drivers" OFF)
option(CONJKIT_FLIGHT "Build without exceptions or RTTI and audit the reporting archive" OFF)
option(CONJKIT_BUILD_CLI "Build the host study CLI and resolve its parser dependencies" OFF)
option(CONJKIT_BUILD_ASTRO "Build and install the Astroforces trajectory adapter" OFF)
if(CONJKIT_FLIGHT AND CONJKIT_BUILD_ASTRO)
  message(FATAL_ERROR "CONJKIT_BUILD_ASTRO requires the full ground profile")
endif()
if(CONJKIT_FLIGHT AND CONJKIT_BUILD_CLI)
  message(FATAL_ERROR "CONJKIT_BUILD_CLI requires the full ground profile")
endif()
option(CONJKIT_UBSAN "Instrument conjkit with the undefined behavior sanitizer" OFF)
option(CONJKIT_FUZZ "Build a libFuzzer target for each decoder, which needs Clang" OFF)
set(CONJKIT_CLANG_TIDY "" CACHE STRING
    "clang-tidy command that checks each source it is applied to, empty to skip")
# Off by default, so a newer compiler with a new warning still builds a release. The
# presets turn it on for development and continuous integration.
option(CONJKIT_WARNINGS_AS_ERRORS "Treat compiler warnings in conjkit sources as errors" OFF)
include(cmake/components.cmake)

# Each directory assigns its components to installed archives and registers focused tests.
# cmake/check_domains.cmake checks dependencies independently of registration order.
add_subdirectory(core)
add_subdirectory(assessment)
conjkit_domain(core conjkit::types conjkit::reporting)
if(NOT CONJKIT_FLIGHT)
  add_subdirectory(encounter)
  add_subdirectory(trajectory)
  add_subdirectory(io)
  add_subdirectory(probability)
  add_subdirectory(screening)
  add_subdirectory(study)
  if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
    add_subdirectory(tests)
    add_subdirectory(fuzz)
  endif()
  if(CONJKIT_VALIDATION)
    add_subdirectory(validation)
  endif()
endif()

# Every component is registered. Link each archive to the archives its components use.
conjkit_link_libraries()

if(CONJKIT_BUILD_CLI)
  add_subdirectory(apps/conjkit)
endif()
if(CONJKIT_BUILD_ASTRO)
  add_subdirectory(adapters/astro)
endif()

get_property(conjkit_install GLOBAL PROPERTY CONJKIT_INSTALL)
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
# Keep ordinary Conjkit consumers independent of the optional dynamics libraries.
if(CONJKIT_BUILD_ASTRO)
  install(TARGETS conjkit_astro EXPORT conjkitAstroTargets
          ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
          FILE_SET HEADERS DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
  install(EXPORT conjkitAstroTargets NAMESPACE conjkit:: DESTINATION "${conjkit_package_dir}")
endif()
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/conjkitConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/conjkitConfigVersion.cmake"
        DESTINATION "${conjkit_package_dir}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/conjkit")
