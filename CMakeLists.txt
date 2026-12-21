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
if(CONJKIT_FLIGHT AND CONJKIT_BUILD_CLI)
  message(FATAL_ERROR "CONJKIT_BUILD_CLI requires the full ground profile")
endif()
option(CONJKIT_UBSAN "Instrument conjkit with the undefined behavior sanitizer" OFF)
include(cmake/components.cmake)

# Each directory declares its own libraries and focused tests. The order here is free.
# cmake/check_domains.cmake decides which components may depend on which.
add_subdirectory(core)
add_subdirectory(assessment)
conjkit_domain(core conjkit::types conjkit::reporting)
if(NOT CONJKIT_FLIGHT)
  add_subdirectory(trajectory)
  add_subdirectory(io)
  add_subdirectory(probability)
  add_subdirectory(screening)
  add_subdirectory(study)
  if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
    add_subdirectory(tests)
  endif()
  if(CONJKIT_VALIDATION)
    add_subdirectory(validation)
  endif()
endif()

if(CONJKIT_BUILD_CLI)
  include(cmake/dependencies.cmake)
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

  add_subdirectory(apps/conjkit)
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
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/conjkitConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/conjkitConfigVersion.cmake"
        DESTINATION "${conjkit_package_dir}")
install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/conjkit")
