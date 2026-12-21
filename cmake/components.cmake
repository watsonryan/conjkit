## @file components.cmake
# @brief Register installed libraries, their headers and their tests from any directory.
# @author Watson

## @brief Repository root. Private headers are included by their path from this directory.
cmake_path(SET conjkit_source_root NORMALIZE "${CMAKE_CURRENT_LIST_DIR}/..")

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

## @brief Add one target to the installed package, independent of directory order.
function(conjkit_install_target target)
  set_property(GLOBAL APPEND PROPERTY CONJKIT_INSTALL ${target})
endfunction()

## @brief Name an installed library and give it the shared build settings.
# @param name Exported component name. The target is conjkit_<name>.
function(conjkit_library name)
  add_library(conjkit::${name} ALIAS conjkit_${name})
  set_target_properties(conjkit_${name} PROPERTIES EXPORT_NAME ${name})
  conjkit_configure_target(conjkit_${name})
  # A private header is named by its path from the repository root, never through "..".
  target_include_directories(conjkit_${name} PRIVATE "${conjkit_source_root}")
  if(CONJKIT_UBSAN)
    # Executables linking an instrumented static library need the sanitizer runtime.
    target_link_options(conjkit_${name} INTERFACE -fsanitize=undefined,float-divide-by-zero)
  endif()
  conjkit_install_target(conjkit_${name})
endfunction()

## @brief Register one regression in a top-level build with testing enabled.
# @param name CTest name. The executable defaults to test_<last part of the name>.
# Options: SOURCE file, TARGET executable, LINKS libraries, ARGS arguments and LABELS.
# A second test of an existing executable needs only TARGET, ARGS and LABELS.
function(conjkit_test name)
  if(NOT (PROJECT_IS_TOP_LEVEL AND BUILD_TESTING))
    return()
  endif()
  cmake_parse_arguments(arg "" "SOURCE;TARGET" "LINKS;ARGS;LABELS" ${ARGN})
  if(NOT arg_TARGET)
    string(REGEX REPLACE "^.*[.]" "" leaf "${name}")
    set(arg_TARGET test_${leaf})
  endif()
  if(NOT TARGET ${arg_TARGET})
    add_executable(${arg_TARGET} "${arg_SOURCE}")
    target_link_libraries(${arg_TARGET} PRIVATE ${arg_LINKS})
    # Tests name the harness from tests/ and any private header from the repository root.
    target_include_directories(${arg_TARGET} PRIVATE
      "${conjkit_source_root}" "${conjkit_source_root}/tests")
    conjkit_configure_target(${arg_TARGET})
  endif()
  add_test(NAME ${name} COMMAND ${arg_TARGET} ${arg_ARGS})
  if(arg_LABELS)
    set_tests_properties(${name} PROPERTIES LABELS "${arg_LABELS}")
  endif()
endfunction()

## @brief Register a ground library, its installed headers and its focused test.
# @param name Component with the header include/conjkit/<name>.hpp and the test tests/<name>.cpp.
# Options: SOURCES and extra installed HEADERS relative to the calling directory, LINKS,
# and TEST_LINKS in place of the component itself, TEST_ARGS and TEST_LABELS for its test.
function(conjkit_component name)
  cmake_parse_arguments(arg "" "" "SOURCES;HEADERS;LINKS;TEST_LINKS;TEST_ARGS;TEST_LABELS" ${ARGN})
  add_library(conjkit_${name} STATIC ${arg_SOURCES})
  target_sources(conjkit_${name} PUBLIC FILE_SET HEADERS BASE_DIRS include
                 FILES include/conjkit/${name}.hpp ${arg_HEADERS})
  target_link_libraries(conjkit_${name} PUBLIC conjkit::types ${arg_LINKS})
  conjkit_library(${name})
  if(NOT arg_TEST_LINKS)
    set(arg_TEST_LINKS conjkit_${name})
  endif()
  conjkit_test(conjkit.${name} SOURCE "${PROJECT_SOURCE_DIR}/tests/${name}.cpp"
               LINKS ${arg_TEST_LINKS} ARGS ${arg_TEST_ARGS} LABELS ${arg_TEST_LABELS})
endfunction()

## @brief Register an installed adapter between decoded messages and numerical components.
# @param name Component built from one source with one installed header.
# @param source Source file relative to the calling directory.
# @param header Installed header relative to the calling directory.
function(conjkit_adapter name source header)
  add_library(conjkit_${name} STATIC ${source})
  target_sources(conjkit_${name} PUBLIC FILE_SET HEADERS BASE_DIRS include FILES ${header})
  target_link_libraries(conjkit_${name} PUBLIC ${ARGN})
  conjkit_library(${name})
endfunction()

## @brief Expose a named domain as an installable group of independently usable targets.
# @param name Exported interface component. Remaining arguments are its members.
function(conjkit_domain name)
  add_library(conjkit_${name} INTERFACE)
  add_library(conjkit::${name} ALIAS conjkit_${name})
  set_target_properties(conjkit_${name} PROPERTIES EXPORT_NAME ${name})
  target_link_libraries(conjkit_${name} INTERFACE ${ARGN})
  conjkit_install_target(conjkit_${name})
endfunction()
