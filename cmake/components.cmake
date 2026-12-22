## @file components.cmake
# @brief Build one installed archive per domain from checked components, with their tests.
# @author Watson

## @brief Repository root. Private headers are included by their path from this directory.
cmake_path(SET conjkit_source_root NORMALIZE "${CMAKE_CURRENT_LIST_DIR}/..")

## @brief Apply strict floating point and configuration flags to one local target.
function(conjkit_configure_target target)
  set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)
  if(CONJKIT_CLANG_TIDY)
    # The checks and the sources they cover are in .clang-tidy at the repository root.
    set_target_properties(${target} PROPERTIES CXX_CLANG_TIDY "${CONJKIT_CLANG_TIDY}")
  endif()
  if(CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
    target_compile_options(${target} PRIVATE
      -Wall -Wextra -Wpedantic -Wshadow -Wfloat-conversion -fno-fast-math -ffp-contract=off)
    # Instrumentation changes what the optimizer can prove, and a compiler then reports
    # warnings that are false. A sanitizer build keeps its warnings without failing on them.
    if(CONJKIT_WARNINGS_AS_ERRORS AND NOT CONJKIT_UBSAN
       AND NOT "${CMAKE_CXX_FLAGS} $ENV{CXXFLAGS}" MATCHES "-fsanitize")
      target_compile_options(${target} PRIVATE -Werror)
    endif()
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

## @brief Create the one installed archive of a domain, the first time a component names it.
# @param name Exported component name. The target is conjkit_<name>.
function(conjkit_domain_library name)
  if(TARGET conjkit_${name})
    return()
  endif()
  add_library(conjkit_${name} STATIC)
  add_library(conjkit::${name} ALIAS conjkit_${name})
  set_target_properties(conjkit_${name} PROPERTIES EXPORT_NAME ${name})
  target_link_libraries(conjkit_${name} PUBLIC conjkit::types)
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
    # The static checks cover shipped sources. A test compiles without them.
    set_target_properties(${arg_TARGET} PROPERTIES CXX_CLANG_TIDY "")
    if(CONJKIT_UBSAN)
      # A test of header-only code links no instrumented archive to bring in the runtime.
      target_link_options(${arg_TARGET} PRIVATE -fsanitize=undefined,float-divide-by-zero)
    endif()
  endif()
  add_test(NAME ${name} COMMAND ${arg_TARGET} ${arg_ARGS})
  if(arg_LABELS)
    set_tests_properties(${name} PROPERTIES LABELS "${arg_LABELS}")
  endif()
endfunction()

## @brief Add one component to the archive of its domain and register its focused test.
# @details A component is the unit of the dependency check: one public header, its sources
# and the components it may use. It is not a target. Consumers link the domain archive.
# @param name Component with the header include/conjkit/<name>.hpp and the test tests/<name>.cpp.
# Options: LIBRARY archive name, by default the name of the calling directory. SOURCES and
# extra installed HEADERS relative to the calling directory, or ONLY_HEADERS in place of the
# default header. LINKS names the components this one uses. NO_TEST omits the focused test.
# TEST_LINKS names installed targets for the test in place of the component's own archive,
# with TEST_ARGS and TEST_LABELS.
function(conjkit_component name)
  cmake_parse_arguments(arg "NO_TEST" "LIBRARY"
    "SOURCES;HEADERS;ONLY_HEADERS;LINKS;TEST_LINKS;TEST_ARGS;TEST_LABELS" ${ARGN})
  if(NOT arg_LIBRARY)
    cmake_path(GET CMAKE_CURRENT_SOURCE_DIR FILENAME arg_LIBRARY)
  endif()
  conjkit_domain_library(${arg_LIBRARY})
  set(headers include/conjkit/${name}.hpp ${arg_HEADERS})
  if(arg_ONLY_HEADERS)
    set(headers ${arg_ONLY_HEADERS})
  endif()
  target_sources(conjkit_${arg_LIBRARY} PRIVATE ${arg_SOURCES})
  target_sources(conjkit_${arg_LIBRARY} PUBLIC FILE_SET HEADERS BASE_DIRS include
                 FILES ${headers})

  # Record what the dependency check needs, since a component has no target of its own.
  set(files "")
  foreach(file IN LISTS arg_SOURCES)
    cmake_path(ABSOLUTE_PATH file BASE_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" NORMALIZE)
    list(APPEND files "${file}")
  endforeach()
  set(public "")
  foreach(file IN LISTS headers)
    cmake_path(ABSOLUTE_PATH file BASE_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" NORMALIZE)
    list(APPEND public "${file}")
  endforeach()
  list(TRANSFORM arg_LINKS REPLACE "^conjkit::" "")
  set_property(GLOBAL APPEND PROPERTY CONJKIT_COMPONENTS ${name})
  set_property(GLOBAL PROPERTY CONJKIT_${name}_LIBRARY ${arg_LIBRARY})
  set_property(GLOBAL PROPERTY CONJKIT_${name}_SOURCES ${files})
  set_property(GLOBAL PROPERTY CONJKIT_${name}_HEADERS ${public})
  set_property(GLOBAL PROPERTY CONJKIT_${name}_LINKS ${arg_LINKS})

  if(arg_NO_TEST)
    return()
  endif()
  if(NOT arg_TEST_LINKS)
    set(arg_TEST_LINKS conjkit::${arg_LIBRARY})
  endif()
  conjkit_test(conjkit.${name} SOURCE "${PROJECT_SOURCE_DIR}/tests/${name}.cpp"
               LINKS ${arg_TEST_LINKS} ARGS ${arg_TEST_ARGS} LABELS ${arg_TEST_LABELS})
endfunction()

## @brief Link each archive to the archives that hold the components its own components use.
# @details Call once after every directory has registered its components. A component may
# name one that a later directory registers, so the links cannot be resolved earlier.
function(conjkit_link_libraries)
  get_property(components GLOBAL PROPERTY CONJKIT_COMPONENTS)
  foreach(component IN LISTS components)
    get_property(library GLOBAL PROPERTY CONJKIT_${component}_LIBRARY)
    get_property(links GLOBAL PROPERTY CONJKIT_${component}_LINKS)
    foreach(link IN LISTS links)
      if(link STREQUAL "types")
        continue() # Every archive already links the shared types.
      endif()
      get_property(other GLOBAL PROPERTY CONJKIT_${link}_LIBRARY)
      if(NOT other)
        message(FATAL_ERROR "Component ${component} uses the unknown component ${link}")
      endif()
      if(NOT other STREQUAL library AND NOT other IN_LIST linked_${library})
        target_link_libraries(conjkit_${library} PUBLIC conjkit::${other})
        list(APPEND linked_${library} ${other})
      endif()
    endforeach()
  endforeach()
endfunction()

## @brief Expose a named group of installed targets as one installable interface target.
# @param name Exported interface component. Remaining arguments are its members.
function(conjkit_domain name)
  add_library(conjkit_${name} INTERFACE)
  add_library(conjkit::${name} ALIAS conjkit_${name})
  set_target_properties(conjkit_${name} PROPERTIES EXPORT_NAME ${name})
  target_link_libraries(conjkit_${name} INTERFACE ${ARGN})
  conjkit_install_target(conjkit_${name})
endfunction()
