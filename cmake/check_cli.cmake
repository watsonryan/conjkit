## @file check_cli.cmake
# @brief Keep command implementations private and trajectory readers independent of commands.
# @author Watson

## @brief Check direct includes across CLI directories, including those in private headers.
function(conjkit_check_cli)
  # Each family can use its own headers and the interfaces listed here.
  set(readers inputs/trajectory.hpp inputs/types.hpp inputs/identity.hpp)
  set(pair_reports screening/options.hpp screening/report.hpp)
  set(allow_inputs "")
  set(allow_study "")
  set(allow_common screening/screen.hpp)
  set(allow_geometry ${readers} ${pair_reports})
  set(allow_messages ${readers} ${pair_reports} screening/screen.hpp viewer/viewer.hpp)
  set(allow_probability ${readers} screening/options.hpp viewer/viewer.hpp)
  set(allow_screening ${readers} probability/pc.hpp probability/trajectory_mc.hpp viewer/viewer.hpp)
  set(allow_fleet ${readers} ${pair_reports} common/commands.hpp benchmark/comparison.hpp)
  set(allow_benchmark ${readers} fleet/event.hpp fleet/settings.hpp fleet/report.hpp)
  set(allow_viewer fleet/report.hpp study/reports.hpp screening/report.hpp)

  # Scan headers as well as sources. Only main dispatches all families.
  set(root "${CMAKE_CURRENT_SOURCE_DIR}")
  file(GLOB_RECURSE files RELATIVE "${root}" "${root}/*.cpp" "${root}/*.hpp")
  foreach(file IN LISTS files)
    get_filename_component(family "${file}" DIRECTORY)
    if(file STREQUAL "main.cpp")
      continue()
    elseif(NOT DEFINED allow_${family})
      message(FATAL_ERROR "Assign ${file} to a CLI command family")
    endif()
    file(STRINGS "${root}/${file}" directives REGEX "^[ \t]*#[ \t]*include[ \t]*[<\"]")
    foreach(line IN LISTS directives)
      string(REGEX MATCH "[<\"]([^>\"]+)[>\"]" match "${line}")
      set(name "${CMAKE_MATCH_1}")
      if(EXISTS "${root}/${family}/${name}")
        get_filename_component(path "${name}" ABSOLUTE BASE_DIR "${root}/${family}")
        file(RELATIVE_PATH name "${root}" "${path}")
      endif()
      cmake_path(NORMAL_PATH name)
      if(NOT name IN_LIST files)
        continue() # Library, generated resource or external header.
      endif()
      get_filename_component(owner "${name}" DIRECTORY)
      if(name MATCHES "\\.cpp$" OR (NOT owner STREQUAL family AND NOT name IN_LIST allow_${family}))
        message(FATAL_ERROR "CLI dependency violation: ${file} cannot include ${name}")
      endif()
    endforeach()
  endforeach()
  message(STATUS "Verified CLI command dependencies")
endfunction()

conjkit_check_cli()
