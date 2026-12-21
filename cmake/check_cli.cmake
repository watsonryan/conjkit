## @file check_cli.cmake
# @brief Keep command implementations private and stop new uses of private library headers.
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

  # The commands still reach these private library headers. The list only shrinks. Remove
  # an entry when its include is replaced by an installed <conjkit/...> interface.
  set(frozen
    "fleet/index.cpp=study/fleet_minima.hpp"
    "fleet/screening.cpp=study/pair_geometry.hpp"
    "geometry/closest.cpp=study/closest.hpp"
    "geometry/closest.cpp=study/pair_geometry.hpp"
    "geometry/inspect.cpp=study/pair_geometry.hpp"
    "inputs/ocm.cpp=core/frozen_rotation.hpp"
    "probability/pc.cpp=study/pair_geometry.hpp"
    "viewer/visual_data.cpp=study/pair_geometry.hpp")
  # Host adapters and generated resources belong to the application.
  set(host "${PROJECT_SOURCE_DIR}/io/case_io" "${CMAKE_CURRENT_BINARY_DIR}/generated")
  set(used "")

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
      set(written "${name}")
      if(EXISTS "${root}/${family}/${name}")
        get_filename_component(path "${name}" ABSOLUTE BASE_DIR "${root}/${family}")
        file(RELATIVE_PATH name "${root}" "${path}")
      endif()
      cmake_path(NORMAL_PATH name)
      if(NOT name IN_LIST files)
        if(match MATCHES "^<")
          continue() # Installed conjkit interface, standard library or parser.
        endif()
        # A quoted name outside the application resolves from the including directory,
        # a host adapter or the private library directory still on the include path.
        set(found "")
        foreach(base IN ITEMS "${root}/${family}" ${host} "${PROJECT_SOURCE_DIR}/study")
          if(NOT found AND EXISTS "${base}/${written}")
            get_filename_component(found "${written}" ABSOLUTE BASE_DIR "${base}")
          endif()
        endforeach()
        if(NOT found)
          message(FATAL_ERROR "CLI dependency violation: ${file} has an unresolved include ${line}")
        endif()
        get_filename_component(dir "${found}" DIRECTORY)
        if(dir IN_LIST host)
          continue()
        endif()
        file(RELATIVE_PATH private "${PROJECT_SOURCE_DIR}" "${found}")
        if(NOT "${file}=${private}" IN_LIST frozen)
          message(FATAL_ERROR "CLI dependency violation: ${file} cannot include the private "
                              "library header ${private}. Use an installed <conjkit/...> header.")
        endif()
        list(APPEND used "${file}=${private}")
        continue()
      endif()
      get_filename_component(owner "${name}" DIRECTORY)
      if(name MATCHES "\\.cpp$" OR (NOT owner STREQUAL family AND NOT name IN_LIST allow_${family}))
        message(FATAL_ERROR "CLI dependency violation: ${file} cannot include ${name}")
      endif()
    endforeach()
  endforeach()
  foreach(entry IN LISTS frozen)
    if(NOT entry IN_LIST used)
      message(FATAL_ERROR "Remove ${entry} from the frozen private includes in check_cli.cmake")
    endif()
  endforeach()
  list(LENGTH frozen count)
  message(STATUS "Verified CLI command dependencies with ${count} frozen private includes")
endfunction()

conjkit_check_cli()
