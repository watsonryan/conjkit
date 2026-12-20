## @file verify_octave.cmake
# @brief Run the two local Octave profiles or compare a previously verified capture pair.
# @author Watson
cmake_minimum_required(VERSION 3.23)
if("$ENV{HANDOFF}" STREQUAL "" OR "$ENV{CARA}" STREQUAL "")
  message(FATAL_ERROR "Set HANDOFF and CARA as described in validation/engine.md")
endif()
if(NOT "$ENV{CONJKIT_OCTAVE_STUDY}" STREQUAL "" AND "$ENV{CONJKIT_OCTAVE_DATATYPES}" STREQUAL "")
  set(source --captures "$ENV{CONJKIT_OCTAVE_STUDY}")
elseif("$ENV{CONJKIT_OCTAVE_STUDY}" STREQUAL "" AND NOT "$ENV{CONJKIT_OCTAVE_DATATYPES}" STREQUAL "")
  set(source --datatypes "$ENV{CONJKIT_OCTAVE_DATATYPES}")
else()
  message(FATAL_ERROR "Set exactly one of CONJKIT_OCTAVE_DATATYPES or CONJKIT_OCTAVE_STUDY")
endif()
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_LIST_DIR}/../validation/octave_study.py"
    --driver "${DRIVER}" --output "${OUTPUT}" --handoff "$ENV{HANDOFF}" --cara "$ENV{CARA}" ${source}
  RESULT_VARIABLE status)
if(NOT status STREQUAL "0")
  message(FATAL_ERROR "Octave comparison returned ${status}. See the per-profile summary above.")
endif()
