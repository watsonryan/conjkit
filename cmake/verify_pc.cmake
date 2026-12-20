## @file verify_pc.cmake
# @brief Execute an explicit offline Pc2D check against locally supplied reference data.
# @author Watson
cmake_minimum_required(VERSION 3.23)
if(NOT SCOPE MATCHES "^(numerics|release)$" OR NOT EXISTS "${DRIVER}" OR NOT OUTPUT)
  message(FATAL_ERROR "Use the conjkit_verify_numerics or conjkit_verify_release build target")
endif()
if("$ENV{HANDOFF}" STREQUAL "" OR "$ENV{CARA}" STREQUAL "")
  message(FATAL_ERROR "Set HANDOFF and CARA to absolute local paths as described in validation/release.md")
endif()
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
set(options)
if(SCOPE STREQUAL "numerics")
  list(APPEND options --numerics-only)
else()
  if("$ENV{CONJKIT_MATLAB_CAPTURE}" STREQUAL "")
    list(APPEND options --cara "$ENV{CARA}")
  else()
    list(APPEND options --capture "$ENV{CONJKIT_MATLAB_CAPTURE}")
  endif()
  if(NOT "$ENV{CONJKIT_OCTAVE_CAPTURE}" STREQUAL "")
    list(APPEND options --octave-capture "$ENV{CONJKIT_OCTAVE_CAPTURE}")
  endif()
endif()
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_LIST_DIR}/../validation/release.py"
    --driver "${DRIVER}" --output "${OUTPUT}" --handoff "$ENV{HANDOFF}"
    --fixtures "$ENV{CARA}/DataFiles/PcTestCaseCDMs" ${options}
  RESULT_VARIABLE status)
if(NOT status STREQUAL "0")
  message(FATAL_ERROR "Pc2D ${SCOPE} check failed (exit ${status}). See the preceding report.")
endif()
