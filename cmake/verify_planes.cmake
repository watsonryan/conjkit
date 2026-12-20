## @file verify_planes.cmake
# @brief Run the independent Gaussian region comparisons without bundled external data.
# @author Watson
cmake_minimum_required(VERSION 3.23)
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
file(MAKE_DIRECTORY "${OUTPUT}")
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_LIST_DIR}/../validation/planes.py"
    "${DRIVER}" "${OUTPUT}/planes-synthetic.json" --synthetic
  COMMAND_ERROR_IS_FATAL ANY)
if(NOT "$ENV{HANDOFF}" STREQUAL "" AND NOT "$ENV{CARA}" STREQUAL "")
  execute_process(
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_LIST_DIR}/../validation/planes.py"
      "${DRIVER}" "${OUTPUT}/planes-cdm.json"
      --handoff "$ENV{HANDOFF}" --fixtures "$ENV{CARA}/DataFiles/PcTestCaseCDMs"
    COMMAND_ERROR_IS_FATAL ANY)
elseif(NOT "$ENV{HANDOFF}" STREQUAL "" OR NOT "$ENV{CARA}" STREQUAL "")
  message(FATAL_ERROR "Set both HANDOFF and CARA for the external corpus")
else()
  message(STATUS "Synthetic comparison complete. External corpus was not requested.")
endif()
