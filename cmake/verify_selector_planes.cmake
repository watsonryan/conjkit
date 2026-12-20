## @file verify_selector_planes.cmake
# @brief Check both automatic density settings against independent Decimal disk masses.
# @author Watson
cmake_minimum_required(VERSION 3.23)
if("$ENV{HANDOFF}" STREQUAL "" OR "$ENV{CARA}" STREQUAL "")
  message(FATAL_ERROR "Set HANDOFF and CARA as described in validation/engine.md")
endif()
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
file(MAKE_DIRECTORY "${OUTPUT}")
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_LIST_DIR}/../validation/selector_planes.py"
    --driver "${DRIVER}" --output "${OUTPUT}/selector-planes.json"
    --handoff "$ENV{HANDOFF}" --fixtures "$ENV{CARA}/DataFiles/PcTestCaseCDMs"
  COMMAND_ERROR_IS_FATAL ANY)
