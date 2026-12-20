## @file portable.cmake
# @brief Run the redistributable numerical checks without local archives or parser packages.
# @author Watson
cmake_minimum_required(VERSION 3.23)
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_LIST_DIR}/../validation/portable.py"
          --sweep "${SWEEP}" --planes "${PLANES}" --output "${OUTPUT}"
          --compiler "${COMPILER}" --version "${VERSION}"
  COMMAND_ERROR_IS_FATAL ANY)
