## @file check_trace.cmake
# @brief Compare all fixed reporting trace bytes across software or a captured target run.
# @author Watson
cmake_minimum_required(VERSION 3.23)
if(DEFINED CAPTURE AND NOT CAPTURE STREQUAL "")
  file(READ "${CAPTURE}" output)
elseif(DEFINED DRIVER)
  execute_process(COMMAND "${DRIVER}" OUTPUT_VARIABLE output COMMAND_ERROR_IS_FATAL ANY)
else()
  message(FATAL_ERROR "Provide a test_bounded driver or a complete target capture")
endif()
string(REPLACE "\r\n" "\n" output "${output}")
string(REGEX REPLACE "[0-9]+ checks, 0 failures\n$" "" payload "${output}")
string(SHA256 identity "${payload}")
if(NOT identity STREQUAL "c1d16a90cd55535da17158ce1148e65cd46279518cf320a0870585a7d94d234f")
  message(FATAL_ERROR "Incomplete, altered or failed reporting replay. Received ${identity}")
endif()
message(STATUS "Verified all 70 reporting trace records")
