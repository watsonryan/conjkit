## @file check_flight.cmake
# @brief Audit unresolved symbols in the flight reporting archive.
# @author Watson
# Inspect the unlinked library so the test runner cannot hide extra dependencies.
cmake_minimum_required(VERSION 3.23)
execute_process(COMMAND "${NM}" -u -j "${ARCHIVE}"
                OUTPUT_VARIABLE output COMMAND_ERROR_IS_FATAL ANY)
set(allowed
    memcpy memmove memset memcmp bzero __bzero
    __memcpy_chk __memmove_chk __memset_chk
    __stack_chk_guard __stack_chk_fail __stack_chk_fail_local
    __assert_fail __assert_rtn abort _GLOBAL_OFFSET_TABLE_)
string(REPLACE "\n" ";" lines "${output}")
foreach(symbol IN LISTS lines)
  string(STRIP "${symbol}" symbol)
  if(symbol STREQUAL "" OR symbol MATCHES ":$")
    continue() # Empty line or archive member name
  endif()
  if(MACHO)
    string(REGEX REPLACE "^_" "" symbol "${symbol}")
  endif()
  if(UBSAN AND symbol MATCHES "^__ubsan_handle_")
    continue()
  endif()
  if(NOT symbol IN_LIST allowed)
    message(FATAL_ERROR "Unexpected flight dependency in ${ARCHIVE}: ${symbol}")
  endif()
endforeach()
