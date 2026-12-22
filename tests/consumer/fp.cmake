## @file fp.cmake
# @brief Check both compiled and header-only validators against caller optimizations.
# @author Watson
if(CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$")
  add_executable(installed_fast_math fp_driver.cpp fast_math.cpp)
  target_link_libraries(installed_fast_math PRIVATE conjkit::probability)
  set_source_files_properties(fast_math.cpp PROPERTIES COMPILE_OPTIONS -ffast-math)
  add_test(NAME installed.fast_math COMMAND installed_fast_math)

  # A failure unrelated to the inline arithmetic guard must not pass the check.
  foreach(mode IN ITEMS fast-math finite-math-only)
    try_compile(accepted "${CMAKE_CURRENT_BINARY_DIR}/probe-${mode}"
        SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/fp_driver.cpp"
                "${CMAKE_CURRENT_SOURCE_DIR}/fast_math.cpp"
        COMPILE_DEFINITIONS "-f${mode}"
        LINK_LIBRARIES conjkit::probability
        OUTPUT_VARIABLE diagnostic)
    if(accepted OR NOT diagnostic MATCHES "Conjkit measurements require strict floating point")
      message(FATAL_ERROR "Expected a measurement diagnostic under -f${mode}.\n${diagnostic}")
    endif()
  endforeach()
endif()
