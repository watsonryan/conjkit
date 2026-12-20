## @file review_scope.cmake
# @brief Register installed API regressions for physical scope and numerical comparisons.
# @author Watson
add_executable(test_scope_141560e tests/scope_141560e.cpp)
target_link_libraries(test_scope_141560e PRIVATE conjkit::ground conjkit::ephemeris_pc
                                                conjkit::elrod)
conjkit_configure_target(test_scope_141560e)
add_test(NAME conjkit.scope_141560e COMMAND test_scope_141560e
         "${CMAKE_CURRENT_SOURCE_DIR}/examples/synthetic.cdm")
set_tests_properties(conjkit.scope_141560e conjkit.evidence conjkit.sequence conjkit.bfmc
                     conjkit.multistep conjkit.rates conjkit.ephemeris_pc
                     PROPERTIES LABELS review_regression)
find_package(Python3 3.9 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME f9.edges COMMAND "${Python3_EXECUTABLE}" -B
           "${CMAKE_CURRENT_SOURCE_DIR}/tests/plane_edges.py" $<TARGET_FILE:test_scope_141560e>)
  set_tests_properties(f9.edges PROPERTIES LABELS review_regression)
endif()
