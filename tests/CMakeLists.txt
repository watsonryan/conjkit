## @file CMakeLists.txt
# @brief Register regressions that span several components.
# @author Watson
# A test that reproduces an acceptance case of the 141560e review carries the case ID as a
# label, so ctest -L selects it by that ID.
set(cdm "${PROJECT_SOURCE_DIR}/examples/synthetic.cdm")

# Partitioned screening against the exhaustive full-history oracle.
conjkit_test(conjkit.tiles.exact TARGET test_tiles SOURCE tiles.cpp
             LINKS conjkit::screening conjkit::io ARGS --exact
             LABELS review_regression scale.exact)
conjkit_test(conjkit.tiles.shards TARGET test_tiles ARGS --shards
             LABELS review_regression scale.shards)
foreach(name IN ITEMS transition sphere_checks)
  conjkit_test(conjkit.${name} SOURCE ${name}.cpp
               LINKS conjkit::screening conjkit::io LABELS review_regression)
endforeach()
conjkit_test(conjkit.trajectory_consumers SOURCE trajectory_consumers.cpp
             LINKS conjkit::screening conjkit::io)

# Ground replay of one decoded message.
conjkit_test(conjkit.grid SOURCE grid.cpp LINKS conjkit::study ARGS "${cdm}"
             LABELS review_regression f4.grid)
conjkit_test(conjkit.revisions_141560e SOURCE revisions_141560e.cpp LINKS conjkit::study
             ARGS "${cdm}" LABELS review_regression)
conjkit_test(conjkit.replay_linkage TARGET test_units_141560e SOURCE units_141560e.cpp
             LINKS conjkit::study ARGS "${cdm}" LABELS review_regression f5.link)
conjkit_test(conjkit.preparation_scaling TARGET test_preparation_141560e
             SOURCE preparation_141560e.cpp LINKS conjkit::study ARGS "${cdm}"
             LABELS review_regression scale.preparation)

# Physical scope and numerical comparisons through the installed interfaces.
conjkit_test(conjkit.scope_141560e SOURCE scope_141560e.cpp
             LINKS conjkit::study ARGS "${cdm}"
             LABELS review_regression)
find_package(Python3 3.9 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME conjkit.plane_edges COMMAND "${Python3_EXECUTABLE}" -B
           "${CMAKE_CURRENT_SOURCE_DIR}/plane_edges.py" $<TARGET_FILE:test_scope_141560e>)
  set_tests_properties(conjkit.plane_edges PROPERTIES LABELS "review_regression;f9.edges")
endif()
conjkit_test(conjkit.probability SOURCE probability.cpp LINKS conjkit::probability)
conjkit_test(conjkit.error_names SOURCE error_names.cpp
             LINKS conjkit::study)
if(Python3_Interpreter_FOUND)
  add_test(NAME conjkit.doc_links COMMAND "${Python3_EXECUTABLE}" -B
           "${CMAKE_CURRENT_SOURCE_DIR}/doc_links.py")
  add_test(NAME conjkit.coverage_report COMMAND "${Python3_EXECUTABLE}" -B
           "${CMAKE_CURRENT_SOURCE_DIR}/coverage_report.py")
  if(CONJKIT_BUILD_CLI)
    # The published inventory describes the CLI preset, which registers every test.
    add_test(NAME cli.test_inventory COMMAND "${Python3_EXECUTABLE}" -B
             "${CMAKE_CURRENT_SOURCE_DIR}/test_inventory.py" "${PROJECT_BINARY_DIR}"
             "${CMAKE_CTEST_COMMAND}")
    set_tests_properties(cli.test_inventory PROPERTIES LABELS cli)
  endif()
endif()

# Study services.
conjkit_test(study.native TARGET test_study_native SOURCE study/native.cpp LINKS conjkit::study
             LABELS study)
conjkit_test(study.pair_screen SOURCE pair_screen.cpp LINKS conjkit::study
             LABELS study review_regression)
conjkit_test(study.pair_geometry SOURCE pair_geometry.cpp LINKS conjkit::study LABELS study)
conjkit_test(study.fleet_search SOURCE fleet_search.cpp LINKS conjkit::study LABELS study)
conjkit_test(study.reasons TARGET test_study_reasons SOURCE study/reasons.cpp LINKS conjkit::study
             LABELS study)
conjkit_test(study.fleet_minima SOURCE study/fleet_minima.cpp LINKS conjkit::study
             LABELS study review_regression)
conjkit_test(study.adapters SOURCE study/adapters.cpp LINKS conjkit::study
             LABELS review_regression study registry.coverage)
conjkit_test(study.policy TARGET test_study_policy SOURCE study/policy.cpp LINKS conjkit::study
             LABELS review_regression study)
