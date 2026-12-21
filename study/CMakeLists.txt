## @file CMakeLists.txt
# @brief Build the method catalog, message analysis, ground replay and study services.
# @author Watson
# The published description of each method sits above the kernels it names.
conjkit_component(catalog SOURCES catalog.cpp LINKS conjkit::methods)
conjkit_component(analysis SOURCES analysis.cpp
                  LINKS conjkit::io conjkit::encounter conjkit::pc conjkit::reporting
                  TEST_ARGS "${PROJECT_SOURCE_DIR}/examples/synthetic.cdm")
conjkit_component(ground SOURCES ground.cpp
                  LINKS conjkit::orbital_rescreen conjkit::cdm_multistep conjkit::analysis
                        conjkit::history conjkit::audit
                  TEST_ARGS "${PROJECT_SOURCE_DIR}/examples/synthetic.cdm")
conjkit_component(study
                  SOURCES preparation.cpp adapters.cpp comparison.cpp execution.cpp fleet_minima.cpp
                          pair_geometry.cpp pair_screen.cpp trajectory_mc.cpp
                  HEADERS include/conjkit/adapters.hpp include/conjkit/fleet_minima.hpp
                          include/conjkit/pair_geometry.hpp include/conjkit/pair_screen.hpp
                          include/conjkit/trajectory_mc.hpp
                  LINKS conjkit::orbital_fleet conjkit::ephemeris_pc conjkit::methods
                        conjkit::multistep conjkit::diagnostics conjkit::credibility
                        conjkit::evidence conjkit::catalog
                  TEST_LABELS review_regression study)
