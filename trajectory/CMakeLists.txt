## @file CMakeLists.txt
# @brief Build trajectory normalization and check a client that links nothing else.
# @author Watson
# Mixed-source tests use the adapter. The native client links only trajectory.
conjkit_component(trajectory SOURCES normalization.cpp transition.cpp interpolation.cpp
                  HEADERS include/conjkit/trajectory/states.hpp
                          include/conjkit/trajectory/covariance.hpp
                  LINKS conjkit::digest TEST_LINKS conjkit::oem_trajectory)
conjkit_test(trajectory.native_client
             SOURCE "${PROJECT_SOURCE_DIR}/examples/native_trajectories/trajectory.cpp"
             LINKS conjkit::trajectory)
