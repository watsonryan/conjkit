## @file CMakeLists.txt
# @brief Build the restricted reporting library and the ground assessment and evidence components.
# @author Watson
add_library(conjkit_reporting STATIC reporting/near_earth.cpp)
target_sources(conjkit_reporting PUBLIC FILE_SET HEADERS BASE_DIRS include FILES
  include/conjkit/reporting/near_earth.hpp
  include/conjkit/reporting/bounded.hpp)
target_link_libraries(conjkit_reporting PUBLIC conjkit::types)
conjkit_library(reporting)

foreach(test IN ITEMS contracts reporting bounded)
  conjkit_test(conjkit.${test} SOURCE "${PROJECT_SOURCE_DIR}/tests/reporting/test_${test}.cpp"
               LINKS conjkit::reporting)
endforeach()
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  add_test(NAME conjkit.trace COMMAND ${CMAKE_COMMAND}
    "-DDRIVER=$<TARGET_FILE:test_bounded>" -P "${PROJECT_SOURCE_DIR}/cmake/check_trace.cmake")
  add_test(NAME conjkit.profile_digest COMMAND ${CMAKE_COMMAND}
    -P "${PROJECT_SOURCE_DIR}/cmake/check_profile.cmake")
  if(CONJKIT_FLIGHT)
    target_compile_options(conjkit_reporting PRIVATE -fstack-usage)
    if(APPLE)
      target_link_options(test_bounded PRIVATE "LINKER:-map,${CMAKE_CURRENT_BINARY_DIR}/bounded.map")
    else()
      target_link_options(test_bounded PRIVATE "LINKER:-Map=${CMAKE_CURRENT_BINARY_DIR}/bounded.map")
    endif()
    set(CONJKIT_FRAME_LIMIT "" CACHE STRING "Optional limit on a single compiled frame in bytes")
    add_test(NAME conjkit.resources COMMAND ${CMAKE_COMMAND}
      "-DBUILD=${CMAKE_CURRENT_BINARY_DIR}" "-DLIMIT=${CONJKIT_FRAME_LIMIT}"
      -P "${PROJECT_SOURCE_DIR}/cmake/check_resources.cmake")
    add_test(NAME conjkit.flight_dependencies COMMAND ${CMAKE_COMMAND}
      "-DNM=${CMAKE_NM}" "-DARCHIVE=$<TARGET_FILE:conjkit_reporting>"
      "-DMACHO=${APPLE}" "-DUBSAN=${CONJKIT_UBSAN}"
      -P "${PROJECT_SOURCE_DIR}/cmake/check_flight.cmake")
  endif()
endif()

if(CONJKIT_FLIGHT)
  return()
endif()

conjkit_component(assessment SOURCES policy/assessment.cpp)
conjkit_component(manifest SOURCES evidence/manifest.cpp LINKS conjkit::digest)
# The assessment boundary test calls audit, which already links evidence.
conjkit_component(evidence SOURCES evidence/evidence.cpp LINKS conjkit::assessment conjkit::sequence
                  TEST_LINKS conjkit::audit TEST_LABELS review_regression)
conjkit_component(history SOURCES reporting/history.cpp LINKS conjkit::reporting)
conjkit_component(audit SOURCES evidence/audit.cpp
                  LINKS conjkit::assessment conjkit::digest conjkit::evidence)
