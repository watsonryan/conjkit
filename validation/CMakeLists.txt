## @file CMakeLists.txt
# @brief Build the optional plane and orbital validation drivers and their evidence targets.
# @author Watson

## @brief Build one driver that prints native results for an independent comparison.
# @param name Executable name. Remaining arguments are the components it links.
function(conjkit_driver name source)
  add_executable(${name} ${source})
  target_link_libraries(${name} PRIVATE ${ARGN})
  conjkit_configure_target(${name})
endfunction()

conjkit_driver(conjkit_sweep sweep.cpp conjkit::probability)
conjkit_driver(conjkit_orbital orbital.cpp conjkit::cdm_multistep)
conjkit_driver(conjkit_plane_reference plane_reference.cpp conjkit::elrod conjkit::foster)
conjkit_driver(conjkit_kepler_reference kepler_reference.cpp conjkit::sdmc)
conjkit_driver(conjkit_geometry_reference geometry_reference.cpp conjkit::diagnostics)
conjkit_driver(conjkit_credibility_reference credibility_reference.cpp conjkit::credibility)
conjkit_driver(conjkit_planes planes.cpp conjkit::encounter conjkit::elrod conjkit::foster)
conjkit_driver(conjkit_candidate candidate.cpp conjkit::encounter conjkit::pc)

if(NOT PROJECT_IS_TOP_LEVEL)
  return()
endif()
set(scripts "${PROJECT_SOURCE_DIR}/cmake")
add_custom_target(conjkit_verify_portable
  COMMAND ${CMAKE_COMMAND} "-DSWEEP=$<TARGET_FILE:conjkit_sweep>"
    "-DPLANES=$<TARGET_FILE:conjkit_planes>" "-DOUTPUT=${PROJECT_BINARY_DIR}/portable"
    "-DCOMPILER=${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}"
    "-DVERSION=${PROJECT_VERSION}" -P "${scripts}/portable.cmake"
  DEPENDS conjkit_sweep conjkit_planes VERBATIM USES_TERMINAL)
add_custom_target(conjkit_verify_selector_planes
  COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_orbital>"
    "-DOUTPUT=${PROJECT_BINARY_DIR}/evidence" -P "${scripts}/verify_selector_planes.cmake"
  DEPENDS conjkit_orbital VERBATIM USES_TERMINAL)
add_custom_target(conjkit_verify_octave
  COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_orbital>"
    "-DOUTPUT=${PROJECT_BINARY_DIR}/evidence" -P "${scripts}/verify_octave.cmake"
  DEPENDS conjkit_orbital VERBATIM USES_TERMINAL)
add_custom_target(conjkit_verify_planes
  COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_planes>"
    "-DOUTPUT=${PROJECT_BINARY_DIR}/evidence" -P "${scripts}/verify_planes.cmake"
  DEPENDS conjkit_planes VERBATIM USES_TERMINAL)
foreach(scope IN ITEMS numerics release)
  add_custom_target(conjkit_verify_${scope}
    COMMAND ${CMAKE_COMMAND} "-DDRIVER=$<TARGET_FILE:conjkit_candidate>"
      "-DSCOPE=${scope}" "-DOUTPUT=${PROJECT_BINARY_DIR}/evidence" -P "${scripts}/verify_pc.cmake"
    DEPENDS conjkit_candidate VERBATIM USES_TERMINAL)
endforeach()
