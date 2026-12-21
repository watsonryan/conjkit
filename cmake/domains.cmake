## @file domains.cmake
# @brief Declare ground components from leaf kernels to application services.
# @author Watson

# Independent numerical kernels and statistics.
conjkit_ground_component(encounter screening/encounter/encounter.cpp)
conjkit_ground_component(pc probability/planar/pc.cpp)
conjkit_ground_component(screen screening/refinement/screen.cpp)
conjkit_ground_component(sampling probability/monte_carlo/sampling.cpp)
conjkit_ground_component(assessment assessment/policy/assessment.cpp)
conjkit_ground_component(elrod probability/planar/elrod.cpp conjkit::pc)
conjkit_ground_component(diagnostics probability/planar/diagnostics.cpp conjkit::encounter conjkit::pc)
conjkit_ground_component(foster probability/planar/foster.cpp conjkit::pc)
conjkit_ground_component(scaling probability/planar/scaling.cpp conjkit::pc)
conjkit_ground_component(methods probability/methods.cpp conjkit::pc conjkit::elrod conjkit::foster conjkit::sampling conjkit::scaling)
conjkit_ground_component(rates probability/orbital/rates.cpp)
target_sources(conjkit_rates PRIVATE
  probability/orbital/rates_field.cpp
  probability/orbital/rates_quadrature.cpp
  probability/orbital/rates_time.cpp)
conjkit_ground_component(credibility probability/uncertainty/credibility.cpp conjkit::rates)
conjkit_ground_component(orbital_sampling probability/monte_carlo/orbital_sampling.cpp conjkit::sampling)
conjkit_ground_component(hall probability/orbital/hall.cpp conjkit::rates conjkit::pc)
target_sources(conjkit_hall PRIVATE
  probability/orbital/hall_overlap.cpp
  probability/orbital/hall_integration.cpp)
conjkit_ground_component(sdmc probability/monte_carlo/sdmc.cpp conjkit::orbital_sampling)
conjkit_ground_component(simulation probability/monte_carlo/simulation.cpp conjkit::sdmc)

# Geometry, fixed-frame screening and candidate comparisons.
conjkit_ground_component(refine screening/refinement/refine.cpp conjkit::screen)
conjkit_ground_component(fleet screening/fleet/fleet.cpp conjkit::screen)
conjkit_ground_component(schedule screening/refinement/schedule.cpp conjkit::refine)
conjkit_ground_component(index screening/indexing/index.cpp conjkit::fleet conjkit::schedule)
conjkit_ground_component(rescreen screening/fleet/rescreen.cpp conjkit::index)

# Identity, uncertainty, selection and assessment.
conjkit_ground_component(digest core/digest.cpp)
conjkit_ground_component(manifest assessment/evidence/manifest.cpp conjkit::digest)
conjkit_ground_component(uncertainty probability/uncertainty/uncertainty.cpp conjkit::pc conjkit::encounter conjkit::rates conjkit::foster)
conjkit_ground_component(conditional probability/uncertainty/conditional.cpp conjkit::uncertainty conjkit::digest)
conjkit_ground_component(sequence probability/sequence.cpp conjkit::rates conjkit::sampling conjkit::digest)
conjkit_ground_component(evidence assessment/evidence/evidence.cpp conjkit::assessment conjkit::sequence)
conjkit_ground_component(bfmc probability/monte_carlo/bfmc.cpp conjkit::sequence)
conjkit_ground_component(history assessment/reporting/history.cpp conjkit::reporting)
conjkit_ground_component(audit assessment/evidence/audit.cpp conjkit::assessment conjkit::digest conjkit::evidence)

# Trajectory normalization, catalog screening and partitioned work.
add_subdirectory(io)
list(APPEND conjkit_install conjkit_io)
conjkit_ground_component(trajectory trajectory/normalization.cpp conjkit::digest)
target_sources(conjkit_trajectory
  PRIVATE trajectory/transition.cpp trajectory/interpolation.cpp
  PUBLIC FILE_SET HEADERS BASE_DIRS trajectory/include FILES
    trajectory/include/conjkit/trajectory/states.hpp
    trajectory/include/conjkit/trajectory/covariance.hpp)
add_library(conjkit_oem_trajectory STATIC io/src/oem_trajectory.cpp)
add_library(conjkit::oem_trajectory ALIAS conjkit_oem_trajectory)
set_target_properties(conjkit_oem_trajectory PROPERTIES EXPORT_NAME oem_trajectory)
target_sources(conjkit_oem_trajectory PUBLIC FILE_SET HEADERS BASE_DIRS io/include
               FILES io/include/conjkit/io/trajectory.hpp)
target_link_libraries(conjkit_oem_trajectory PUBLIC conjkit::trajectory conjkit::io)
conjkit_configure_target(conjkit_oem_trajectory)
list(APPEND conjkit_install conjkit_oem_trajectory)
add_library(conjkit_trajectory_readers STATIC io/src/csv_trajectory.cpp io/src/ocm.cpp)
add_library(conjkit::trajectory_readers ALIAS conjkit_trajectory_readers)
set_target_properties(conjkit_trajectory_readers PROPERTIES EXPORT_NAME trajectory_readers)
target_sources(conjkit_trajectory_readers PUBLIC FILE_SET HEADERS BASE_DIRS io/include
               FILES io/include/conjkit/io/readers.hpp)
target_link_libraries(conjkit_trajectory_readers PUBLIC conjkit::trajectory conjkit::io)
conjkit_configure_target(conjkit_trajectory_readers)
list(APPEND conjkit_install conjkit_trajectory_readers)
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  add_executable(test_readers tests/readers.cpp)
  target_link_libraries(test_readers PRIVATE conjkit::trajectory_readers)
  conjkit_configure_target(test_readers)
  add_test(NAME conjkit.readers COMMAND test_readers
           "${CMAKE_CURRENT_SOURCE_DIR}/examples/tracss/tracks/001.ocm")
endif()
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  add_executable(test_native_client examples/native_trajectories/trajectory.cpp)
  target_link_libraries(test_native_client PRIVATE conjkit::trajectory)
  conjkit_configure_target(test_native_client)
  add_test(NAME trajectory.native_client COMMAND test_native_client)
endif()

conjkit_ground_component(orbital_fleet screening/fleet/orbital_fleet.cpp conjkit::index conjkit::oem_trajectory)
target_sources(conjkit_orbital_fleet PRIVATE screening/fleet/visit_minimum.cpp screening/fleet/tiles.cpp
               PUBLIC FILE_SET HEADERS BASE_DIRS screening/include FILES screening/include/conjkit/tiles.hpp)
conjkit_ground_component(ephemeris screening/refinement/ephemeris.cpp conjkit::io conjkit::refine conjkit::trajectory)
if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  target_link_libraries(test_ephemeris PRIVATE conjkit::oem_trajectory)
endif()
conjkit_ground_component(shards screening/indexing/shards.cpp conjkit::index conjkit::digest)
conjkit_ground_component(orbital_shards screening/indexing/orbital_shards.cpp conjkit::orbital_fleet conjkit::shards)
conjkit_ground_component(orbital_rescreen screening/fleet/orbital_rescreen.cpp conjkit::orbital_shards conjkit::manifest)

# Composite estimators and reporting from decoded products.
conjkit_ground_component(analysis study/analysis.cpp conjkit::io conjkit::encounter conjkit::pc conjkit::reporting)
conjkit_ground_component(ephemeris_pc probability/orbital/ephemeris_pc.cpp conjkit::rates conjkit::encounter conjkit::uncertainty
                         conjkit::bfmc conjkit::hall conjkit::trajectory)
target_sources(conjkit_ephemeris_pc PRIVATE
  probability/orbital/ephemeris_sampled.cpp
  probability/orbital/ephemeris_orbital.cpp
  probability/orbital/ephemeris_report.cpp)
conjkit_ground_component(multistep probability/multistep.cpp conjkit::hall conjkit::simulation conjkit::encounter
                         conjkit::bfmc conjkit::uncertainty)

## @brief Register an installed adapter between decoded messages and one numerical component.
function(conjkit_adapter name source header)
  add_library(conjkit_${name} STATIC ${source})
  add_library(conjkit::${name} ALIAS conjkit_${name})
  set_target_properties(conjkit_${name} PROPERTIES EXPORT_NAME ${name})
  target_sources(conjkit_${name} PUBLIC FILE_SET HEADERS BASE_DIRS io/include FILES ${header})
  target_link_libraries(conjkit_${name} PUBLIC ${ARGN})
  conjkit_configure_target(conjkit_${name})
  list(APPEND conjkit_install conjkit_${name})
  set(conjkit_install "${conjkit_install}" PARENT_SCOPE)
endfunction()
conjkit_adapter(cdm_multistep io/src/cdm_multistep.cpp io/include/conjkit/io/multistep.hpp
                conjkit::multistep conjkit::io)
conjkit_adapter(oem_ephemeris_pc io/src/oem_ephemeris_pc.cpp io/include/conjkit/io/ephemeris_pc.hpp
                conjkit::ephemeris_pc conjkit::oem_trajectory)

# Application services depend on numerical and evidence contracts.
conjkit_ground_component(ground study/ground.cpp conjkit::orbital_rescreen conjkit::cdm_multistep conjkit::analysis
                         conjkit::history conjkit::audit)
conjkit_ground_component(study study/preparation.cpp conjkit::orbital_fleet conjkit::ephemeris_pc conjkit::methods
                         conjkit::multistep conjkit::diagnostics conjkit::credibility conjkit::evidence)
target_sources(conjkit_study PRIVATE study/adapters.cpp study/comparison.cpp
               study/execution.cpp study/fleet_minima.cpp study/pair_geometry.cpp study/pair_screen.cpp
               study/trajectory_mc.cpp
               PUBLIC FILE_SET HEADERS BASE_DIRS study/include FILES study/include/conjkit/adapters.hpp
               study/include/conjkit/fleet_minima.hpp study/include/conjkit/pair_geometry.hpp
               study/include/conjkit/pair_screen.hpp
               study/include/conjkit/trajectory_mc.hpp)

# Convenience targets add no object code or dependencies to the individual kernels.
conjkit_domain(probability conjkit::methods conjkit::diagnostics conjkit::multistep
               conjkit::ephemeris_pc conjkit::credibility conjkit::conditional)
target_sources(conjkit_probability INTERFACE FILE_SET HEADERS BASE_DIRS probability/include
               FILES probability/include/conjkit/probability.hpp)
conjkit_domain(screening conjkit::rescreen conjkit::ephemeris conjkit::orbital_rescreen)
