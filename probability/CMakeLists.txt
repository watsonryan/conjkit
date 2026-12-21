## @file CMakeLists.txt
# @brief Build the planar, orbital, sampling and uncertainty probability methods.
# @author Watson

# Planar integrals and the ordered method registry.
conjkit_component(pc SOURCES planar/pc.cpp)
conjkit_component(elrod SOURCES planar/elrod.cpp LINKS conjkit::pc)
conjkit_component(diagnostics SOURCES planar/diagnostics.cpp LINKS conjkit::encounter conjkit::pc)
conjkit_component(foster SOURCES planar/foster.cpp LINKS conjkit::pc)
conjkit_component(scaling SOURCES planar/scaling.cpp LINKS conjkit::pc)
conjkit_component(sampling SOURCES monte_carlo/sampling.cpp)
conjkit_component(methods SOURCES methods.cpp
                  LINKS conjkit::pc conjkit::elrod conjkit::foster conjkit::sampling conjkit::scaling)

# Entry rates, orbital reductions and trial distributions.
conjkit_component(rates SOURCES orbital/rates.cpp orbital/rates_field.cpp
                          orbital/rates_quadrature.cpp orbital/rates_time.cpp
                  TEST_LABELS review_regression)
conjkit_component(credibility SOURCES uncertainty/credibility.cpp LINKS conjkit::rates)
conjkit_component(orbital_sampling SOURCES monte_carlo/orbital_sampling.cpp LINKS conjkit::sampling)
conjkit_component(hall SOURCES orbital/hall.cpp orbital/hall_overlap.cpp orbital/hall_integration.cpp
                  LINKS conjkit::rates conjkit::pc)
conjkit_component(sdmc SOURCES monte_carlo/sdmc.cpp LINKS conjkit::orbital_sampling)
conjkit_component(simulation SOURCES monte_carlo/simulation.cpp LINKS conjkit::sdmc)

# Uncertainty, selection and external trial evidence.
conjkit_component(uncertainty SOURCES uncertainty/uncertainty.cpp
                  LINKS conjkit::pc conjkit::encounter conjkit::rates conjkit::foster)
conjkit_component(conditional SOURCES uncertainty/conditional.cpp
                  LINKS conjkit::uncertainty conjkit::digest
                  TEST_LINKS conjkit::conditional conjkit::io TEST_LABELS review_regression study)
conjkit_component(sequence SOURCES sequence.cpp
                  LINKS conjkit::rates conjkit::sampling conjkit::digest
                  TEST_LABELS review_regression)
conjkit_component(bfmc SOURCES monte_carlo/bfmc.cpp LINKS conjkit::sequence
                  TEST_LABELS review_regression)

# Composite estimators on normalized trajectories and common-epoch distributions.
conjkit_component(ephemeris_pc
                  SOURCES orbital/ephemeris_pc.cpp orbital/ephemeris_sampled.cpp
                          orbital/ephemeris_orbital.cpp orbital/ephemeris_report.cpp
                  LINKS conjkit::rates conjkit::encounter conjkit::uncertainty conjkit::bfmc
                        conjkit::hall conjkit::trajectory
                  TEST_LINKS conjkit::oem_ephemeris_pc conjkit::ephemeris
                  TEST_LABELS review_regression)
# The selector tests also run decoded messages through its adapter.
conjkit_component(multistep SOURCES multistep.cpp
                  LINKS conjkit::hall conjkit::simulation conjkit::encounter conjkit::bfmc
                        conjkit::uncertainty
                  TEST_LINKS conjkit::cdm_multistep TEST_LABELS review_regression)

# Convenience targets add no object code or dependencies to the individual kernels.
conjkit_domain(probability conjkit::methods conjkit::diagnostics conjkit::multistep
               conjkit::ephemeris_pc conjkit::credibility conjkit::conditional)
target_sources(conjkit_probability INTERFACE FILE_SET HEADERS BASE_DIRS include
               FILES include/conjkit/probability.hpp)
