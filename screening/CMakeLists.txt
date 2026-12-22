## @file CMakeLists.txt
# @brief Build fixed-frame screening, indexing and partitioned fleet work.
# @author Watson

# Linear slab screening.
conjkit_component(screen LIBRARY geometry SOURCES refinement/screen.cpp)
conjkit_component(refine LIBRARY geometry SOURCES refinement/refine.cpp LINKS conjkit::screen)
conjkit_component(fleet LIBRARY geometry SOURCES fleet/fleet.cpp LINKS conjkit::screen)
conjkit_component(schedule LIBRARY geometry SOURCES refinement/schedule.cpp LINKS conjkit::refine)
conjkit_component(index LIBRARY geometry SOURCES indexing/index.cpp LINKS conjkit::fleet conjkit::schedule)
conjkit_component(rescreen LIBRARY geometry SOURCES fleet/rescreen.cpp LINKS conjkit::index)

# Normalized trajectories, catalog screening and partitioned work.
conjkit_component(orbital_fleet LIBRARY geometry
                  SOURCES fleet/orbital_fleet.cpp fleet/visit_minimum.cpp
                  LINKS conjkit::index conjkit::trajectory
                  TEST_LINKS conjkit::geometry conjkit::decoders)
conjkit_component(tiles SOURCES fleet/tiles.cpp
                  LINKS conjkit::orbital_fleet conjkit::oem_trajectory NO_TEST)
conjkit_component(ephemeris SOURCES refinement/ephemeris.cpp
                  LINKS conjkit::io conjkit::refine conjkit::trajectory
                  TEST_LINKS conjkit::screening)
conjkit_component(shards LIBRARY geometry SOURCES indexing/shards.cpp LINKS conjkit::index conjkit::digest)
conjkit_component(orbital_shards LIBRARY geometry SOURCES indexing/orbital_shards.cpp
                  LINKS conjkit::orbital_fleet conjkit::shards
                  TEST_LINKS conjkit::geometry conjkit::decoders)
conjkit_component(orbital_rescreen SOURCES fleet/orbital_rescreen.cpp
                  LINKS conjkit::orbital_shards conjkit::manifest)

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  add_executable(benchmark_screening EXCLUDE_FROM_ALL ../benchmarks/screening.cpp)
  target_link_libraries(benchmark_screening PRIVATE conjkit::geometry)
  conjkit_configure_target(benchmark_screening)
endif()
