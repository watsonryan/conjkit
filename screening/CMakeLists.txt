## @file CMakeLists.txt
# @brief Build encounter projection, fixed-frame screening, indexing and partitioned fleet work.
# @author Watson

# Local projection and linear slab screening.
conjkit_component(encounter SOURCES encounter/encounter.cpp)
conjkit_component(screen SOURCES refinement/screen.cpp)
conjkit_component(refine SOURCES refinement/refine.cpp LINKS conjkit::screen)
conjkit_component(fleet SOURCES fleet/fleet.cpp LINKS conjkit::screen)
conjkit_component(schedule SOURCES refinement/schedule.cpp LINKS conjkit::refine)
conjkit_component(index SOURCES indexing/index.cpp LINKS conjkit::fleet conjkit::schedule)
conjkit_component(rescreen SOURCES fleet/rescreen.cpp LINKS conjkit::index)

# Normalized trajectories, catalog screening and partitioned work.
conjkit_component(orbital_fleet
                  SOURCES fleet/orbital_fleet.cpp fleet/visit_minimum.cpp fleet/tiles.cpp
                  HEADERS include/conjkit/tiles.hpp
                  LINKS conjkit::index conjkit::oem_trajectory)
conjkit_component(ephemeris SOURCES refinement/ephemeris.cpp
                  LINKS conjkit::io conjkit::refine conjkit::trajectory
                  TEST_LINKS conjkit::ephemeris conjkit::oem_trajectory)
conjkit_component(shards SOURCES indexing/shards.cpp LINKS conjkit::index conjkit::digest)
conjkit_component(orbital_shards SOURCES indexing/orbital_shards.cpp
                  LINKS conjkit::orbital_fleet conjkit::shards)
conjkit_component(orbital_rescreen SOURCES fleet/orbital_rescreen.cpp
                  LINKS conjkit::orbital_shards conjkit::manifest)

conjkit_domain(screening conjkit::rescreen conjkit::ephemeris conjkit::orbital_rescreen)
