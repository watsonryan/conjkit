## @file CMakeLists.txt
# @brief Build the optional dynamics adapter against caller-supplied dependencies.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_astro LANGUAGES CXX)

if(NOT TARGET conjkit::study)
  find_package(conjkit 0.4 CONFIG REQUIRED COMPONENTS study)
endif()
add_library(conjkit_astro STATIC astro.cpp)
add_library(conjkit::astro ALIAS conjkit_astro)
target_compile_features(conjkit_astro PUBLIC cxx_std_23)
target_include_directories(conjkit_astro PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(conjkit_astro PUBLIC conjkit::study)

if(TARGET ode::ode)
  target_link_libraries(conjkit_astro PRIVATE ode::ode)
else()
  set(ASTROINTEGRATOR_ROOT "" CACHE PATH "Astrointegrator source or installation prefix")
  find_path(ODE_INCLUDE_DIR ode/drivers.hpp PATHS "${ASTROINTEGRATOR_ROOT}/include"
            NO_DEFAULT_PATH REQUIRED)
  target_include_directories(conjkit_astro SYSTEM PRIVATE "${ODE_INCLUDE_DIR}")
endif()

if(TARGET astroforces_forces_core)
  target_link_libraries(conjkit_astro PUBLIC astroforces_forces_core)
else()
  set(ASTROFORCES_ROOT "" CACHE PATH "Astroforces source or installation prefix")
  set(ASTROFORCES_LIBRARY "" CACHE FILEPATH "Optional prebuilt astroforces_forces_core library")
  set(ASTROFORCES_JPL_LIBRARY "" CACHE FILEPATH "Matching jpl_eph library for the gravity test")
  set(ASTROFORCES_DEPS_DIR "" CACHE PATH "Existing Astroforces _deps directory for source-built gravity")
  if(ASTROFORCES_LIBRARY AND ASTROFORCES_DEPS_DIR)
    message(FATAL_ERROR "Select the prebuilt library or a gravity build from source")
  endif()
  set(force_dir "${ASTROFORCES_ROOT}/libs/forces-core")
  if(EXISTS "${force_dir}/src/core/perturbation.cpp")
    target_include_directories(conjkit_astro SYSTEM PUBLIC
      "${ASTROFORCES_ROOT}/libs/core/include"
      "${ASTROFORCES_ROOT}/libs/sc-props/include"
      "${force_dir}/include")
    if(NOT ASTROFORCES_LIBRARY)
      target_sources(conjkit_astro PRIVATE "${force_dir}/src/core/perturbation.cpp")
      set(recoil_dir "${force_dir}/src/surface/antenna_thrust")
      if(ASTROFORCES_DEPS_DIR)
        set(gravity "${force_dir}/src/gravity")
        find_library(jpl_ephemeris NAMES jpl_eph PATHS "${ASTROFORCES_DEPS_DIR}/jpl_eph_ext-build"
                     NO_DEFAULT_PATH NO_CACHE REQUIRED)
        target_include_directories(conjkit_astro SYSTEM PRIVATE
          "${ASTROFORCES_DEPS_DIR}/eigen-src" "${ASTROFORCES_DEPS_DIR}/jpl_eph_ext-src/include")
        target_sources(conjkit_astro PRIVATE
          "${gravity}/gravity_sph_model.cpp" "${gravity}/gravity_sph_perturbation.cpp"
          "${gravity}/tides/solid_earth_tide.cpp" "${gravity}/tides/solid_earth_tide_freqdep.cpp"
          "${gravity}/tides/pole_tide.cpp" "${gravity}/tides/constituent_tide.cpp"
          "${gravity}/tides/aod1b_tide.cpp")
        if(EXISTS "${gravity}/icgem_reader.cpp")
          target_sources(conjkit_astro PRIVATE "${gravity}/icgem_reader.cpp")
        endif()
        target_link_libraries(conjkit_astro PRIVATE "${jpl_ephemeris}")
      endif()
    endif()
  elseif(ASTROFORCES_LIBRARY AND EXISTS "${ASTROFORCES_ROOT}/include/astroforces")
    target_include_directories(conjkit_astro SYSTEM PUBLIC "${ASTROFORCES_ROOT}/include")
  else()
    message(FATAL_ERROR "Supply ASTROFORCES_ROOT as a source tree or a prefix with ASTROFORCES_LIBRARY")
  endif()
  if(ASTROFORCES_LIBRARY)
    target_link_libraries(conjkit_astro PUBLIC "${ASTROFORCES_LIBRARY}")
    # Raw archives omit the spacecraft dependency carried by the 0.2 CMake target.
    get_filename_component(astroforces_lib_dir "${ASTROFORCES_LIBRARY}" DIRECTORY)
    find_library(ASTROFORCES_SC_LIBRARY NAMES astroforces_sc_props
                 PATHS "${astroforces_lib_dir}" NO_DEFAULT_PATH NO_CACHE)
    if(ASTROFORCES_SC_LIBRARY)
      target_link_libraries(conjkit_astro PUBLIC "${ASTROFORCES_SC_LIBRARY}")
    endif()
    if(ASTROFORCES_JPL_LIBRARY)
      target_link_libraries(conjkit_astro PRIVATE "${ASTROFORCES_JPL_LIBRARY}")
    endif()
  endif()
endif()

option(CONJKIT_ASTRO_TESTS "Build the adapter integration tests" ${PROJECT_IS_TOP_LEVEL})
if(CONJKIT_ASTRO_TESTS)
  enable_testing()
  add_executable(recoil recoil.cpp)
  if(recoil_dir)
    target_sources(recoil PRIVATE "${recoil_dir}/antenna_thrust_model.cpp"
                                  "${recoil_dir}/antenna_thrust_perturbation.cpp"
                                  "${ASTROFORCES_ROOT}/libs/sc-props/src/spacecraft.cpp")
  endif()
  target_link_libraries(recoil PRIVATE conjkit::astro)
  add_test(NAME adapter.astro.recoil COMMAND recoil)
  if(TARGET astroforces_forces_core OR ASTROFORCES_DEPS_DIR OR (ASTROFORCES_LIBRARY AND ASTROFORCES_JPL_LIBRARY))
    add_executable(orbit orbit.cpp)
    target_link_libraries(orbit PRIVATE conjkit::astro)
    add_test(NAME adapter.astro.orbit COMMAND orbit)
  endif()
endif()
