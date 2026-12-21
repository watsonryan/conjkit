## @file CMakeLists.txt
# @brief Build the host-only product readers, the adapters to numerical components and their tests.
# @author Watson
add_library(conjkit_io STATIC src/products.cpp src/xml.cpp src/transport.cpp)
target_link_libraries(conjkit_io PUBLIC conjkit::types)
target_compile_features(conjkit_io PUBLIC cxx_std_23)
target_sources(conjkit_io PUBLIC FILE_SET HEADERS BASE_DIRS include FILES
  include/conjkit/io/products.hpp include/conjkit/io/transport.hpp)
conjkit_library(io)

conjkit_adapter(oem_trajectory src/oem_trajectory.cpp include/conjkit/io/trajectory.hpp
                conjkit::trajectory conjkit::io)
add_library(conjkit_trajectory_readers STATIC src/csv_trajectory.cpp src/ocm.cpp)
target_sources(conjkit_trajectory_readers PUBLIC FILE_SET HEADERS BASE_DIRS include
               FILES include/conjkit/io/readers.hpp)
target_link_libraries(conjkit_trajectory_readers PUBLIC conjkit::trajectory conjkit::io)
conjkit_library(trajectory_readers)
conjkit_adapter(cdm_multistep src/cdm_multistep.cpp include/conjkit/io/multistep.hpp
                conjkit::multistep conjkit::io)
conjkit_adapter(oem_ephemeris_pc src/oem_ephemeris_pc.cpp include/conjkit/io/ephemeris_pc.hpp
                conjkit::ephemeris_pc conjkit::oem_trajectory)

conjkit_test(conjkit.io SOURCE tests/products.cpp LINKS conjkit::io)
conjkit_test(conjkit.io.units TARGET test_io_units SOURCE tests/units.cpp LINKS conjkit::io
             LABELS review_regression f5.units)
conjkit_test(conjkit.io.transport TARGET test_io_transport SOURCE tests/transport.cpp
             LINKS conjkit::io)
conjkit_test(conjkit.readers SOURCE "${PROJECT_SOURCE_DIR}/tests/readers.cpp"
             LINKS conjkit::trajectory_readers
             ARGS "${PROJECT_SOURCE_DIR}/examples/tracss/tracks/001.ocm")

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  # @brief Optional local directory containing the unmodified 53 CARA CDMs.
  set(CONJKIT_CDM_CORPUS "" CACHE PATH "External CARA CDM reference directory")
  if(CONJKIT_CDM_CORPUS)
    conjkit_test(conjkit.io.corpus TARGET test_io_corpus SOURCE tests/corpus.cpp
                 LINKS conjkit::io ARGS "${CONJKIT_CDM_CORPUS}")
  endif()
endif()
