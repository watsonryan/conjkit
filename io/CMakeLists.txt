## @file CMakeLists.txt
# @brief Build the host-only product readers, the adapters to numerical components and their tests.
# @author Watson
# Decoders first, then the adapters that bind a decoded product to a numerical component.
conjkit_component(io LIBRARY decoders SOURCES src/products.cpp src/xml.cpp src/transport.cpp
                  ONLY_HEADERS include/conjkit/io/products.hpp include/conjkit/io/transport.hpp
                  NO_TEST)
conjkit_component(oem_trajectory LIBRARY decoders SOURCES src/oem_trajectory.cpp
                  ONLY_HEADERS include/conjkit/io/trajectory.hpp
                  LINKS conjkit::trajectory conjkit::io NO_TEST)
conjkit_component(trajectory_readers LIBRARY decoders SOURCES src/csv_trajectory.cpp src/ocm.cpp
                  ONLY_HEADERS include/conjkit/io/readers.hpp
                  LINKS conjkit::trajectory conjkit::io NO_TEST)
conjkit_component(cdm_multistep SOURCES src/cdm_multistep.cpp
                  ONLY_HEADERS include/conjkit/io/multistep.hpp
                  LINKS conjkit::multistep conjkit::io NO_TEST)
conjkit_component(oem_ephemeris_pc SOURCES src/oem_ephemeris_pc.cpp
                  ONLY_HEADERS include/conjkit/io/ephemeris_pc.hpp
                  LINKS conjkit::ephemeris_pc conjkit::oem_trajectory NO_TEST)

conjkit_test(conjkit.io SOURCE tests/products.cpp LINKS conjkit::decoders)
conjkit_test(conjkit.io.units TARGET test_io_units SOURCE tests/units.cpp LINKS conjkit::decoders
             LABELS review_regression f5.units)
conjkit_test(conjkit.io.transport TARGET test_io_transport SOURCE tests/transport.cpp
             LINKS conjkit::decoders)
conjkit_test(conjkit.readers SOURCE "${PROJECT_SOURCE_DIR}/tests/readers.cpp"
             LINKS conjkit::decoders
             ARGS "${PROJECT_SOURCE_DIR}/examples/tracss/tracks/001.ocm")

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  # @brief Optional local directory containing the unmodified 53 CARA CDMs.
  set(CONJKIT_CDM_CORPUS "" CACHE PATH "External CARA CDM reference directory")
  if(CONJKIT_CDM_CORPUS)
    conjkit_test(conjkit.io.corpus TARGET test_io_corpus SOURCE tests/corpus.cpp
                 LINKS conjkit::decoders ARGS "${CONJKIT_CDM_CORPUS}")
  endif()
endif()
