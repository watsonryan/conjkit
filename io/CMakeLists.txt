# @file CMakeLists.txt
# @brief Build the host-only product readers and regression tests.
# @author Watson

if(CONJKIT_FLIGHT)
  return()
endif()

add_library(conjkit_io STATIC src/products.cpp src/xml.cpp src/transport.cpp)
add_library(conjkit::io ALIAS conjkit_io)
set_target_properties(conjkit_io PROPERTIES EXPORT_NAME io)
target_link_libraries(conjkit_io PUBLIC conjkit::types)
target_compile_features(conjkit_io PUBLIC cxx_std_23)
target_sources(conjkit_io PUBLIC FILE_SET HEADERS BASE_DIRS include FILES
  include/conjkit/io/products.hpp include/conjkit/io/transport.hpp)
conjkit_configure_target(conjkit_io)
if(CONJKIT_UBSAN)
  target_link_options(conjkit_io INTERFACE -fsanitize=undefined,float-divide-by-zero)
endif()

if(PROJECT_IS_TOP_LEVEL AND BUILD_TESTING)
  add_executable(test_io tests/products.cpp)
  target_link_libraries(test_io PRIVATE conjkit::io)
  conjkit_configure_target(test_io)
  add_test(NAME conjkit.io COMMAND test_io)
  add_executable(test_io_units tests/units.cpp)
  target_link_libraries(test_io_units PRIVATE conjkit::io)
  conjkit_configure_target(test_io_units)
  add_test(NAME f5.units COMMAND test_io_units)
  set_tests_properties(f5.units PROPERTIES LABELS review_regression)
  add_executable(test_io_transport tests/transport.cpp)
  target_link_libraries(test_io_transport PRIVATE conjkit::io)
  conjkit_configure_target(test_io_transport)
  add_test(NAME conjkit.io.transport COMMAND test_io_transport)

  # @brief Optional local directory containing the unmodified 53 CARA CDMs.
  set(CONJKIT_CDM_CORPUS "" CACHE PATH "External CARA CDM reference directory")
  if(CONJKIT_CDM_CORPUS)
    add_executable(test_io_corpus tests/corpus.cpp)
    target_link_libraries(test_io_corpus PRIVATE conjkit::io)
    conjkit_configure_target(test_io_corpus)
    add_test(NAME conjkit.io.corpus COMMAND test_io_corpus "${CONJKIT_CDM_CORPUS}")
  endif()
endif()
