## @file CMakeLists.txt
# @brief Build the shared types, the private numerical kernels and the content digest.
# @author Watson
add_library(conjkit_types INTERFACE)
add_library(conjkit::types ALIAS conjkit_types)
set_target_properties(conjkit_types PROPERTIES EXPORT_NAME types)
target_compile_features(conjkit_types INTERFACE cxx_std_23)
target_sources(conjkit_types INTERFACE FILE_SET HEADERS BASE_DIRS include FILES
  include/conjkit/errors.hpp
  include/conjkit/time.hpp
  include/conjkit/units.hpp
  include/conjkit/radius.hpp
  include/conjkit/contracts.hpp
  include/conjkit/profiles.hpp
  include/conjkit/geometry.hpp
  include/conjkit/covariance_policy.hpp
  include/conjkit/motion.hpp
  include/conjkit/plane.hpp)
conjkit_install_target(conjkit_types)

# Private kernels shared by every domain. A source names one by its path from the repository
# root. Nothing here is installed, so no consumer can depend on it.
add_library(conjkit_numerics INTERFACE)
target_link_libraries(conjkit_numerics INTERFACE conjkit::types)
target_sources(conjkit_numerics INTERFACE FILE_SET kernels TYPE HEADERS
  BASE_DIRS "${PROJECT_SOURCE_DIR}" FILES
  numerics/compensated.hpp
  numerics/frozen_rotation.hpp
  numerics/interval_bounds.hpp
  numerics/relative_roundoff.hpp
  numerics/state_covariance.hpp
  numerics/symmetric_eigen.hpp
  numerics/vec3.hpp)
conjkit_test(conjkit.numerics SOURCE "${PROJECT_SOURCE_DIR}/tests/numerics.cpp"
             LINKS conjkit_numerics)

if(NOT CONJKIT_FLIGHT)
  conjkit_component(digest LIBRARY digest SOURCES digest.cpp)
endif()
