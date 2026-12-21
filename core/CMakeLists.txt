## @file CMakeLists.txt
# @brief Build the shared types and the content digest.
# @author Watson
add_library(conjkit_types INTERFACE)
add_library(conjkit::types ALIAS conjkit_types)
set_target_properties(conjkit_types PROPERTIES EXPORT_NAME types)
target_compile_features(conjkit_types INTERFACE cxx_std_23)
target_sources(conjkit_types INTERFACE FILE_SET HEADERS BASE_DIRS include FILES
  include/conjkit/errors.hpp
  include/conjkit/time.hpp
  include/conjkit/units.hpp
  include/conjkit/contracts.hpp
  include/conjkit/profiles.hpp
  include/conjkit/geometry.hpp
  include/conjkit/covariance_policy.hpp
  include/conjkit/motion.hpp
  include/conjkit/plane.hpp)
conjkit_install_target(conjkit_types)

if(NOT CONJKIT_FLIGHT)
  conjkit_component(digest SOURCES digest.cpp)
endif()
