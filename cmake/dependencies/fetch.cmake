## @file fetch.cmake
# @brief Pin the CLI parser sources for direct builds and separate offline installations.
# @author Watson
include(FetchContent)
if(POLICY CMP0135)
  cmake_policy(SET CMP0135 NEW)
endif()

# jbeder/yaml-cpp release yaml-cpp-0.9.0 (MIT, LICENSE).
FetchContent_Declare(conjkit_yaml
  URL https://codeload.github.com/jbeder/yaml-cpp/tar.gz/56e3bb550c91fd7005566f19c079cb7a503223cf
  URL_HASH SHA256=b8e01ea231a96d6984b0795f225281d1e9989f40ccd589568a051450f41e9151
  DOWNLOAD_NAME yaml-cpp-0.9.0.tar.gz
  TLS_VERIFY ON)

# Tencent/rapidjson release v1.1.0 (MIT, bundled msinttypes under BSD-3-Clause).
# Only the headers are needed. Exclude the JSON checker and all upstream tests.
FetchContent_Declare(conjkit_rapidjson
  URL https://codeload.github.com/Tencent/rapidjson/tar.gz/f54b0e47a08782a6131cc3d60f94d038fa6e0a51
  URL_HASH SHA256=4a76453d36770c9628d7d175a2e9baccbfbd2169ced44f0cb72e86c5f5f2f7cd
  DOWNLOAD_NAME rapidjson-1.1.0.tar.gz
  TLS_VERIFY ON
  SOURCE_SUBDIR include)

set(YAML_BUILD_SHARED_LIBS OFF)
set(YAML_CPP_BUILD_TESTS OFF)
set(YAML_CPP_BUILD_TOOLS OFF)
FetchContent_MakeAvailable(conjkit_yaml conjkit_rapidjson)

install(FILES "${conjkit_yaml_SOURCE_DIR}/LICENSE"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/yaml-cpp")
install(FILES "${conjkit_rapidjson_SOURCE_DIR}/license.txt"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/rapidjson")
