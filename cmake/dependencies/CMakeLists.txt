## @file CMakeLists.txt
# @brief Stage the pinned CLI parsers in a separate prefix for offline SYSTEM builds.
# @author Watson
cmake_minimum_required(VERSION 3.23)
project(conjkit_parsers LANGUAGES CXX)
include(GNUInstallDirs)
set(YAML_CPP_INSTALL ON)
include(fetch.cmake)
install(DIRECTORY "${conjkit_rapidjson_SOURCE_DIR}/include/rapidjson"
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
