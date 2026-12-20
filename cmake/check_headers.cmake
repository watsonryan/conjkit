## @file check_headers.cmake
# @brief Verify file names, descriptions and authors across the source distribution.
# @author Watson
cmake_minimum_required(VERSION 3.23)
get_filename_component(root "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
# Search source directories explicitly to keep out-of-tree builds and installed copies separate.
file(GLOB files "${root}/.clang-format" "${root}/.gitattributes" "${root}/.gitignore"
                "${root}/Doxyfile" "${root}/CMakeLists.txt" "${root}/*.md"
                "${root}/io/CMakeLists.txt" "${root}/io/*.md")
foreach(dir IN ITEMS .github apps cmake docs examples core trajectory probability screening assessment study io/include io/src io/case_io io/tests tests validation)
  file(GLOB_RECURSE entries "${root}/${dir}/*.cpp" "${root}/${dir}/*.hpp"
       "${root}/${dir}/*.h" "${root}/${dir}/*.cc" "${root}/${dir}/*.hxx"
       "${root}/${dir}/*.css" "${root}/${dir}/*.cxx" "${root}/${dir}/*.py" "${root}/${dir}/*.m"
       "${root}/${dir}/*.dox" "${root}/${dir}/*.md" "${root}/${dir}/*.cdm" "${root}/${dir}/*.cmake"
       "${root}/${dir}/*.cmake.in" "${root}/${dir}/CMakeLists.txt" "${root}/${dir}/*.yml")
  list(APPEND files ${entries})
endforeach()
file(GLOB viewer_files "${root}/requirements/*.lock" "${root}/CMakePresets.json" "${root}/schemas/*.json"
                       "${root}/examples/encounter_view/*.html"
                       "${root}/examples/encounter_view/demo/*.json")
list(APPEND files ${viewer_files})
foreach(source IN LISTS files)
  get_filename_component(name "${source}" NAME)
  if(source MATCHES "[.]json$")
    file(READ "${source}" data)
    if(name STREQUAL "CMakePresets.json")
      string(JSON data GET "${data}" vendor "conjkit.local/metadata/1.0")
    endif()
    foreach(field IN ITEMS file brief author)
      string(JSON ${field} GET "${data}" "@${field}")
    endforeach()
    if(NOT file STREQUAL name OR NOT author STREQUAL "Watson" OR NOT brief MATCHES "[^ ]")
      message(FATAL_ERROR "Incomplete or mismatched example metadata in ${source}")
    endif()
    continue()
  endif()
  file(READ "${source}" header LIMIT 1024)
  string(REPLACE "\r\n" "\n" header "${header}")
  if(source MATCHES "[.](h|cc|hpp|cpp|hxx|cxx|dox)$")
    string(FIND "${header}" "/**\n * @file ${name}\n * @brief " start)
    string(FIND "${header}" "\n * @author Watson\n */" author)
    if(NOT start EQUAL 0 OR author LESS 0)
      message(FATAL_ERROR "Expected a leading Watson Doxygen file block in ${source}")
    endif()
    string(SUBSTRING "${header}" 0 ${author} description)
    if(NOT description MATCHES "@brief [^ \t\r\n]")
      message(FATAL_ERROR "Missing C++ file description in ${source}")
    endif()
  endif()
  string(FIND "${header}" "@file ${name}\n" field)
  if(field LESS 0 OR NOT header MATCHES "@brief [^ \t\r\n]" OR
     NOT header MATCHES "@author Watson( -->)?[\r\n]")
    message(FATAL_ERROR "Incomplete or mismatched file documentation in ${source}")
  endif()
endforeach()
list(LENGTH files count)
message(STATUS "Verified Watson file headers in ${count} files")
