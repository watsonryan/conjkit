## @file rapidjson.cmake
# @brief Prepare the host-only RapidJSON headers without modifying the system installation.
# @author Watson
set(stack_header "rapidjson/internal/stack.h")
set(document_header "rapidjson/document.h")
file(READ "${conjkit_json_path}/${stack_header}" stack_text)
file(READ "${conjkit_json_path}/${document_header}" document_text)

# RapidJSON 1.1 forms a pointer past its stack before each expansion.
set(old_check "stackTop_ + sizeof(T) * count > stackEnd_")
# GCC 14 rejects the assignment to a const length at template definition time.
set(old_assignment "GenericStringRef& operator=(const GenericStringRef& rhs) { s = rhs.s; length = rhs.length; }")
string(FIND "${stack_text}" "${old_check}" unguarded)
string(FIND "${document_text}" "${old_assignment}" invalid_assignment)
if(NOT unguarded EQUAL -1 OR NOT invalid_assignment EQUAL -1)
  file(REAL_PATH "${conjkit_json_path}/rapidjson" header_root)
  set(conjkit_json_path "${CMAKE_CURRENT_BINARY_DIR}/host-json-${CONJKIT_DEPENDENCIES}")
  file(COPY "${header_root}" DESTINATION "${conjkit_json_path}"
    PATTERN "stack.h" EXCLUDE PATTERN "document.h" EXCLUDE)
  string(REPLACE "${old_check}"
    "!stack_ || count > static_cast<size_t>(stackEnd_ - stackTop_) / sizeof(T)"
    stack_text "${stack_text}")
  foreach(pointer IN ITEMS stackTop_ stackEnd_)
    string(REPLACE "return static_cast<size_t>(${pointer} - stack_);"
      "return stack_ ? static_cast<size_t>(${pointer} - stack_) : 0;" stack_text "${stack_text}")
  endforeach()
  string(REPLACE "${old_assignment}" "GenericStringRef& operator=(const GenericStringRef&) = delete;"
    document_text "${document_text}")
  file(CONFIGURE OUTPUT "${conjkit_json_path}/${stack_header}" CONTENT "@stack_text@" @ONLY)
  file(CONFIGURE OUTPUT "${conjkit_json_path}/${document_header}" CONTENT "@document_text@" @ONLY)
endif()
