## @file rapidjson.cmake
# @brief Prepare the host-only RapidJSON headers without modifying the system installation.
# @author Watson
set(stack_header "rapidjson/internal/stack.h")
file(READ "${conjkit_json_path}/${stack_header}" stack_text)
# RapidJSON 1.1 lazily creates its internal stack. Its original reserve test
# forms an out-of-range pointer on the first write and before every expansion.
# Compare available storage first. A null allocation has no size or capacity.
set(old_check "stackTop_ + sizeof(T) * count > stackEnd_")
string(FIND "${stack_text}" "${old_check}" unguarded)
if(NOT unguarded EQUAL -1)
  file(REAL_PATH "${conjkit_json_path}/rapidjson" header_root)
  set(conjkit_json_path "${CMAKE_CURRENT_BINARY_DIR}/host-json-${CONJKIT_DEPENDENCIES}")
  file(COPY "${header_root}" DESTINATION "${conjkit_json_path}")
  string(REPLACE "${old_check}"
    "!stack_ || count > static_cast<size_t>(stackEnd_ - stackTop_) / sizeof(T)"
    stack_text "${stack_text}")
  string(REPLACE "return static_cast<size_t>(stackTop_ - stack_);"
    "return stack_ ? static_cast<size_t>(stackTop_ - stack_) : 0;"
    stack_text "${stack_text}")
  string(REPLACE "return static_cast<size_t>(stackEnd_ - stack_);"
    "return stack_ ? static_cast<size_t>(stackEnd_ - stack_) : 0;"
    stack_text "${stack_text}")
  file(WRITE "${conjkit_json_path}/${stack_header}" "${stack_text}")
endif()
