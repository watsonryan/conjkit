## @file run_fuzzer.cmake
# @brief Seed a working corpus and run one fuzz target for a fixed time.
# @author Watson
# Arguments: FUZZER executable, WORK directory, SECONDS to run, SEEDS files and directories.
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}/corpus" "${WORK}/artifacts")
set(index 0)
foreach(seed IN LISTS SEEDS)
  if(IS_DIRECTORY "${seed}")
    file(GLOB_RECURSE files LIST_DIRECTORIES FALSE "${seed}/*")
  else()
    set(files "${seed}")
  endif()
  foreach(file IN LISTS files)
    # Number the copies, since two seed directories may hold the same file name.
    cmake_path(GET file FILENAME name)
    file(COPY_FILE "${file}" "${WORK}/corpus/${index}-${name}")
    math(EXPR index "${index} + 1")
  endforeach()
endforeach()
if(index EQUAL 0)
  message(FATAL_ERROR "No seed input for ${FUZZER}")
endif()
# A slow or large input is a defect too: bound the time and memory of a single input.
execute_process(
  COMMAND "${FUZZER}" "-max_total_time=${SECONDS}" -timeout=20 -rss_limit_mb=2048
          -max_len=65536 -print_final_stats=1 "-artifact_prefix=${WORK}/artifacts/"
          "${WORK}/corpus"
  RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  file(GLOB found "${WORK}/artifacts/*")
  message(FATAL_ERROR "${FUZZER} stopped with status ${status}. Saved inputs: ${found}")
endif()
