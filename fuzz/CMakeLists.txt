## @file CMakeLists.txt
# @brief Replay saved decoder inputs in every test run and build fuzz targets on request.
# @author Watson
set(examples "${PROJECT_SOURCE_DIR}/examples")
set(saved "${CMAKE_CURRENT_SOURCE_DIR}/corpus")

## @brief Register one decoder with the inputs that seed it.
# @param name Decoder: the replay test is fuzz.replay.<name> and the fuzz target fuzz_<name>.
# @param definition Compile definition that selects the decoder in decoders.cpp.
# Remaining arguments are seed files and directories. A directory is read recursively.
function(conjkit_fuzz name definition)
  # The replay runs with every compiler, so a saved input that once failed stays fixed.
  add_executable(replay_${name} decoders.cpp replay.cpp)
  target_compile_definitions(replay_${name} PRIVATE ${definition})
  target_link_libraries(replay_${name} PRIVATE conjkit::io)
  conjkit_configure_target(replay_${name})
  if(CONJKIT_UBSAN)
    target_link_options(replay_${name} PRIVATE -fsanitize=undefined,float-divide-by-zero)
  endif()
  add_test(NAME fuzz.replay.${name} COMMAND replay_${name} ${ARGN})
  set_tests_properties(fuzz.replay.${name} PROPERTIES LABELS fuzz)

  if(NOT CONJKIT_FUZZ)
    return()
  endif()
  # The fuzz preset instruments every library. Only the harness links the engine.
  add_executable(fuzz_${name} decoders.cpp)
  target_compile_definitions(fuzz_${name} PRIVATE ${definition})
  target_compile_options(fuzz_${name} PRIVATE -fsanitize=fuzzer)
  target_link_options(fuzz_${name} PRIVATE -fsanitize=fuzzer)
  target_link_libraries(fuzz_${name} PRIVATE conjkit::io)
  conjkit_configure_target(fuzz_${name})
  add_dependencies(conjkit_fuzzers fuzz_${name})
  add_test(NAME fuzz.run.${name} COMMAND ${CMAKE_COMMAND}
    "-DFUZZER=$<TARGET_FILE:fuzz_${name}>" "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/${name}"
    "-DSECONDS=${CONJKIT_FUZZ_SECONDS}" "-DSEEDS=${ARGN}"
    -P "${PROJECT_SOURCE_DIR}/cmake/run_fuzzer.cmake")
  math(EXPR limit "${CONJKIT_FUZZ_SECONDS} + 300")
  set_tests_properties(fuzz.run.${name} PROPERTIES LABELS fuzz.run TIMEOUT ${limit})
endfunction()

if(CONJKIT_FUZZ)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "CONJKIT_FUZZ needs Clang with libFuzzer")
  endif()
  set(CONJKIT_FUZZ_SECONDS 60 CACHE STRING "Seconds to run each fuzz target in fuzz.run tests")
  add_custom_target(conjkit_fuzzers)
endif()

conjkit_fuzz(cdm_kvn CONJKIT_FUZZ_CDM_KVN
  "${examples}/synthetic.cdm" "${examples}/encounter_view/demo/cdms")
conjkit_fuzz(oem_kvn CONJKIT_FUZZ_OEM_KVN "${examples}/screen/A.oem" "${examples}/screen/B.oem")
conjkit_fuzz(cdm_xml CONJKIT_FUZZ_CDM_XML "${saved}/cdm_xml")
conjkit_fuzz(oem_xml CONJKIT_FUZZ_OEM_XML "${saved}/oem_xml")
conjkit_fuzz(ocm_kvn CONJKIT_FUZZ_OCM_KVN "${examples}/tracss/tracks/001.ocm")
conjkit_fuzz(csv CONJKIT_FUZZ_CSV
  "${examples}/screen/A.csv" "${examples}/screen/A_cov.csv" "${examples}/screen/B.csv")
conjkit_fuzz(epoch CONJKIT_FUZZ_EPOCH "${saved}/epoch")
