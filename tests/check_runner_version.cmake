execute_process(COMMAND "${Runner}" --version
    RESULT_VARIABLE status OUTPUT_VARIABLE output ERROR_VARIABLE error
    OUTPUT_STRIP_TRAILING_WHITESPACE TIMEOUT 15)
if(NOT status STREQUAL "0" OR NOT output STREQUAL "toxal-run ${Expected}" OR NOT error STREQUAL "")
    message(FATAL_ERROR "Unexpected version response (exit ${status}): ${output}\n${error}")
endif()
