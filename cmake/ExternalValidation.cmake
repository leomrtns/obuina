# SPDX-License-Identifier: GPL-3.0-or-later
# Opt-in maintainer tests only. Nothing here installs or fetches a dependency.
set(BT_EXTERNAL_PROFILE "quick" CACHE STRING "External validation profile (quick or release)")
set_property(CACHE BT_EXTERNAL_PROFILE PROPERTY STRINGS quick release)
if(NOT BT_EXTERNAL_PROFILE MATCHES "^(quick|release)$")
  message(FATAL_ERROR "Set BT_EXTERNAL_PROFILE to quick or release")
endif()

find_program(BT_RSCRIPT NAMES Rscript DOC "Rscript for optional external validation")
if(NOT BT_RSCRIPT)
  message(FATAL_ERROR "BT_VALIDATE_EXTERNAL=ON needs Rscript. Set BT_RSCRIPT. See docs/external-validation.md.")
endif()
set(bt_harness "${CMAKE_CURRENT_SOURCE_DIR}/validation/external")
execute_process(COMMAND "${BT_RSCRIPT}" --vanilla "${bt_harness}/check.R"
  RESULT_VARIABLE bt_r_status OUTPUT_VARIABLE bt_r_output ERROR_VARIABLE bt_r_error)
if(NOT bt_r_status STREQUAL "0")
  message(FATAL_ERROR "External validation prerequisites failed:\n${bt_r_output}${bt_r_error}")
endif()

set(bt_external_root "${CMAKE_CURRENT_BINARY_DIR}/external-validation")
file(MAKE_DIRECTORY "${bt_external_root}")
find_package(Git QUIET)
function(bt_validation_revision repository output)
  set(revision "unavailable")
  if(Git_FOUND AND EXISTS "${repository}/.git")
    execute_process(COMMAND "${GIT_EXECUTABLE}" -C "${repository}" rev-parse HEAD
      OUTPUT_VARIABLE sha OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET RESULT_VARIABLE status)
    if(status EQUAL 0)
      set(revision "${sha}")
    endif()
  endif()
  set("${output}" "${revision}" PARENT_SCOPE)
endfunction()
bt_validation_revision("${CMAKE_CURRENT_SOURCE_DIR}" bt_revision)
bt_validation_revision("${BT_CURUPIXA_SOURCE_DIR}" bt_curupixa_revision)

# Capture actual source contents, including local edits that are absent from HEAD.
file(GLOB_RECURSE bt_local_inputs CONFIGURE_DEPENDS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/*.h" "${CMAKE_CURRENT_SOURCE_DIR}/src/*.c"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h" "${bt_harness}/*.R" "${bt_harness}/*.tsv")
list(APPEND bt_local_inputs CMakeLists.txt cmake/ExternalValidation.cmake)
file(GLOB_RECURSE bt_curupixa_inputs CONFIGURE_DEPENDS RELATIVE "${BT_CURUPIXA_SOURCE_DIR}"
  "${BT_CURUPIXA_SOURCE_DIR}/lib/*.h" "${BT_CURUPIXA_SOURCE_DIR}/lib/*.c")
list(APPEND bt_curupixa_inputs CMakeLists.txt)

set(bt_manifest "project\tpath\tsha256\n")
function(bt_validation_manifest project root inputs)
  list(SORT inputs)
  foreach(path IN LISTS inputs)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${root}/${path}")
    file(SHA256 "${root}/${path}" checksum)
    string(APPEND bt_manifest "${project}\t${path}\t${checksum}\n")
  endforeach()
  set(bt_manifest "${bt_manifest}" PARENT_SCOPE)
endfunction()
bt_validation_manifest(obuina "${CMAKE_CURRENT_SOURCE_DIR}" "${bt_local_inputs}")
bt_validation_manifest(curupixa "${BT_CURUPIXA_SOURCE_DIR}" "${bt_curupixa_inputs}")
file(GENERATE OUTPUT "${bt_external_root}/sources.tsv" CONTENT "${bt_manifest}")
file(GENERATE OUTPUT "${bt_external_root}/configuration-$<CONFIG>.tsv" CONTENT
"key\tvalue
obuina_version\t${PROJECT_VERSION}
obuina_git_head\t${bt_revision}
curupixa_git_head\t${bt_curupixa_revision}
build_configuration\t$<CONFIG>
system\t${CMAKE_SYSTEM_NAME} ${CMAKE_SYSTEM_PROCESSOR}
compiler\t${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}
cmake\t${CMAKE_VERSION}
sanitise\t${BT_SANITISE}
")

set(bt_profile_dir "${bt_external_root}/${BT_EXTERNAL_PROFILE}")
set(bt_build_info "${bt_external_root}/configuration-$<CONFIG>.tsv")
foreach(suite anc_ml phylo_d)
  add_test(NAME external_${suite}
    COMMAND "${BT_RSCRIPT}" --vanilla "${bt_harness}/run.R" "${suite}" "${BT_EXTERNAL_PROFILE}"
      "$<TARGET_FILE:obuina_cli>" "$<TARGET_FILE:obuina>" "${bt_profile_dir}" "${bt_build_info}" "${CMAKE_COMMAND}"
      "${CMAKE_CURRENT_SOURCE_DIR}" "${BT_CURUPIXA_SOURCE_DIR}")
  set_tests_properties(external_${suite} PROPERTIES LABELS "external;external-${BT_EXTERNAL_PROFILE}" TIMEOUT 1200
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
endforeach()

add_custom_target(bt_external_report
  COMMAND "${BT_RSCRIPT}" --vanilla "${bt_harness}/report.R"
    "${bt_profile_dir}" "$<TARGET_FILE:obuina_cli>" "$<TARGET_FILE:obuina>" "${bt_build_info}" "${CMAKE_COMMAND}"
  DEPENDS obuina_cli
  COMMENT "Summarise recorded external validation attempts"
  VERBATIM)
