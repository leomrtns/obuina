# SPDX-License-Identifier: MIT
cmake_minimum_required(VERSION 3.21)
project(obuina VERSION 0.3.0 LANGUAGES C)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
configure_file(cmake/obuina_version.h.in generated/obuina_version.h @ONLY)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(BT_TOP_LEVEL ON)
else()
  set(BT_TOP_LEVEL OFF)
endif()
option(BT_BUILD_TESTS "Build numerical regression tests" ${BT_TOP_LEVEL})
option(BT_VALIDATE_EXTERNAL "Enable maintainer validation against pinned R packages" OFF)
option(BT_SANITISE "Enable address and undefined behaviour sanitisers" OFF)
option(CURUPIXA_USE_SYSTEM "Use an installed Curupixa CMake package" OFF)

function(obuina_fetch_curupixa)
  # These options apply only when Obuina owns the Curupixa build. FetchContent
  # also accepts FETCHCONTENT_SOURCE_DIR_CURUPIXA for an existing checkout.
  set(BUILD_SHARED_LIBS OFF)
  set(CURUPIXA_BUILD_PHYLOGENETICS ON)
  set(CURUPIXA_BUILD_GENE_SPECIES OFF)
  set(CURUPIXA_BUILD_INFERENCE OFF)
  set(CURUPIXA_BUILD_TESTS OFF)
  set(CURUPIXA_INSTALL OFF)
  include(FetchContent)
  FetchContent_Declare(curupixa
    GIT_REPOSITORY https://github.com/leomrtns/curupixa.git
    GIT_TAG origin/main
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(curupixa)
endfunction()

set(obuina_bundle_curupixa OFF)
# A parent may already have configured or found the dependency.
if(NOT (TARGET curupixa::core OR TARGET curupixa::runtime OR TARGET curupixa::phylogenetics
        OR TARGET curupixa::curupixa))
  if(CURUPIXA_USE_SYSTEM)
    if(FETCHCONTENT_SOURCE_DIR_CURUPIXA)
      message(FATAL_ERROR "Choose CURUPIXA_USE_SYSTEM or FETCHCONTENT_SOURCE_DIR_CURUPIXA.")
    endif()
    find_package(curupixa 0.3.1 CONFIG REQUIRED COMPONENTS phylogenetics runtime)
  else()
    obuina_fetch_curupixa()
    set(obuina_bundle_curupixa ON)
  endif()
endif()

if(NOT TARGET curupixa::phylogenetics OR NOT TARGET curupixa::runtime)
  message(FATAL_ERROR "Obuina requires the Curupixa phylogenetics and runtime targets.")
endif()

# The source directory can identify a source build in validation reports.
# An installed package need not provide its original checkout.
set(obuina_curupixa_source "installed")
get_target_property(obuina_curupixa_imported curupixa::phylogenetics IMPORTED)
if(NOT obuina_curupixa_imported)
  get_target_property(obuina_curupixa_source curupixa::phylogenetics SOURCE_DIR)
endif()

if(obuina_bundle_curupixa)
  file(STRINGS "${obuina_curupixa_source}/LICENSE" curupixa_licence LIMIT_COUNT 1)
  if(NOT EXISTS "${obuina_curupixa_source}/LICENSES" OR NOT curupixa_licence MATCHES "MIT Licen[cs]e")
    message(FATAL_ERROR "Obuina needs the current MIT Curupixa source, including its third-party notices.")
  endif()
endif()

add_library(obuina SHARED
  src/version.c src/trees.c src/continuous.c src/discrete.c src/batch.c
  src/analysis.c src/gaussian.c src/signal.c src/shiva.c src/composition.c
  src/association.c src/association_models.c src/resampling.c src/null_models.c)
add_library(obuina::obuina ALIAS obuina)
target_compile_features(obuina PUBLIC c_std_17)
set_target_properties(obuina PROPERTIES C_EXTENSIONS OFF VERSION ${PROJECT_VERSION} SOVERSION 0)
target_include_directories(obuina PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(obuina PRIVATE m)
if(obuina_bundle_curupixa)
  # The library embeds Curupixa. Build-tree consumers also use its full headers.
  target_link_libraries(obuina PUBLIC "$<BUILD_INTERFACE:curupixa::phylogenetics>")
  target_include_directories(obuina INTERFACE $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/curupixa>)
else()
  # Public headers expose Curupixa types and consumers may call its functions.
  # Resolve the installed dependency by name after find_dependency(), without
  # requiring a parent's build-tree targets to belong to our export set.
  target_link_libraries(obuina PRIVATE curupixa::phylogenetics INTERFACE
    "$<BUILD_INTERFACE:curupixa::phylogenetics>"
    "$<INSTALL_INTERFACE:$<TARGET_NAME_IF_EXISTS:curupixa::phylogenetics>>")
  set_target_properties(obuina PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
endif()
add_executable(obuina_cli src/cli.c)
set_target_properties(obuina_cli PROPERTIES OUTPUT_NAME obuina C_EXTENSIONS OFF)
if(UNIX AND NOT APPLE AND NOT IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
  set_target_properties(obuina_cli PROPERTIES INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
  if(NOT obuina_bundle_curupixa)
    set_target_properties(obuina PROPERTIES INSTALL_RPATH "$ORIGIN")
  endif()
endif()
if(NOT obuina_bundle_curupixa)
  set_target_properties(obuina_cli PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
endif()
if(UNIX AND obuina_curupixa_imported)
  # The automatic install RPATH omits directories inside Obuina's source tree.
  foreach(component phylogenetics runtime core)
    get_target_property(library_type curupixa::${component} TYPE)
    if(library_type STREQUAL "SHARED_LIBRARY")
      set_property(TARGET obuina obuina_cli APPEND PROPERTY INSTALL_RPATH "$<TARGET_FILE_DIR:curupixa::${component}>")
    endif()
  endforeach()
endif()
target_link_libraries(obuina_cli PRIVATE obuina curupixa::runtime m)
add_executable(obuina_example examples/basic.c)
target_link_libraries(obuina_example PRIVATE obuina m)
add_executable(obuina_common_example examples/common_api.c)
target_link_libraries(obuina_common_example PRIVATE obuina m)
add_executable(obuina_association_example examples/association.c)
target_link_libraries(obuina_association_example PRIVATE obuina m)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  foreach(target obuina obuina_cli obuina_example obuina_common_example obuina_association_example)
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
  endforeach()
  if(BT_SANITISE)
    set(sanitise_targets obuina obuina_cli obuina_example obuina_common_example obuina_association_example)
    if(obuina_bundle_curupixa)
      foreach(component core runtime phylogenetics)
        get_target_property(library curupixa::${component} ALIASED_TARGET)
        list(APPEND sanitise_targets "${library}")
      endforeach()
    endif()
    foreach(target IN LISTS sanitise_targets)
      target_compile_options(${target} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
      target_link_options(${target} PRIVATE -fsanitize=address,undefined)
    endforeach()
  endif()
endif()
if(BT_BUILD_TESTS)
  enable_testing()
  foreach(name trees continuous discrete gaussian pgls_lambda signal composition shiva analysis association)
    add_executable(test_${name} tests/test_${name}.c)
    target_link_libraries(test_${name} PRIVATE obuina m)
    if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
      target_compile_options(test_${name} PRIVATE -Wall -Wextra -Wpedantic -UNDEBUG)
      if(BT_SANITISE)
        target_compile_options(test_${name} PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
        target_link_options(test_${name} PRIVATE -fsanitize=address,undefined)
      endif()
    endif()
    add_test(NAME ${name} COMMAND test_${name})
  endforeach()
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND AND NOT BT_SANITISE)
    add_test(NAME interfaces COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_interfaces.py
      $<TARGET_FILE:obuina_cli> $<TARGET_FILE:obuina> ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME missing_interfaces COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_missing_interfaces.py
      $<TARGET_FILE:obuina_cli> $<TARGET_FILE:obuina> ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME common_interface COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_common.py
      $<TARGET_FILE:obuina> ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME association_workflow COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_association.py
      $<TARGET_FILE:obuina> ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME common_cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_common_cli.py
      $<TARGET_FILE:obuina_cli>)
    add_test(NAME composition_workflow COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_composition_workflow.py
      $<TARGET_FILE:obuina> ${CMAKE_CURRENT_SOURCE_DIR})
  endif()
  add_test(NAME c_example COMMAND obuina_example)
  add_test(NAME c_common_example COMMAND obuina_common_example)
  add_test(NAME c_association_example COMMAND obuina_association_example)
endif()
if(BT_VALIDATE_EXTERNAL)
  enable_testing()
  set(BT_EXTERNAL_PROFILE "full" CACHE STRING "External validation cases (full or subset)")
  set_property(CACHE BT_EXTERNAL_PROFILE PROPERTY STRINGS full subset)
  if(NOT BT_EXTERNAL_PROFILE MATCHES "^(full|subset)$")
    message(FATAL_ERROR "Set BT_EXTERNAL_PROFILE to full or subset.")
  endif()
  find_program(BT_RSCRIPT NAMES Rscript DOC "Rscript for optional external validation")
  if(NOT BT_RSCRIPT)
    message(FATAL_ERROR "External validation needs Rscript. See validation/README.md.")
  endif()
  # CTest writes only to the build. Archiving is an explicit full run that
  # updates the reader's report and its raw evidence together on success.
  set(validation_command "${CMAKE_COMMAND}" -E env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    "${BT_RSCRIPT}" --vanilla "${CMAKE_CURRENT_SOURCE_DIR}/validation/run.R"
    "$<TARGET_FILE:obuina_cli>" "${CMAKE_CURRENT_BINARY_DIR}/external-validation"
    "${CMAKE_CURRENT_SOURCE_DIR}" "${obuina_curupixa_source}"
    "${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}" "${CMAKE_VERSION}" "$<CONFIG>")
  add_test(NAME external_validation COMMAND ${validation_command} "${BT_EXTERNAL_PROFILE}")
  set_tests_properties(external_validation PROPERTIES LABELS external TIMEOUT 1200)
  set(BT_TREEWAS_SOURCE_DIR "" CACHE PATH "Optional treeWAS source checkout for direct score validation")
  if(BT_TREEWAS_SOURCE_DIR)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME external_association_scores COMMAND ${Python3_EXECUTABLE}
      "${CMAKE_CURRENT_SOURCE_DIR}/validation/association_reference.py"
      --library "$<TARGET_FILE:obuina>" --treewas-source "${BT_TREEWAS_SOURCE_DIR}"
      --rscript "${BT_RSCRIPT}" --output "${CMAKE_CURRENT_BINARY_DIR}/external-validation/association-treewas.tsv")
    set_tests_properties(external_association_scores PROPERTIES LABELS external TIMEOUT 120)
  endif()
  add_custom_target(archive_validation
    COMMAND ${validation_command} full --archive
    DEPENDS obuina_cli VERBATIM)
endif()
install(TARGETS obuina obuina_cli EXPORT obuinaTargets
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES include/obuina.h "${CMAKE_CURRENT_BINARY_DIR}/generated/obuina_version.h"
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES python/obuina.py DESTINATION ${CMAKE_INSTALL_DATADIR}/obuina/python)
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/obuina)
if(obuina_bundle_curupixa)
  # A stand-alone installation includes the embedded dependency's public
  # declarations and its licences. External builds use Curupixa's package.
  install(FILES "${obuina_curupixa_source}/include/curupixa/tree.h"
                "${obuina_curupixa_source}/include/curupixa/status.h"
                "${obuina_curupixa_source}/include/curupixa/empirical_statistics.h"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/curupixa)
  install(FILES "${obuina_curupixa_source}/LICENSE" DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/curupixa)
  install(DIRECTORY "${obuina_curupixa_source}/LICENSES/" DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/curupixa)
endif()
install(EXPORT obuinaTargets NAMESPACE obuina:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/obuina)
configure_package_config_file(cmake/obuinaConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/obuinaConfig.cmake" INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/obuina)
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/obuinaConfigVersion.cmake"
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/obuinaConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/obuinaConfigVersion.cmake" DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/obuina)
