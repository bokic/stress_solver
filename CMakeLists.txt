cmake_minimum_required(VERSION 3.10)

find_package(Git QUIET)

set(GIT_DIR_PATH "${CMAKE_CURRENT_SOURCE_DIR}/.git")
if(EXISTS "${GIT_DIR_PATH}")
    if(Git_FOUND)
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" describe --tags --abbrev=0
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            OUTPUT_VARIABLE STRESS_GIT_TAG
            OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE GIT_DESCRIBE_RESULT
            ERROR_QUIET
        )
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" rev-list "${STRESS_GIT_TAG}..HEAD" --count
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            OUTPUT_VARIABLE STRESS_GIT_REVISION
            OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE GIT_REV_LIST_RESULT
            ERROR_QUIET
        )
        execute_process(
            COMMAND "${GIT_EXECUTABLE}" describe --tags --dirty
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            OUTPUT_VARIABLE GIT_COMMIT_NAME
            OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE GIT_DESCRIBE_DIRTY_RESULT
            ERROR_QUIET
        )
    endif()
endif()

if(DEFINED ENV{STRESS_VERSION} AND NOT "$ENV{STRESS_VERSION}" STREQUAL "")
    set(STRESS_GIT_TAG "$ENV{STRESS_VERSION}")
    set(STRESS_GIT_REVISION "0")
    set(GIT_COMMIT_NAME "${STRESS_GIT_TAG}")
endif()

if(NOT STRESS_GIT_TAG STREQUAL "")
    # valid git tag or env override
else()
    message(FATAL_ERROR "Git tag is not set!")
endif()

if(NOT STRESS_GIT_TAG MATCHES "^[0-9]+\\.[0-9]+\\.[0-9]+$")
    message(FATAL_ERROR "Git last tag '${STRESS_GIT_TAG}' is not in format X.Y.Z")
endif()

project(stress VERSION ${STRESS_GIT_TAG} DESCRIPTION "CIVILSOFT STRESS Plus Structural Analysis Library" LANGUAGES C)

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git/HEAD")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
                 "${CMAKE_CURRENT_SOURCE_DIR}/.git/HEAD")
endif()
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git/packed-refs")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
                 "${CMAKE_CURRENT_SOURCE_DIR}/.git/packed-refs")
endif()

find_program(BASH_EXECUTABLE bash)
if(BASH_EXECUTABLE)
    file(TO_CMAKE_PATH "${CMAKE_CURRENT_SOURCE_DIR}" _src_dir_fwd)
    execute_process(
        COMMAND "${BASH_EXECUTABLE}" "${_src_dir_fwd}/scripts/update_version.sh" "${STRESS_GIT_TAG}"
        WORKING_DIRECTORY "${_src_dir_fwd}"
        RESULT_VARIABLE UPDATE_VERSION_RESULT
    )
    if(NOT UPDATE_VERSION_RESULT EQUAL 0)
        message(WARNING "Failed to update version in stress.h (exit code: ${UPDATE_VERSION_RESULT})")
    endif()
else()
    message(STATUS "bash not found; skipping version update in stress.h")
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(STRESS_IS_TOP_LEVEL ON)
else()
    set(STRESS_IS_TOP_LEVEL OFF)
endif()

option(BUILD_SHARED_LIBS "Build stress library as a shared library" ON)
option(STRESS_BUILD_CLI "Build stress command-line executable" ${STRESS_IS_TOP_LEVEL})
option(STRESS_BUILD_TESTS "Build stress test suite" ${STRESS_IS_TOP_LEVEL})
option(STRESS_BUILD_EXAMPLES "Build stress example executables" OFF)
option(STRESS_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(STRESS_ENABLE_FUZZER "Build libFuzzer target (requires Clang)" OFF)

if(MSVC)
    add_compile_options(/W4)
elseif(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    add_compile_options(-Wall -Wextra -Wpedantic)
    if(STRESS_ENABLE_SANITIZERS)
        add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=address,undefined")
        set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fsanitize=address,undefined")
    endif()
endif()

set(PROJECT_LIB_NAME stress)
find_library(MATH_LIBRARY m)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# Create library
add_library(stress_lib stress.c)
add_library(stress::stress ALIAS stress_lib)
target_include_directories(stress_lib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
if(MATH_LIBRARY)
    target_link_libraries(stress_lib PRIVATE ${MATH_LIBRARY})
endif()
set_target_properties(stress_lib PROPERTIES
    OUTPUT_NAME "${PROJECT_LIB_NAME}"
    EXPORT_NAME stress
    VERSION ${STRESS_GIT_TAG}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    C_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)
if(BUILD_SHARED_LIBS)
    target_compile_definitions(stress_lib PRIVATE STRESS_BUILDING_DLL)
else()
    target_compile_definitions(stress_lib PUBLIC STRESS_STATIC)
endif()

# Create executable
if(STRESS_BUILD_CLI)
    add_executable(stress main.c)
    target_link_libraries(stress PRIVATE stress_lib)
    install(TARGETS stress
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

# CMake package config & installation
set(STRESS_CMAKE_CONFIG_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/stress")

install(TARGETS stress_lib
        EXPORT stressTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES stress.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(EXPORT stressTargets
        FILE stressTargets.cmake
        NAMESPACE stress::
        DESTINATION ${STRESS_CMAKE_CONFIG_DIR})

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/stressConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/stressConfig.cmake"
    INSTALL_DESTINATION "${STRESS_CMAKE_CONFIG_DIR}"
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/stressConfigVersion.cmake"
    VERSION ${STRESS_GIT_TAG}
    COMPATIBILITY SameMajorVersion
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/stressConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/stressConfigVersion.cmake"
    DESTINATION "${STRESS_CMAKE_CONFIG_DIR}"
)

# pkg-config file
if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
    set(STRESS_PC_LIBDIR "${CMAKE_INSTALL_LIBDIR}")
else()
    set(STRESS_PC_LIBDIR "\${prefix}/${CMAKE_INSTALL_LIBDIR}")
endif()
if(IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
    set(STRESS_PC_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}")
else()
    set(STRESS_PC_INCLUDEDIR "\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}")
endif()
if(MATH_LIBRARY)
    set(STRESS_PC_LIBS_PRIVATE "-lm")
else()
    set(STRESS_PC_LIBS_PRIVATE "")
endif()
if(BUILD_SHARED_LIBS)
    set(STRESS_PC_EXTRA_CFLAGS "")
else()
    set(STRESS_PC_EXTRA_CFLAGS " -DSTRESS_STATIC")
endif()

configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/pkgconfig/stress.pc.in"
    "${CMAKE_CURRENT_BINARY_DIR}/stress.pc"
    @ONLY
)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/stress.pc"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/pkgconfig")

if(STRESS_BUILD_TESTS)
    enable_testing()
    add_executable(test_stress tests/test_stress.c)
    target_link_libraries(test_stress PRIVATE stress_lib)
    if(MATH_LIBRARY)
        target_link_libraries(test_stress PRIVATE ${MATH_LIBRARY})
    endif()
    if(STRESS_BUILD_CLI)
        target_compile_definitions(test_stress PRIVATE STRESS_CLI_PATH="$<TARGET_FILE:stress>")
        add_dependencies(test_stress stress)
    endif()
    add_test(NAME test_stress COMMAND test_stress)

    add_executable(fuzz_stress_smoke tests/fuzz_stress.c)
    target_link_libraries(fuzz_stress_smoke PRIVATE stress_lib)
    if(MATH_LIBRARY)
        target_link_libraries(fuzz_stress_smoke PRIVATE ${MATH_LIBRARY})
    endif()
    add_test(NAME fuzz_stress_smoke COMMAND fuzz_stress_smoke)
endif()

if(STRESS_ENABLE_FUZZER)
    if(NOT CMAKE_C_COMPILER_ID MATCHES "Clang")
        message(FATAL_ERROR "STRESS_ENABLE_FUZZER requires Clang")
    endif()
    add_executable(fuzz_stress tests/fuzz_stress.c stress.c)
    target_include_directories(fuzz_stress PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_compile_definitions(fuzz_stress PRIVATE STRESS_STATIC STRESS_LIBFUZZER)
    target_compile_options(fuzz_stress PRIVATE -fsanitize=fuzzer,address,undefined -fno-omit-frame-pointer -g -O1)
    set_target_properties(fuzz_stress PROPERTIES LINK_FLAGS "-fsanitize=fuzzer,address,undefined")
    if(MATH_LIBRARY)
        target_link_libraries(fuzz_stress PRIVATE ${MATH_LIBRARY})
    endif()
endif()

if(STRESS_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

find_package(Doxygen QUIET)
if(DOXYGEN_FOUND AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile")
    file(READ "${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile" _stress_doxyfile_in)
    set(_stress_doxyfile_out "${CMAKE_CURRENT_BINARY_DIR}/Doxyfile")
    file(WRITE "${_stress_doxyfile_out}"
         "${_stress_doxyfile_in}\nOUTPUT_DIRECTORY = \"${CMAKE_CURRENT_BINARY_DIR}/docs\"\nPROJECT_NUMBER = \"${PROJECT_VERSION}\"\n")
    add_custom_target(docs
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_CURRENT_BINARY_DIR}/docs"
        COMMAND "${DOXYGEN_EXECUTABLE}" "${_stress_doxyfile_out}"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        COMMENT "Generating API documentation with Doxygen"
        VERBATIM
    )
endif()
