cmake_minimum_required(VERSION 3.10)
project(StressSolver VERSION 1.0.0 LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

option(BUILD_SHARED_LIBS "Build stress library as a shared library" ON)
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

find_library(MATH_LIBRARY m)
include(GNUInstallDirs)

# Create library
add_library(stress_lib stress.c)
target_include_directories(stress_lib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
if(MATH_LIBRARY)
    target_link_libraries(stress_lib PRIVATE ${MATH_LIBRARY})
endif()
set_target_properties(stress_lib PROPERTIES
    OUTPUT_NAME stress
    VERSION ${PROJECT_VERSION}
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
add_executable(stress main.c)
target_link_libraries(stress PRIVATE stress_lib)

# Installation options
install(TARGETS stress_lib stress
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES stress.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

enable_testing()
add_executable(test_stress tests/test_stress.c)
target_link_libraries(test_stress PRIVATE stress_lib)
if(MATH_LIBRARY)
    target_link_libraries(test_stress PRIVATE ${MATH_LIBRARY})
endif()
target_compile_definitions(test_stress PRIVATE STRESS_CLI_PATH="$<TARGET_FILE:stress>")
add_dependencies(test_stress stress)
add_test(NAME test_stress COMMAND test_stress)

add_executable(fuzz_stress_smoke tests/fuzz_stress.c)
target_link_libraries(fuzz_stress_smoke PRIVATE stress_lib)
if(MATH_LIBRARY)
    target_link_libraries(fuzz_stress_smoke PRIVATE ${MATH_LIBRARY})
endif()
add_test(NAME fuzz_stress_smoke COMMAND fuzz_stress_smoke)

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
