set(STRESS_EXAMPLES
    example01
    example02
    example03
    example04
    example05
    example06
    example07
    example08
    example09
    example10
    example11
    example12
    example13
    example14
    example15
)

add_library(example_viz OBJECT example_viz.c)
target_link_libraries(example_viz PRIVATE stress_lib)
if(MATH_LIBRARY)
    target_link_libraries(example_viz PRIVATE ${MATH_LIBRARY})
endif()

foreach(_ex IN LISTS STRESS_EXAMPLES)
    add_executable(${_ex} ${_ex}.c $<TARGET_OBJECTS:example_viz>)
    target_link_libraries(${_ex} PRIVATE stress_lib)
    if(MATH_LIBRARY)
        target_link_libraries(${_ex} PRIVATE ${MATH_LIBRARY})
    endif()
    if(STRESS_BUILD_TESTS)
        add_test(NAME ${_ex} COMMAND ${_ex})
        add_test(NAME ${_ex}_png COMMAND ${_ex} --png "${CMAKE_CURRENT_BINARY_DIR}/${_ex}.png")
    endif()
endforeach()
