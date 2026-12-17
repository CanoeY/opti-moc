project(moc2dcpu-tests)

enable_testing()

# These examples use the standard separate compilation
set( SOURCES_TESTS
    assembly-2d-flat/assemble-2d.cpp
)

set( LIBS_SRC
    getopts/option.cpp
    getopts/tool.cpp
)

foreach( name_src ${SOURCES_TESTS} )
    string( REPLACE ".cpp" "" name "${name_src}" )
    string( REPLACE "/" "_" name "${name}" )  # 将斜杠替换为下划线
    add_executable(${name} ${name_src} ${LIBS_SRC})
    target_link_libraries(${name} libmoc2dcpu)
    set_target_properties(${name} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(${name} ${CMAKE_CURRENT_SOURCE_DIR}/${name})
endforeach()
