project(moc2dcpu-tests)

enable_testing()

# These examples use the standard separate compilation
set( SOURCES_TESTS
    assembly2D/assemble2D_singleNode.cpp
)

set( LIBS_SRC
    getopts/option.cpp
    getopts/tool.cpp
)

foreach( name_src ${SOURCES_TESTS} )
    string( REPLACE ".cpp" "" name "${name_src}" )
    string( REPLACE "/" "_" objname "${name}" )  # 将斜杠替换为下划线
    set(objname "moc2dcpu-${objname}")
    # 如果 name 中包含 /，将其基于 / 分为 folder 和 name 两部分
    string( REGEX MATCH "^(.+)/(.+)$" has_folder ${name} )
    if( has_folder )
        set( folder "${CMAKE_CURRENT_SOURCE_DIR}/${CMAKE_MATCH_1}" )
        set( name "${CMAKE_MATCH_2}" )
    else()
        set( folder ${CMAKE_CURRENT_SOURCE_DIR} )
    endif()

    add_executable(${objname} ${name_src} ${LIBS_SRC})
    target_link_libraries(${objname} libmoc2dcpu)
    set_target_properties(${objname} PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${folder} OUTPUT_NAME ${name})
    add_test(${name} ${folder}/${name})
endforeach()
