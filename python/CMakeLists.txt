# The Python module `adelaide`. It needs nothing but Python itself.

# For the python3 of the shell, not for a newer one that is also there.
set(Python3_FIND_UNVERSIONED_NAMES FIRST)
set(Python3_FIND_FRAMEWORK LAST)
set(Python3_FIND_REGISTRY LAST)
if(CMAKE_VERSION VERSION_LESS 3.18)
    find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter Development)
else()
    find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter Development.Module)
endif()
execute_process(
    COMMAND ${Python3_EXECUTABLE} -c
        "import sysconfig; print(sysconfig.get_config_var('EXT_SUFFIX'), end='')"
    OUTPUT_VARIABLE suffix) # like .cpython-313-x86_64-linux-gnu.so

add_library(adelaide_python MODULE module.cpp)
target_link_libraries(adelaide_python PRIVATE adelaide Python3::Module)
target_compile_definitions(adelaide_python PRIVATE
    ADELAIDE_VERSION="${PROJECT_VERSION}"
    $<$<BOOL:${ADELAIDE_WITH_OCCT}>:ADELAIDE_WITH_OCCT>)
set_target_properties(adelaide_python PROPERTIES
    OUTPUT_NAME adelaide
    PREFIX ""
    SUFFIX "${suffix}")

set(pythonpath ${CMAKE_CURRENT_SOURCE_DIR}/pythonpath.py)
if(ADELAIDE_SET_PYTHONPATH)
    # In every build, even if there is nothing to do: the last build or installation counts.
    add_custom_target(adelaide_pythonpath ALL VERBATIM
        COMMAND ${Python3_EXECUTABLE} ${pythonpath} $<TARGET_FILE_DIR:adelaide_python>)
    add_dependencies(adelaide_pythonpath adelaide_python)
endif()

if(ADELAIDE_BUILD_TESTS)
    add_test(NAME Python COMMAND
        ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_adelaide.py)
    set_tests_properties(Python PROPERTIES
        ENVIRONMENT PYTHONPATH=$<TARGET_FILE_DIR:adelaide_python>)
endif()

if(ADELAIDE_INSTALL)
    set(python_dir
        ${CMAKE_INSTALL_LIBDIR}/python${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR}/site-packages)
    # The way to Open CASCADE, and to libadelaide if that is a shared library.
    set_target_properties(adelaide_python PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
    if(APPLE)
        set_property(TARGET adelaide_python APPEND PROPERTY INSTALL_RPATH @loader_path/../..)
    else()
        set_property(TARGET adelaide_python APPEND PROPERTY INSTALL_RPATH $ORIGIN/../..)
    endif()
    install(TARGETS adelaide_python LIBRARY DESTINATION ${python_dir})
    if(ADELAIDE_SET_PYTHONPATH)
        install(CODE "
            if(\"\$ENV{DESTDIR}\" STREQUAL \"\") # else this is only to make a package
                get_filename_component(dir \"${python_dir}\" ABSOLUTE
                    BASE_DIR \"\${CMAKE_INSTALL_PREFIX}\")
                execute_process(COMMAND \"${Python3_EXECUTABLE}\" \"${pythonpath}\" \"\${dir}\")
            endif()")
    endif()
endif()
