cmake_minimum_required(VERSION 3.16)
project(Adelaide VERSION 0.7.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(ADELAIDE_TOP_LEVEL ON)
    if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
        set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    endif()
else()
    set(ADELAIDE_TOP_LEVEL OFF)
endif()

option(ADELAIDE_WITH_OCCT "Accept TopoDS_Face input; needs Open CASCADE 7.6 or later" ON)
option(ADELAIDE_BUILD_PYTHON "Build the Python module; needs Python 3.9 or later" OFF)
option(ADELAIDE_SET_PYTHONPATH "Append the folder of the Python module to PYTHONPATH" ON)
option(ADELAIDE_BUILD_TESTS "Build the unit tests" ${ADELAIDE_TOP_LEVEL})
option(ADELAIDE_BUILD_EXAMPLES "Build the examples" ${ADELAIDE_TOP_LEVEL})
option(ADELAIDE_INSTALL "Add the install rules" ${ADELAIDE_TOP_LEVEL})

include(GNUInstallDirs)

add_library(adelaide
    src/cdt.cpp
    src/crossings.cpp
    src/exact.cpp
    src/cover.cpp
    src/exactpoints.cpp
    src/front.cpp
    src/front3.cpp
    src/improve.cpp
    src/lines.cpp
    src/patchwork.cpp
    src/planes.cpp
    src/predicates.cpp
    src/predicates3.cpp
    src/recover.cpp
    src/refine.cpp
    src/regions.cpp
    src/sheet.cpp
    src/sizes.cpp
    src/skin.cpp
    src/smooth.cpp
    src/snap.cpp
    src/stop.cpp
    src/surface.cpp
    src/survey.cpp
    src/swaps.cpp
    src/tetrahedralize.cpp
    src/tets.cpp
    src/triangulate.cpp)
add_library(Adelaide::adelaide ALIAS adelaide)
target_compile_features(adelaide PUBLIC cxx_std_17)
target_include_directories(adelaide PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
set_target_properties(adelaide PROPERTIES
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
    SOVERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}
    VERSION ${PROJECT_VERSION}
    WINDOWS_EXPORT_ALL_SYMBOLS ON)
# The geometric predicates rely on the rounding of every single operation, even if a project around
# this one is compiled with -ffast-math.
if(MSVC)
    set(ADELAIDE_PLAIN_MATH /fp:precise)
else()
    set(ADELAIDE_PLAIN_MATH -fno-fast-math -ffp-contract=off)
endif()
target_compile_options(adelaide PRIVATE ${ADELAIDE_PLAIN_MATH})

if(ADELAIDE_WITH_OCCT)
    # Lets a project that includes this one link to Open CASCADE too (CMake 3.24 or later).
    set(CMAKE_FIND_PACKAGE_TARGETS_GLOBAL ON)
    find_package(OpenCASCADE QUIET)
    if(NOT OpenCASCADE_FOUND)
        message(FATAL_ERROR "Adelaide: Open CASCADE was not found. Set OpenCASCADE_DIR to the "
            "folder of OpenCASCADEConfig.cmake, or set ADELAIDE_WITH_OCCT=OFF to do without "
            "TopoDS_Face input.")
    endif()
    target_sources(adelaide PRIVATE src/cad.cpp src/occt.cpp src/shell.cpp)
    target_link_libraries(adelaide PUBLIC TKBRep TKG3d TKMath TKernel)
    # The targets of Open CASCADE 7 do not know their headers. See also AdelaideConfig.cmake.in.
    target_include_directories(adelaide SYSTEM PUBLIC
        $<BUILD_INTERFACE:${OpenCASCADE_INCLUDE_DIR}>)
endif()

if(ADELAIDE_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
if(ADELAIDE_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(ADELAIDE_INSTALL)
    include(CMakePackageConfigHelpers)
    set(ADELAIDE_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/Adelaide)
    install(TARGETS adelaide EXPORT AdelaideTargets)
    install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DOCDIR})
    install(FILES include/adelaide/adelaide.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/adelaide)
    if(ADELAIDE_WITH_OCCT)
        install(FILES include/adelaide/occt.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/adelaide)
    endif()
    install(EXPORT AdelaideTargets NAMESPACE Adelaide:: DESTINATION ${ADELAIDE_CMAKE_DIR})
    configure_package_config_file(cmake/AdelaideConfig.cmake.in AdelaideConfig.cmake
        INSTALL_DESTINATION ${ADELAIDE_CMAKE_DIR})
    write_basic_package_version_file(AdelaideConfigVersion.cmake COMPATIBILITY SameMinorVersion)
    install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/AdelaideConfig.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/AdelaideConfigVersion.cmake
        DESTINATION ${ADELAIDE_CMAKE_DIR})
endif()

if(ADELAIDE_BUILD_PYTHON)
    add_subdirectory(python)
endif()
