find_package(GTest QUIET)
if(NOT GTest_FOUND)
    if(POLICY CMP0135)
        cmake_policy(SET CMP0135 NEW)
    endif()
    include(FetchContent)
    FetchContent_Declare(googletest
        URL https://github.com/google/googletest/releases/download/v1.17.0/googletest-1.17.0.tar.gz
        URL_HASH SHA256=65fab701d9829d38cb77c14acdc431d2108bfdbf8979e40eb8ae567edf10b27c)
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
endif()
include(GoogleTest)

add_executable(adelaide_tests
    cdt_test.cpp
    front_test.cpp
    materials_test.cpp
    predicates_test.cpp
    sizes_test.cpp
    triangulate_test.cpp)
target_include_directories(adelaide_tests PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(adelaide_tests PRIVATE adelaide GTest::gtest_main)
if(NOT MSVC)
    target_compile_options(adelaide_tests PRIVATE -ffp-contract=off) # like the library
endif()
if(ADELAIDE_WITH_OCCT)
    target_sources(adelaide_tests PRIVATE occt_materials_test.cpp occt_test.cpp)
    target_link_libraries(adelaide_tests PRIVATE TKBO TKPrim TKTopAlgo TKGeomBase)
endif()
gtest_discover_tests(adelaide_tests)
