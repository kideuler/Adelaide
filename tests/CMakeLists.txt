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
find_package(Threads REQUIRED)

add_executable(adelaide_tests
    cdt_test.cpp
    crossings_test.cpp
    environment_test.cpp
    exact_test.cpp
    front_test.cpp
    materials_test.cpp
    memory.cpp
    predicates_test.cpp
    program_test.cpp
    random_test.cpp
    recover_test.cpp
    robustness_test.cpp
    ruler_test.cpp
    sizes_test.cpp
    stop_test.cpp
    striptree_test.cpp
    surface_random_test.cpp
    surface_robustness_test.cpp
    surface_test.cpp
    tetrahedralize_random_test.cpp
    tetrahedralize_test.cpp
    tets_test.cpp
    triangulate_test.cpp)
target_include_directories(adelaide_tests PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(adelaide_tests PRIVATE adelaide GTest::gtest_main Threads::Threads)
target_compile_options(adelaide_tests PRIVATE ${ADELAIDE_PLAIN_MATH}) # like the library
if(ADELAIDE_WITH_OCCT)
    target_sources(adelaide_tests PRIVATE
        occt_materials_test.cpp
        occt_random_test.cpp
        occt_robustness_test.cpp
        occt_surface_test.cpp
        occt_test.cpp)
    target_link_libraries(adelaide_tests PRIVATE
        TKBO TKFillet TKGeomBase TKOffset TKPrim TKShHealing TKTopAlgo)
endif()
gtest_discover_tests(adelaide_tests)

# Builds a small project around the library, which is compiled with -ffast-math, and runs it.
add_test(NAME ProjectWithFastMath COMMAND ${CMAKE_CTEST_COMMAND}
    --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/fast_math ${CMAKE_CURRENT_BINARY_DIR}/fast_math
    --build-generator ${CMAKE_GENERATOR} --build-config $<CONFIG>
    --build-options -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER} -DCMAKE_BUILD_TYPE=$<CONFIG>
    --test-command fast_math)
set_tests_properties(ProjectWithFastMath PROPERTIES TIMEOUT 300)
