cmake_minimum_required(VERSION 3.16)
project(FastMath LANGUAGES CXX)
add_compile_options($<IF:$<CXX_COMPILER_ID:MSVC>,/fp:fast,-ffast-math>)

set(ADELAIDE_WITH_OCCT OFF)
add_subdirectory(../.. adelaide)
add_executable(fast_math main.cpp)
target_link_libraries(fast_math PRIVATE Adelaide::adelaide)
