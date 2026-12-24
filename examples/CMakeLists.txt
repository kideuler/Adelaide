# Part of the Adelaide build, and also a project of its own that uses an installed Adelaide:
#   cmake -S examples -B build -DCMAKE_PREFIX_PATH=<where Adelaide is installed>
cmake_minimum_required(VERSION 3.16)
project(AdelaideExamples LANGUAGES CXX)

if(NOT TARGET Adelaide::adelaide)
    find_package(Adelaide REQUIRED)
endif()

add_executable(mesh1d mesh1d.cpp)
target_link_libraries(mesh1d PRIVATE Adelaide::adelaide)

if(ADELAIDE_WITH_OCCT)
    add_executable(faces faces.cpp)
    target_link_libraries(faces PRIVATE Adelaide::adelaide TKPrim TKBO)
endif()
