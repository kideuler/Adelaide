# Part of the Adelaide build, and also a project of its own that uses an installed Adelaide:
#   cmake -S examples -B build -DCMAKE_PREFIX_PATH=<where Adelaide is installed>
cmake_minimum_required(VERSION 3.16)
project(AdelaideExamples LANGUAGES CXX)

if(NOT TARGET Adelaide::adelaide)
    find_package(Adelaide REQUIRED)
endif()

foreach(example mesh1d interfaces grains adaptive tank composite)
    add_executable(${example} ${example}.cpp)
    target_link_libraries(${example} PRIVATE Adelaide::adelaide)
endforeach()
if(ADELAIDE_WITH_OCCT)
    foreach(example faces solder)
        add_executable(${example} ${example}.cpp)
        target_link_libraries(${example} PRIVATE Adelaide::adelaide TKBO TKPrim TKTopAlgo)
    endforeach()
endif()

# These check that their meshes conform to the interfaces.
add_test(NAME interfaces COMMAND interfaces)
add_test(NAME grains COMMAND grains)
add_test(NAME adaptive COMMAND adaptive)
add_test(NAME tank COMMAND tank)
add_test(NAME composite COMMAND composite)
if(ADELAIDE_WITH_OCCT)
    add_test(NAME solder COMMAND solder)
endif()
