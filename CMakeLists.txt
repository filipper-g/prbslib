# cmake -S . -B build -G Ninja
# ninja -C build

cmake_minimum_required(VERSION 3.16)
project(PRBS LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(PRBS_OPT_FLAGS
    -O3
    -march=native
    -mtune=native
    -flto
    -ffast-math
    -funroll-loops
    -fomit-frame-pointer
)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# Put all build outputs into build/
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
# Default to Release unless explicitly overridden
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# ------------------------------------------------------------------
# Static library
# ------------------------------------------------------------------

#add_library(prbsgen STATIC
#    src/prbsgen.cpp
#)

#target_include_directories(prbsgen
#    PUBLIC
#        ${CMAKE_CURRENT_SOURCE_DIR}/include
#)

#target_link_options(prbsgen PRIVATE -flto)
#target_compile_options(prbsgen PRIVATE ${PRBS_OPT_FLAGS})

# ------------------------------------------------------------------
# Python module (pybind11)
# ------------------------------------------------------------------

find_package(Python3 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 REQUIRED)

pybind11_add_module(prbs src/prbsgen.cpp src/prbspybind.cpp)

#target_link_libraries(prbs PRIVATE prbsgen)

target_compile_options(prbs PRIVATE ${PRBS_OPT_FLAGS})
target_link_options(prbs PRIVATE -flto)

add_custom_command(TARGET prbs POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_FILE:prbs>
        ${CMAKE_SOURCE_DIR}/$<TARGET_FILE_NAME:prbs>
)
