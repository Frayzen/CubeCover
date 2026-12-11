cmake_minimum_required(VERSION 3.16)
project(VtkTetReader LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(ENABLE_SANITIZERS "Enable sanitizers" OFF)

if(ENABLE_SANITIZERS)
    add_compile_options(
        -fsanitize=address,undefined
        -fno-omit-frame-pointer
        -g
    )

    add_link_options(
        -fsanitize=address,undefined
    )
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
find_package(VTK REQUIRED COMPONENTS
    CommonCore
    CommonDataModel
    IOLegacy
    IOXML
)

find_package(Eigen3 REQUIRED)

file(GLOB_RECURSE SOURCE_FILES "${CMAKE_SOURCE_DIR}/src/*.cpp")
message(DEBUG "SOURCES: ${SOURCE_FILES}")

add_executable(Hexcentric ${SOURCE_FILES})
target_include_directories(Hexcentric PRIVATE ${CMAKE_SOURCE_DIR}/src)
find_package(OpenMP REQUIRED)

target_link_libraries(Hexcentric PRIVATE Eigen3::Eigen)
target_link_libraries(Hexcentric PRIVATE
    VTK::CommonCore
    VTK::CommonDataModel
    VTK::IOLegacy
    VTK::IOXML
    OpenMP::OpenMP_CXX
)

# find_package(Kokkos 4.2 REQUIRED CONFIG)

vtk_module_autoinit(
    TARGETS Hexcentric
    MODULES
        VTK::CommonCore
        VTK::CommonDataModel
        VTK::IOLegacy
        VTK::IOXML
)

