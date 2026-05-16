cmake_minimum_required(VERSION 3.16)
project(ConvectionMesh LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT DEFINED BREW_PREFIX)
  set(BREW_PREFIX "/opt/homebrew" CACHE PATH "Homebrew installation prefix")
endif()

find_path(GMSH_INCLUDE_DIR gmsh.h
  HINTS ${BREW_PREFIX}/include
)

find_library(GMSH_LIBRARY NAMES gmsh
  HINTS ${BREW_PREFIX}/lib
)

if(NOT GMSH_INCLUDE_DIR OR NOT GMSH_LIBRARY)
  message(FATAL_ERROR "Gmsh не найден! Проверь, что выполнено: brew install gmsh")
endif()

add_executable(mesh_gmsh mesh_gmsh.cpp)

target_include_directories(mesh_gmsh PRIVATE ${GMSH_INCLUDE_DIR})
target_link_libraries(mesh_gmsh PRIVATE ${GMSH_LIBRARY})

message(STATUS "GMSH Include: ${GMSH_INCLUDE_DIR}")
message(STATUS "GMSH Library: ${GMSH_LIBRARY}")