cmake_minimum_required(VERSION 3.16)
project(IntegralStudio LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Qt6 6.2 REQUIRED COMPONENTS Widgets)

add_executable(IntegralStudio main.cpp)
target_link_libraries(IntegralStudio PRIVATE Qt6::Widgets)

if(MINGW)
    target_compile_options(IntegralStudio PRIVATE -Wall -Wextra)
endif()
