# Out-of-tree consumer of an INSTALLED CySkalyr package (used by scripts/validate.py):
#   cmake -S tests/consumer -B build/consumer -DCMAKE_PREFIX_PATH="<cyskalyr prefix>;<cysokl prefix>"
cmake_minimum_required(VERSION 3.24)
project(CySkalyrConsumer LANGUAGES CXX)
include(../../cmake/MsvcNinja.cmake)

find_package(CySkalyr 0.12 CONFIG REQUIRED) # finds CySokl 0.3.1 through find_dependency
if(NOT TARGET CySkalyr::CySkalyr OR NOT TARGET CySokl::CySokl)
    message(FATAL_ERROR "CySkalyr::CySkalyr / CySokl::CySokl targets missing from the installed package")
endif()
message(STATUS "Found CySkalyr ${CySkalyr_VERSION} at ${CySkalyr_DIR} (CySokl ${CySokl_VERSION} at ${CySokl_DIR})")

add_executable(cyskalyr_consumer main.cpp)
target_link_libraries(cyskalyr_consumer PRIVATE CySkalyr::CySkalyr) # brings C++20, include dirs, CySokl
# The installed headers must stay warning-free in demanding consumer projects.
if(MSVC)
    target_compile_options(cyskalyr_consumer PRIVATE /W4 /WX /permissive-)
else()
    target_compile_options(cyskalyr_consumer PRIVATE -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror)
endif()
