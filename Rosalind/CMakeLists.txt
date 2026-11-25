cmake_minimum_required(VERSION 3.16)

project(Rosalind CXX)

# inline variables in Common/*.hpp need C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED true)

# One file per exercise: adding a task to the build means dropping a .cpp into
# Tasks/. Globbing is normally discouraged in CMake, but here it keeps this
# file from drifting out of step with the Visual Studio projects, which is the
# primary build.
file(GLOB TASK_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/Tasks/AlgorithmicHeights/*.cpp"
    "${CMAKE_CURRENT_SOURCE_DIR}/Tasks/BioStronghold/*.cpp")

add_executable(Rosalind
    main.cpp
    Common/BigInteger.cpp
    ../Shared/TaskRegistry.cpp
    ../Shared/TaskRunner.cpp
    ${TASK_SOURCES})

target_include_directories(Rosalind PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../Shared")

# Tasks resolve their input files relative to the working directory and search
# a few levels up, so running from the build folder finds Data/ as well.

# Common/Networking.hpp needs curlpp. Nothing includes it at the moment, so the
# dependency is optional.
# target_link_libraries(Rosalind PRIVATE curlpp curl)
