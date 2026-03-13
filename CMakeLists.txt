cmake_minimum_required(VERSION 3.10)
project(MyPalabosExample LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_BUILD_TYPE Release)

# ---------------------------------------------------------------
# 1. Palabos source paths
# ---------------------------------------------------------------
set(PALABOS_SRC_DIR "/usr/local/include/palabos/src")
set(PALABOS_EXT_DIR "/usr/local/include/palabos/externalLibraries")

# ---------------------------------------------------------------
# 2. Collect all Palabos + external library sources
# ---------------------------------------------------------------
file(GLOB_RECURSE PLB_SOURCES
    "${PALABOS_SRC_DIR}/*.cpp"
    "${PALABOS_EXT_DIR}/*.cpp"
)

# ---------------------------------------------------------------
# 3. Build Palabos as a static library  (plb_library.lib)
# ---------------------------------------------------------------
add_library(plb_library STATIC ${PLB_SOURCES})

set_target_properties(plb_library PROPERTIES SUFFIX ".lib")

target_include_directories(plb_library PUBLIC
    ${PALABOS_SRC_DIR}
    ${PALABOS_EXT_DIR}
)

# Serial build — no MPI
target_compile_definitions(plb_library PUBLIC
    PLB_USE_POSIX
)

# -Wno-narrowing silences the old Eigen uint→int warnings in externalLibraries.
# -fpermissive allows the same in older template code without hard errors.
target_compile_options(plb_library PRIVATE
    -O3
    -Wno-unused-parameter
    -Wno-deprecated-declarations
    -Wno-narrowing
    -fpermissive
)

# ---------------------------------------------------------------
# 4. Simulation executable
# ---------------------------------------------------------------
add_executable(example
    emScattering.cpp
)

target_include_directories(example PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${PALABOS_SRC_DIR}
    ${PALABOS_EXT_DIR}
)

target_compile_definitions(example PRIVATE
    PLB_USE_POSIX
)

target_compile_options(example PRIVATE
    -O3
    -Wno-unused-parameter
    -Wno-deprecated-declarations
    -Wno-narrowing
)

# ---------------------------------------------------------------
# 5. Link
# ---------------------------------------------------------------
target_link_libraries(example plb_library)

# ---------------------------------------------------------------
# 6. Create output/ directory next to the binary
# ---------------------------------------------------------------
add_custom_command(TARGET example POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory
        "$<TARGET_FILE_DIR:example>/output"
    COMMENT "Creating output/ directory"
)
