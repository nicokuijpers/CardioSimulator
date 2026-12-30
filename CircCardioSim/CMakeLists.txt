
cmake_minimum_required(VERSION 3.20)

project(CardioSimulator LANGUAGES CXX)

# --------------------------------------------------
# C++ configuration
# --------------------------------------------------

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

# --------------------------------------------------
# Compiler
# --------------------------------------------------

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    add_compile_options(-Wall -Wextra)
endif()

# --------------------------------------------------
# Dependencies
# --------------------------------------------------

find_package(SFML 3 REQUIRED COMPONENTS Graphics)

# --------------------------------------------------
# Flex scanner
# --------------------------------------------------

find_program(FLEX_EXECUTABLE flex REQUIRED)

set(FLEX_OUTPUT
    "${CMAKE_CURRENT_BINARY_DIR}/scanner_lex.cpp"
)

add_custom_command(
    OUTPUT ${FLEX_OUTPUT}

    COMMAND ${FLEX_EXECUTABLE}
            -o ${FLEX_OUTPUT}
            ${CMAKE_CURRENT_SOURCE_DIR}/scanner.l

    DEPENDS
        scanner.l
        tokens.h

    COMMENT "Generating Flex scanner"
    VERBATIM
)

# --------------------------------------------------
# Display: abstract interface and colormap
# --------------------------------------------------

add_library(cardio_display
    Display/display.cpp
    Display/colormap.cpp
)

target_include_directories(cardio_display
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/Display
)

# --------------------------------------------------
# Display: SFML implementation
# --------------------------------------------------

add_library(cardio_display_sfml
    Display/display_sfml.cpp
)

target_include_directories(cardio_display_sfml
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/Display
)

target_link_libraries(cardio_display_sfml
    PUBLIC
        cardio_display
        SFML::Graphics
)

# --------------------------------------------------
# Simulation source files
# --------------------------------------------------

file(GLOB COMMON_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp"
)

# Exclude main program and the checked-in generated
# scanner: we use the scanner generated in build/.
list(FILTER COMMON_SOURCES EXCLUDE REGEX
    "/(cardio|scanner_lex)\\.cpp$"
)

# --------------------------------------------------
# Executable
# --------------------------------------------------

add_executable(cardio
    cardio.cpp
    ${COMMON_SOURCES}
    ${FLEX_OUTPUT}
)

target_include_directories(cardio PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/Display
    ${CMAKE_CURRENT_BINARY_DIR}
)

target_link_libraries(cardio
    PRIVATE
        cardio_display_sfml
)

# --------------------------------------------------
# Output directory
# --------------------------------------------------

set_target_properties(cardio PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY
    "${CMAKE_BINARY_DIR}/Bin"
)

# --------------------------------------------------
# Copy fonts to executable directory
# --------------------------------------------------

add_custom_command(TARGET cardio POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
            "${CMAKE_CURRENT_SOURCE_DIR}/fonts"
            "$<TARGET_FILE_DIR:cardio>/fonts"
    COMMENT "Copying fonts"
)
