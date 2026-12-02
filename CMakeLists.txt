cmake_minimum_required(VERSION 3.21)
project(stem_geom VERSION 1.0.0 LANGUAGES CXX)

option(STEM_GEOM_NO_EXCEPTIONS_RTTI "Compile stem_geom without C++ exceptions and RTTI" OFF)
option(STEM_GEOM_WARNINGS_AS_ERRORS "Treat compiler warnings as errors in stem_geom" ${PROJECT_IS_TOP_LEVEL})
option(STEM_GEOM_BUILD_TESTS "Build stem_geom unit tests and header purity checks" ${PROJECT_IS_TOP_LEVEL})

if(NOT TARGET keel::keel)
    find_package(keel QUIET CONFIG)
endif()
if(NOT TARGET keel::keel)
    include(FetchContent)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../keel/CMakeLists.txt" AND NOT DEFINED FETCHCONTENT_SOURCE_DIR_KEEL)
        set(FETCHCONTENT_SOURCE_DIR_KEEL "${CMAKE_CURRENT_SOURCE_DIR}/../keel" CACHE PATH "Local keel checkout")
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../keelcpp/keel/CMakeLists.txt" AND NOT DEFINED FETCHCONTENT_SOURCE_DIR_KEEL)
        set(FETCHCONTENT_SOURCE_DIR_KEEL "${CMAKE_CURRENT_SOURCE_DIR}/../../keelcpp/keel" CACHE PATH "Local keel checkout")
    endif()
    if(STEM_GEOM_NO_EXCEPTIONS_RTTI)
        set(KEEL_NO_EXCEPTIONS_RTTI ON CACHE BOOL "" FORCE)
    endif()
    FetchContent_Declare(
        keel
        GIT_REPOSITORY https://github.com/keelcpp/keel.git
        GIT_TAG        4d7151744f7963edfaf5bb50a701efac344f769e
    )
    FetchContent_MakeAvailable(keel)
endif()

add_library(stem_geom STATIC
    src/geom.cpp
)
add_library(stem::geom ALIAS stem_geom)

target_link_libraries(stem_geom PUBLIC keel::keel)

target_compile_features(stem_geom PUBLIC cxx_std_20)
set_target_properties(stem_geom PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
)

target_include_directories(stem_geom PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

if(MSVC)
    if(STEM_GEOM_NO_EXCEPTIONS_RTTI)
        string(REGEX REPLACE "/EH[a-z]+" "" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
        string(REGEX REPLACE "/GR" "" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")
        target_compile_options(stem_geom PUBLIC /EHs-c- /GR-)
        target_compile_definitions(stem_geom PUBLIC _HAS_EXCEPTIONS=0)
    endif()
else()
    if(STEM_GEOM_NO_EXCEPTIONS_RTTI)
        target_compile_options(stem_geom PUBLIC -fno-exceptions -fno-rtti)
    endif()
endif()

if(STEM_GEOM_BUILD_TESTS)
    enable_testing()
endif()

keel_enforce_guidelines(stem_geom
    SCOPE ALL
    BAN_STL ON
    BAN_RAW_INTS ALL
    BAN_RAW_FLOATS ALL
    BAN_ARITHMETIC_STATIC_CAST ALL
    ALLOW_STDEXCEPT OFF
    ALLOWED_ANGLE_PREFIXES "keel/" "stem/"
    HEADERS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/include"
    SCAN_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/src"
    STANDALONE_HEADERS ${STEM_GEOM_BUILD_TESTS}
    TEST_NAME test_guidelines_headers
    WARNINGS ON
    WARNINGS_AS_ERRORS ${STEM_GEOM_WARNINGS_AS_ERRORS}
)

include(CMakePackageConfigHelpers)
install(TARGETS stem_geom EXPORT stem_geomTargets
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin
)
install(DIRECTORY include/stem DESTINATION include)
install(EXPORT stem_geomTargets
    FILE stem_geomTargets.cmake
    NAMESPACE stem::
    DESTINATION lib/cmake/stem_geom
)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/stem_geomConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/stem_geomConfig.cmake"
    INSTALL_DESTINATION lib/cmake/stem_geom
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/stem_geomConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMinorVersion
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/stem_geomConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/stem_geomConfigVersion.cmake"
    DESTINATION lib/cmake/stem_geom
)

if(STEM_GEOM_BUILD_TESTS)
    enable_testing()

    add_executable(test_geom tests/test_geom.cpp)
    target_link_libraries(test_geom PRIVATE stem::geom)
    keel_enforce_guidelines(test_geom
        SCOPE ALL
        BAN_STL ON
        BAN_RAW_INTS ALL
        BAN_RAW_FLOATS ALL
        BAN_ARITHMETIC_STATIC_CAST ALL
        ALLOW_STDEXCEPT OFF
        ALLOWED_ANGLE_PREFIXES "keel/" "stem/"
        WARNINGS ON
        WARNINGS_AS_ERRORS ${STEM_GEOM_WARNINGS_AS_ERRORS}
    )
    add_test(NAME test_geom COMMAND test_geom)

    get_target_property(KEEL_CORE_INC_DIRS keel::keel INTERFACE_INCLUDE_DIRECTORIES)
    set(KEEL_CORE_INC_CLEAN "")
    foreach(IDIR IN LISTS KEEL_CORE_INC_DIRS)
        string(REGEX REPLACE "\\$<BUILD_INTERFACE:([^>]+)>" "\\1" IDIR_STRIPPED "${IDIR}")
        if(NOT IDIR_STRIPPED MATCHES "\\$<INSTALL_INTERFACE:" AND EXISTS "${IDIR_STRIPPED}")
            list(APPEND KEEL_CORE_INC_CLEAN "${IDIR_STRIPPED}")
        endif()
    endforeach()
    string(REPLACE ";" "|" KEEL_DEP_INC_JOINED "${KEEL_CORE_INC_CLEAN}")
    string(REPLACE ";" "|" KEEL_STD_INC_JOINED "${CMAKE_CXX_STANDARD_INCLUDE_DIRECTORIES}")

    add_test(
        NAME test_header_purity
        COMMAND ${CMAKE_COMMAND}
            "-DKEEL_INCLUDE_DIR=${CMAKE_CURRENT_SOURCE_DIR}/include"
            "-DKEEL_DEP_INC_DIRS=${KEEL_DEP_INC_JOINED}"
            "-DCOMPILER_PATH=${CMAKE_CXX_COMPILER}"
            "-DCOMPILER_ID=${CMAKE_CXX_COMPILER_ID}"
            "-DSTD_INC_DIRS=${KEEL_STD_INC_JOINED}"
            "-DCMAKE_BINARY_DIR=${CMAKE_CURRENT_BINARY_DIR}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckHeaderPurity.cmake"
    )
endif()
