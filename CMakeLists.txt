cmake_minimum_required(VERSION 3.24)
project(imu_fusion VERSION 0.1.0 LANGUAGES CXX)

# The library sets no CPU or optimisation flags: the consuming project's toolchain decides those.
add_library(imu_fusion
    src/status.cpp
    src/mahony.cpp
    src/mekf.cpp
    src/vertical_kf.cpp)
add_library(imu_fusion::imu_fusion ALIAS imu_fusion)
target_include_directories(imu_fusion PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(imu_fusion PUBLIC cxx_std_20)
target_compile_options(imu_fusion PRIVATE -Wall -Wextra -Wshadow -Wconversion -Wdouble-promotion)

# Tests and host tools only when this is the top-level project, so the firmware never
# downloads Catch2.
if(PROJECT_IS_TOP_LEVEL)
    option(FUSION_SANITIZE "Build tests with AddressSanitizer and UBSan" OFF)
    option(FUSION_COVERAGE "Build with source-based coverage (Clang)" OFF)
    option(FUSION_WERROR "Treat the library's warnings as errors" OFF)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
    # The library target already exists, so these go on it explicitly as well as on everything
    # defined below.
    if(FUSION_SANITIZE)
        set(_flags -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all)
        add_compile_options(${_flags})
        target_compile_options(imu_fusion PRIVATE ${_flags})
        add_link_options(-fsanitize=address,undefined)
    endif()
    if(FUSION_COVERAGE)
        add_compile_options(-fprofile-instr-generate -fcoverage-mapping)
        target_compile_options(imu_fusion PRIVATE -fprofile-instr-generate -fcoverage-mapping)
        add_link_options(-fprofile-instr-generate)
    endif()
    if(FUSION_WERROR)
        target_compile_options(imu_fusion PRIVATE -Werror)
    endif()

    include(FetchContent)
    FetchContent_Declare(Catch2
        URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.7.1.tar.gz
        URL_HASH SHA256=c991b247a1a0d7bb9c39aa35faf0fe9e19764213f28ffba3109388e62ee0269c
        DOWNLOAD_EXTRACT_TIMESTAMP ON)
    FetchContent_MakeAvailable(Catch2)

    enable_testing()
    add_executable(fusion_tests
        tests/test_math.cpp
        tests/test_attitude_common.cpp
        tests/test_mahony.cpp
        tests/test_mekf.cpp
        tests/test_vertical_kf.cpp)
    target_link_libraries(fusion_tests PRIVATE imu_fusion Catch2::Catch2WithMain)
    target_include_directories(fusion_tests PRIVATE tests)
    target_compile_options(fusion_tests PRIVATE -Wall -Wextra -Wdouble-promotion)
    include(Catch)
    catch_discover_tests(fusion_tests)

    add_executable(fusion-replay tools/replay/replay.cpp)
    target_link_libraries(fusion-replay PRIVATE imu_fusion)
    target_compile_options(fusion-replay PRIVATE -Wall -Wextra)
endif()
