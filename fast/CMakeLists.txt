cmake_minimum_required(VERSION 3.16)
project(SplitAlignerFast VERSION 0.2.0 LANGUAGES C CXX)
# Source builds should be optimized without asking first-time users for flags.
# An explicit Debug build or a multi-configuration generator remains supported.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
 set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(SAF_BUILD_COMMIT "unknown" CACHE STRING "Verified source revision to record in CLI manifests")
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
option(SAF_SANITIZE "Enable address and undefined behavior sanitizers" OFF)
option(SAF_TEST_PORTABILITY_BRANCHES "Exercise portable popcount and close-before-delete spool on POSIX" OFF)
if(SAF_TEST_PORTABILITY_BRANCHES)
 add_compile_definitions(SAF_TEST_PORTABLE_POPCOUNT SAF_TEST_NAMED_SPOOL)
endif()
if(SAF_SANITIZE)
 if(MSVC)
  message(FATAL_ERROR "SAF_SANITIZE requires a GCC/Clang sanitizer toolchain")
 endif()
 add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
 add_link_options(-fsanitize=address,undefined)
endif()
find_package(Threads REQUIRED)
find_package(OpenSSL 1.1 REQUIRED)
add_library(saf_shared SHARED src/fast_core.cpp src/fast_c_api.cpp)
set_target_properties(saf_shared PROPERTIES OUTPUT_NAME splitaligner_fast)
set_target_properties(saf_shared PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
target_include_directories(saf_shared PUBLIC include)
add_library(saf_static STATIC src/fast_core.cpp src/fast_c_api.cpp)
set_target_properties(saf_static PROPERTIES OUTPUT_NAME splitaligner_fast)
if(WIN32)
 # A DLL import library and static archive both end in .lib under MSVC.
 set_target_properties(saf_static PROPERTIES OUTPUT_NAME splitaligner_fast_static)
 add_compile_definitions(NOMINMAX WIN32_LEAN_AND_MEAN)
endif()
if(MSVC)
 add_compile_options(/utf-8)
endif()
target_include_directories(saf_static PUBLIC include)
add_library(saf_collision STATIC src/fast_core.cpp src/fast_c_api.cpp)
target_compile_definitions(saf_collision PRIVATE SAF_TEST_FORCE_HASH_COLLISION)
target_include_directories(saf_collision PUBLIC include)
foreach(t saf_shared saf_static saf_collision)
 if(MSVC)
  target_compile_options(${t} PRIVATE /W4 /utf-8)
 else()
  target_compile_options(${t} PRIVATE -Wall -Wextra -Wpedantic)
 endif()
endforeach()
add_executable(native_tests tests/native_tests.cpp)
target_link_libraries(native_tests PRIVATE saf_static Threads::Threads)
add_executable(collision_tests tests/native_tests.cpp)
target_link_libraries(collision_tests PRIVATE saf_collision Threads::Threads)
add_executable(c_smoke tests/native_c_smoke.c)
target_link_libraries(c_smoke PRIVATE saf_shared)
set_target_properties(c_smoke PROPERTIES LINKER_LANGUAGE CXX)
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/cli.cpp")
 # Compile the CLI once. CMake owns both executable names, including incremental
 # rebuilds, configuration-specific paths, installation, RPATH and clean rules.
 add_library(saf_cli OBJECT src/cli.cpp)
 target_link_libraries(saf_cli PRIVATE saf_static OpenSSL::Crypto)
 target_compile_definitions(saf_cli PRIVATE SAF_BUILD_COMMIT="${SAF_BUILD_COMMIT}")
 foreach(cli splitalignerfast saf)
  add_executable(${cli} $<TARGET_OBJECTS:saf_cli>)
  target_link_libraries(${cli} PRIVATE saf_static OpenSSL::Crypto)
  if(MINGW)
   target_link_options(${cli} PRIVATE -municode)
  endif()
 endforeach()
 # Building the public entry point also supplies the legacy saf command.
 add_dependencies(splitalignerfast saf)
endif()
enable_testing()
add_test(NAME native COMMAND native_tests)
add_test(NAME collision COMMAND collision_tests)
add_test(NAME c_abi COMMAND c_smoke)
add_executable(platform_tests tests/platform_tests.cpp)
target_include_directories(platform_tests PRIVATE src)
add_test(NAME platform COMMAND platform_tests)

add_executable(memory_benchmark tests/memory_benchmark.cpp)
target_link_libraries(memory_benchmark PRIVATE saf_shared)

include(GNUInstallDirs)
install(TARGETS splitalignerfast saf saf_shared saf_static
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES adapters/splitaligner_fast.py DESTINATION ${CMAKE_INSTALL_DATADIR}/SplitAlignerFast/python)
install(FILES LICENSE README.md CITATION.cff RELEASE_NOTES.md DESTINATION ${CMAKE_INSTALL_DATADIR}/SplitAlignerFast)
install(DIRECTORY docs DESTINATION ${CMAKE_INSTALL_DATADIR}/SplitAlignerFast)
install(DIRECTORY examples DESTINATION ${CMAKE_INSTALL_DATADIR}/SplitAlignerFast
        PATTERN "quickstart.sh" EXCLUDE)
install(PROGRAMS examples/quickstart.sh DESTINATION ${CMAKE_INSTALL_DATADIR}/SplitAlignerFast/examples)


option(SAF_REQUIRE_PYTHON_TESTS "Require Python for a complete validation run" OFF)
if(SAF_REQUIRE_PYTHON_TESTS)
 find_package(Python3 3.8 COMPONENTS Interpreter REQUIRED)
else()
 find_package(Python3 3.8 COMPONENTS Interpreter QUIET)
endif()
if(Python3_Interpreter_FOUND)
  add_test(NAME python_binding
           COMMAND ${CMAKE_COMMAND} -E env SAF_LIBRARY=$<TARGET_FILE:saf_shared>
                   PYTHONDONTWRITEBYTECODE=1 ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_binding.py)
  add_test(NAME cli_layered_groups
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_layered_groups.py $<TARGET_FILE:splitalignerfast>)
  add_test(NAME cli_inputs
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli_inputs.py $<TARGET_FILE:splitalignerfast>)
  add_test(NAME cli_support_tree
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_support_tree.py $<TARGET_FILE:splitalignerfast>)
  add_test(NAME cli_fusion_matrix
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_fusion_matrix.py $<TARGET_FILE:splitalignerfast>)
  add_test(NAME cli_quartet
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_quartet_example.py $<TARGET_FILE:splitalignerfast>)
  add_test(NAME cli_windows_port
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_windows_port.py $<TARGET_FILE:splitalignerfast>)
  add_test(NAME cli_names
           COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli_names.py
                   $<TARGET_FILE:splitalignerfast> $<TARGET_FILE:saf>)
endif()
