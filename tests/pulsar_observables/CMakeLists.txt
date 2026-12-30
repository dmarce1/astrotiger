cmake_minimum_required(VERSION 3.20)
project(pulsar_observables LANGUAGES CXX)

enable_testing()
find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
set(observer ../../tools/pulsar_observables)
foreach(program IN ITEMS observe pencil)
  add_executable(${program} ${observer}/${program}.cpp)
  target_include_directories(${program} PRIVATE ../../include)
  target_compile_features(${program} PRIVATE cxx_std_23)
endforeach()
add_test(NAME pulsar_observables COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/check.py $<TARGET_FILE:observe> $<TARGET_FILE:pencil>)
