cmake_minimum_required(VERSION 3.2)
project(pybind_test VERSION 0.1.0)

set(CMAKE_POSITION_INDEPENDENT_CODE ON)

add_subdirectory(pybind11)

pybind11_add_module(cal_loss cal_loss.cpp cal_matrix.cpp GenMatrix.cpp)
target_link_libraries(cal_loss PRIVATE)