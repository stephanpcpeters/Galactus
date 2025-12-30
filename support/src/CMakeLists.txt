cmake_minimum_required(VERSION 2.8)
project(integrator2)

set(SOURCE1 integrator2.cpp)
add_library(integrator2 SHARED ${SOURCE1})

set(SOURCE2 beam2.cpp)
add_library(beam2 SHARED ${SOURCE2})

find_package(PythonLibs 2.7 REQUIRED)
find_package(Boost COMPONENTS python REQUIRED)

# Find numpy include directory
execute_process(
    COMMAND python -c "import numpy; print(numpy.get_include())"
    OUTPUT_VARIABLE NUMPY_INCLUDE_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

# Find PyUblas include directory
execute_process(
    COMMAND python -c "import pyublas; import os; print(os.path.join(os.path.dirname(pyublas.__file__), 'include'))"
    OUTPUT_VARIABLE PYUBLAS_INCLUDE_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
)

include_directories(${PYTHON_INCLUDE_DIRS})
include_directories(${NUMPY_INCLUDE_DIR})
include_directories(${PYUBLAS_INCLUDE_DIR})
include_directories(${Boost_INCLUDE_DIRS})

target_link_libraries(integrator2 ${Boost_LIBRARIES} ${PYTHON_LIBRARIES} m)
set_target_properties(integrator2 PROPERTIES PREFIX "")
set_target_properties(integrator2 PROPERTIES LIBRARY_OUTPUT_DIRECTORY ../..)

target_link_libraries(beam2 ${Boost_LIBRARIES} ${PYTHON_LIBRARIES} m)
set_target_properties(beam2 PROPERTIES PREFIX "")
set_target_properties(beam2 PROPERTIES LIBRARY_OUTPUT_DIRECTORY ../..)

# OpenMP flags (remove problematic -m128bit-long-double flag)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
