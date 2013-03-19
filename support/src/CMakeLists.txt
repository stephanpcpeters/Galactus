cmake_minimum_required(VERSION 2.8)
project(integrator2)

set(SOURCE1 integrator2.cpp )
add_library(integrator2 SHARED ${SOURCE1})

set(SOURCE2 beam2.cpp )
add_library(beam2 SHARED ${SOURCE2})

find_package(PythonLibs)

include_directories(${PYTHON_INCLUDE_PATH})
include_directories(/usr/lib64/python2.6/site-packages/numpy/core/include)
include_directories(/usr/lib64/python2.6/site-packages/numpy/numarray/include)
include_directories(/usr/local/lib/python2.7/dist-packages/PyUblas-2011.1-py2.7-linux-x86_64.egg/include)
include_directories(/net/dawson/data/users/stephan/local/lib64/python2.6/site-packages/PyUblas-2011.1-py2.6-linux-x86_64.egg/include)
include_directories(/Users/users/stephan/local/include/boost)
include_directories(/Users/users/stephan/local/python2.6/numpy)
include_directories(/Users/users/stephan/local/python2.6/Numeric)
include_directories(/Users/users/stephan/local/include)

link_directories(/Users/users/stephan/local/lib)
link_directories(/Users/users/stephan/local/lib64)

target_link_libraries(integrator2 boost_python m)
set_target_properties(integrator2 PROPERTIES PREFIX "")
set_target_properties(integrator2 PROPERTIES LIBRARY_OUTPUT_DIRECTORY ../..)
target_link_libraries(beam2 boost_python m)
set_target_properties(beam2 PROPERTIES PREFIX "")
set_target_properties(beam2 PROPERTIES LIBRARY_OUTPUT_DIRECTORY ../..)
set(CMAKE_CXX_FLAGS "-fopenmp -m128bit-long-double")
