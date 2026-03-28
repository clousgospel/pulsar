cmake_minimum_required(VERSION 3.20)
project(PULSAR VERSION 1.0 LANGUAGES CXX CUDA C)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(/usr/local/include/wfa2lib)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -march=native -pthread")

set(CMAKE_CUDA_ARCHITECTURES 80 86) 

find_package(Threads REQUIRED)

add_executable(pulsar 
    src/main.cpp 
    src/PulsarAligner.cpp 
    src/CudaWorker.cu
)

target_link_libraries(pulsar PRIVATE Threads::Threads hts wfa cuda cudart)
