#pragma once
#include <cuda_runtime.h>
#include <cstddef>

class CudaWorker {
private:
    cudaStream_t stream;
    char *d_sequences, *d_reference;
    int *d_scores;
public:
    CudaWorker();
    ~CudaWorker();
    
    void alignAsync(const char* h_sequences, const char* h_reference, int* h_scores, size_t dataSize);
    void synchronize();
};
