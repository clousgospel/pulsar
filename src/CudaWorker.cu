#include "CudaWorker.cuh"

__global__ void pulsarAlignKernel(const char* sequences, const char* reference, int* scores, size_t size) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < size) {
        scores[idx] = 100;
    }
}

CudaWorker::CudaWorker() {
    cudaStreamCreate(&stream);
}

CudaWorker::~CudaWorker() {
    cudaStreamDestroy(stream);
}

void CudaWorker::alignAsync(const char* h_sequences, const char* h_reference, int* h_scores, size_t dataSize) {
    cudaMemcpyAsync(d_sequences, h_sequences, dataSize, cudaMemcpyHostToDevice, stream);
    cudaMemcpyAsync(d_reference, h_reference, dataSize, cudaMemcpyHostToDevice, stream);

    int threads = 256;
    int blocks = (dataSize + threads - 1) / threads;
    
    pulsarAlignKernel<<<blocks, threads, 0, stream>>>(d_sequences, d_reference, d_scores, dataSize);

    cudaMemcpyAsync(h_scores, d_scores, dataSize * sizeof(int), cudaMemcpyDeviceToHost, stream);
}

void CudaWorker::synchronize() {
    cudaStreamSynchronize(stream);
}
