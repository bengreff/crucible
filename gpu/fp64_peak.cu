// The card's achieved FP64 rate (docs/evidence/GPU_PORT.md): independent fused multiply-add chains, 2 flops each,
// timed by CUDA events. Usage: crucible_gpu_fp64_peak [reps]. Short (about 0.1 s of device time per rep).
#include <cuda_runtime.h>

#include <cstdio>
#include <cstdlib>

__global__ void chains(double* out, int iterations, double a, double b) {
    double x[8];
    for(int k = 0; k < 8; ++k) x[k] = threadIdx.x * 1e-3 + k;
    for(int n = 0; n < iterations; ++n)
#pragma unroll
        for(int k = 0; k < 8; ++k) x[k] = fma(x[k], a, b);
    double s = 0;
    for(int k = 0; k < 8; ++k) s += x[k];
    out[blockIdx.x * blockDim.x + threadIdx.x] = s;
}

int main(int argc, char** argv) {
    const int reps = argc > 1 ? std::atoi(argv[1]) : 5;
    cudaDeviceProp p{};
    cudaGetDeviceProperties(&p, 0);
    const int threads = 256, blocks = p.multiProcessorCount * 8, iterations = 4096;
    double* out = nullptr;
    if(cudaMalloc(&out, sizeof(double) * threads * blocks) != cudaSuccess) return 1;
    cudaEvent_t t0, t1;
    cudaEventCreate(&t0); cudaEventCreate(&t1);
    chains<<<blocks, threads>>>(out, 16, 0.999, 1e-3);  // warm-up
    cudaDeviceSynchronize();
    for(int r = 0; r < reps; ++r) {
        cudaEventRecord(t0);
        chains<<<blocks, threads>>>(out, iterations, 0.999, 1e-3);
        cudaEventRecord(t1);
        cudaEventSynchronize(t1);
        float ms = 0;
        cudaEventElapsedTime(&ms, t0, t1);
        const double flops = 2.0 * 8 * iterations * double(threads) * blocks;
        std::printf("fp64 peak rep %d on %s: %.3f ms, %.4e FP64 flops/s (DFMA, 2 flops each)\n", r, p.name, ms, flops / (ms * 1e-3));
    }
    cudaFree(out);
    return cudaGetLastError() == cudaSuccess ? 0 : 1;
}
