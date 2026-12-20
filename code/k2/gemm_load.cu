// gemm_load.cu — Đề tài 22, K2. Tải GPU bật/tắt theo lịch trên CLOCK_MONOTONIC của host.
// Dùng: gemm_load <t_start_mono_s> <P_s> <w_s> <n> <edges_out.csv>
//   pulse i: on tại t_start + i*P, off tại t_start + i*P + w. Khi "on": phóng liên tục kernel FMA ~2 ms
//   (đồng bộ kiểu blocking để CPU ngủ). Ghi thời điểm on thật (lúc phóng kernel đầu) và off thật (sau sync cuối).
// Biên dịch: nvcc -O2 -o gemm_load gemm_load.cu
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <cuda_runtime.h>

__global__ void fma_kernel(float *out, int iters) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    float a = 1.0f + i * 1e-7f, b = 0.999999f, c = 1e-7f;
    float x0 = a, x1 = a + 1, x2 = a + 2, x3 = a + 3;
    for (int k = 0; k < iters; ++k) {
        x0 = fmaf(x0, b, c); x1 = fmaf(x1, b, c); x2 = fmaf(x2, b, c); x3 = fmaf(x3, b, c);
    }
    out[i] = x0 + x1 + x2 + x3;
}

static double now_mono() {
    timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}
static void sleep_until(double t) {
    for (;;) {
        double d = t - now_mono();
        if (d <= 0) return;
        if (d > 0.002) { timespec ts; double s = d - 0.001; ts.tv_sec = (time_t)s; ts.tv_nsec = (long)((s - ts.tv_sec) * 1e9); nanosleep(&ts, 0); }
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: gemm_load t_start P w n edges.csv [iters]\n"); return 2; }
    double t0 = atof(argv[1]), P = atof(argv[2]), w = atof(argv[3]);
    int n = atoi(argv[4]);
    int iters = argc > 6 ? atoi(argv[6]) : 4000;
    cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync);
    const int blocks = 64, threads = 256;
    float *d; cudaMalloc(&d, blocks * threads * sizeof(float));
    fma_kernel<<<blocks, threads>>>(d, 10); cudaDeviceSynchronize();   // khởi động context trước lịch
    FILE *f = fopen(argv[5], "w");
    fprintf(f, "i,t_on_sched,t_on,t_off_sched,t_off,kernels\n");
    for (int i = 0; i < n; ++i) {
        double on_s = t0 + i * P, off_s = on_s + w;
        sleep_until(on_s);
        double ton = now_mono();
        int k = 0;
        while (now_mono() < off_s) { fma_kernel<<<blocks, threads>>>(d, iters); cudaDeviceSynchronize(); ++k; }
        double toff = now_mono();
        fprintf(f, "%d,%.6f,%.6f,%.6f,%.6f,%d\n", i, on_s, ton, off_s, toff, k);
    }
    fclose(f);
    cudaError_t e = cudaGetLastError();
    if (e != cudaSuccess) { fprintf(stderr, "cuda error %s\n", cudaGetErrorString(e)); return 1; }
    return 0;
}
