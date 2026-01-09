#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <fstream>
#include <string>
#include <cufft.h>

#define CUDA_CHECK(cmd)                                                           \
    do                                                                            \
    {                                                                             \
        cudaError_t e = cmd;                                                      \
        if (e != cudaSuccess)                                                     \
        {                                                                         \
            std::cerr << "CUDA error at " << __FILE__ << ":" << __LINE__ << " - " \
                      << cudaGetErrorString(e) << std::endl;                      \
            exit(EXIT_FAILURE);                                                   \
        }                                                                         \
    } while (0)

#define CUFFT_CHECK(cmd)                                                            \
    do                                                                              \
    {                                                                               \
        cufftResult e = cmd;                                                        \
        if (e != CUFFT_SUCCESS)                                                     \
        {                                                                           \
            std::cerr << "CUFFT error at " << __FILE__ << ":" << __LINE__          \
                      << " - cufft error code: " << e << std::endl;                \
            exit(EXIT_FAILURE);                                                     \
        }                                                                           \
    } while (0)


// Grid size and related constants
#define NX 256
#define NY 128
#define NZ 128
#define N (NX * NY * NZ)
#define NX_COMPLEX (NX / 2 + 1)

// Simulation parameters
#define DT 0.00001f // Time step
#define N_ORIENT 2
#define M_b 1.0f
#define M_t 1000.0f
#define LAMBDA 1000.0f // L is a common macro; renamed to avoid conflicts
#define KAPPA_C 1.0f
#define KAPPA_H 1.0f
#define PI 3.141592653589793f
#define E 2.0f
#define STEPS 2000000
#define A 0.5f
#define c0 0.5f

// Thread/block configuration
#define THREADS 1024
#define SIZE_FFT (NZ * NY * NX_COMPLEX)
#define BLOCKS_FFT ((SIZE_FFT + THREADS - 1) / THREADS)
#define BLOCKS_N ((N + THREADS - 1) / THREADS)
#define BLOCKS_ETA ((N * N_ORIENT + THREADS - 1) / THREADS)
#define BLOCKS_ETA_FFT ((N_ORIENT * NZ * NY * NX_COMPLEX + THREADS - 1) / THREADS)

const char *cufftGetErrorString(cufftResult error)
{
    switch (error)
    {
    case CUFFT_SUCCESS:
        return "CUFFT_SUCCESS";
    case CUFFT_INVALID_PLAN:
        return "CUFFT_INVALID_PLAN";
    case CUFFT_ALLOC_FAILED:
        return "CUFFT_ALLOC_FAILED";
    case CUFFT_INVALID_TYPE:
        return "CUFFT_INVALID_TYPE";
    case CUFFT_INVALID_VALUE:
        return "CUFFT_INVALID_VALUE";
    case CUFFT_INTERNAL_ERROR:
        return "CUFFT_INTERNAL_ERROR";
    case CUFFT_EXEC_FAILED:
        return "CUFFT_EXEC_FAILED";
    case CUFFT_SETUP_FAILED:
        return "CUFFT_SETUP_FAILED";
    case CUFFT_INVALID_SIZE:
        return "CUFFT_INVALID_SIZE";
    case CUFFT_UNALIGNED_DATA:
        return "CUFFT_UNALIGNED_DATA";
    default:
        return "Unknown CUFFT error";
    }
}

cufftHandle forward, backward;
cufftHandle plan_fwd, plan_inv;

void create_fft_plans()
{
    cufftResult result;

    result = cufftPlan3d(&forward, NZ, NY, NX, CUFFT_R2C);
    if (result != CUFFT_SUCCESS)
    {
        std::cerr << "CUFFT plan - forward creation failed!" << std::endl;
        exit(EXIT_FAILURE);
    }
    result = cufftPlan3d(&backward, NZ, NY, NX, CUFFT_C2R);
    if (result != CUFFT_SUCCESS)
    {
        std::cerr << "CUFFT plan - backward creation failed!" << std::endl;
        exit(EXIT_FAILURE);
    }

    int n[3] = {NZ, NY, NX}; // 3D dimensions
    int inembed[3] = {NZ, NY, NX};
    int onembed[3] = {NZ, NY, NX / 2 + 1};

    int batch = N_ORIENT;

    result = cufftPlanMany(&plan_fwd, 3, n,
                           inembed, 1, NX * NY * NZ,
                           onembed, 1, NZ * NY * (NX / 2 + 1),
                           CUFFT_R2C, batch);

    if (result != CUFFT_SUCCESS)
    {
        std::cerr << "CUFFT plan_fwd creation failed!" << std::endl;
        exit(EXIT_FAILURE);
    }

    result = cufftPlanMany(&plan_inv, 3, n,
                           onembed, 1, NZ * NY * (NX / 2 + 1),
                           inembed, 1, NX * NY * NZ,
                           CUFFT_C2R, batch);

    if (result != CUFFT_SUCCESS)
    {
        std::cerr << "CUFFT plan_inv creation failed!" << std::endl;
        exit(EXIT_FAILURE);
    }
}

__host__ __device__ inline int flat_idx(int x, int y, int z) { return z * NY * NX + y * NX + x; }
__host__ __device__ inline int flat_h_idx(int x, int y, int z, int n) { return n * N + z * NY * NX + y * NX + x; }

void initialize_fields(cufftReal *h_c, cufftReal *d_c, cufftReal *h_eta, cufftReal *d_eta)
{
    std::mt19937 gen(1005);
    std::uniform_real_distribution<> dist(-0.05, 0.05);
    // int c_x = NX/2;
    // int c_y = NY/2;
    // int r = 60;
    for (int z = 0; z < NZ; z++)
    {
        for (int y = 0; y < NY; ++y)
        {
            for (int x = 0; x < NX; ++x)
            {
                int i = flat_idx(x, y, z);
                h_c[i] = c0 + dist(gen);
                for (int n = 0; n < N_ORIENT; n++)
                {
                    int id = flat_h_idx(x, y, z, n);
                    if (x < NX / 2)
                        h_eta[id] = (n == 0) ? 1.0f : 0.0f;
                    else
                        h_eta[id] = (n == 1) ? 1.0f : 0.0f;
                }
            }
        }
    }

    /*std::ifstream in("/content/IC1.bin", std::ios::binary);
    if (!in)
    {
        std::cerr << "Failed to open file!" << std::endl;
        exit(1);
    }

    in.read(reinterpret_cast<char *>(h_eta), N_ORIENT * N * sizeof(float));
    in.close();*/

    cudaMemcpy(d_c, h_c, N * sizeof(cufftReal), cudaMemcpyHostToDevice);
    cudaMemcpy(d_eta, h_eta, N * N_ORIENT * sizeof(cufftReal), cudaMemcpyHostToDevice);
}

__global__ void compute_k_fields(cufftReal *kx, cufftReal *ky, cufftReal *kz, cufftReal *k2, cufftReal *k4)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < N; i += stride)
    {
        int z = i / (NY * NX);
        int rem = i % (NY * NX);
        int y = rem / NX;
        int x = rem % NX;

        int _kx = (x <= NX / 2) ? x : x - NX;
        int _ky = (y <= NY / 2) ? y : y - NY;
        int _kz = (z <= NZ / 2) ? z : z - NZ;

        kx[i] = 2.0f * PI * _kx / NX;
        ky[i] = 2.0f * PI * _ky / NY;
        kz[i] = 2.0f * PI * _kz / NZ;

        k2[i] = kx[i] * kx[i] + ky[i] * ky[i] + kz[i] * kz[i];
        k4[i] = k2[i] * k2[i];
    }
}

__device__ cufftReal f0_prime(cufftReal c)
{
    return 2.0 * c * (1 - c) * (1 - 2 * c);
}

__device__ cufftReal m_c(cufftReal c) { return 1.0 + 0.5 * c * c - 0.25 * c * c * (1 - c) * (1 - c); }
__device__ cufftReal m_c_prime(cufftReal c) { return 1.0 * c - 0.25 * (2 * c - 6 * c * c + 4 * c * c * c); }

__global__ void compute_derivatives(const cufftReal *__restrict__ d_eta, const cufftReal *__restrict__ d_c, cufftReal *d_gc, cufftReal *d_d_eta, cufftReal *d_Mc)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < N; i += stride)
    {
        cufftReal c_val = d_c[i];
        int z = i / (NY * NX);
        int rem = i % (NY * NX);
        int y = rem / NX;
        int x = rem % NX;
        cufftReal hi2_sum = 0.0f, hi4_sum = 0.0f, hij2_sum = 0.0f;
        cufftReal sum = 0.0f;
        cufftReal h_vals[N_ORIENT];

        // Load eta values
        for (int n = 0; n < N_ORIENT; ++n)
        {
            h_vals[n] = d_eta[flat_h_idx(x, y, z, n)];
        }

        for (int n = 0; n < N_ORIENT; ++n)
        {
            cufftReal h = h_vals[n];
            hi2_sum += h * h;
            hi4_sum += h * h * h * h;

            cufftReal dh = -h + (h * h * h);
            cufftReal temp = 0.0f;

            for (int m = 0; m < N_ORIENT; ++m)
            {
                if (m > n)
                {
                    hij2_sum += h * h * h_vals[m] * h_vals[m];
                    sum += h_vals[n] * h_vals[n] * h_vals[m] * h_vals[m];
                }

                if (m != n)
                    temp += h_vals[m] * h_vals[m];
            }

            dh += 2.0f * E * h * temp;
            dh *= m_c(c_val);
            d_d_eta[flat_h_idx(x, y, z, n)] = dh;
        }

        cufftReal hsum = 0.25f + (hi2_sum * (-0.5) + hi4_sum * 0.25 + E * hij2_sum);//corrected
        d_gc[i] = f0_prime(c_val) + m_c_prime(c_val) * hsum;

        // Update mobility Mc[i] using h_vals
        d_Mc[i] = M_b + M_t * sqrtf(fmaxf(0.0f, sum));
    }
}

__global__ void compute_mu_grad_fft(cufftComplex *mu_grad_x_fft, cufftComplex *mu_grad_y_fft, cufftComplex *mu_grad_z_fft, const cufftComplex *g_fft, const cufftComplex *c_fft, const cufftReal *kx, const cufftReal *ky, const cufftReal *kz, const cufftReal *k2)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < SIZE_FFT; i += stride)
    {
        int rem = i % (NY * NX_COMPLEX);
        int z = i /(NY*NX_COMPLEX);
        int x = rem%NX_COMPLEX;
        int y = rem/NX_COMPLEX;
        int j = x + y*NX + z*NY*NX;

        cufftReal val_re = g_fft[i].x + 2 * KAPPA_C * k2[j] * c_fft[i].x;
        cufftReal val_im = g_fft[i].y + 2 * KAPPA_C * k2[j] * c_fft[i].y;

        mu_grad_x_fft[i].x = -kx[j] * val_im;
        mu_grad_x_fft[i].y = kx[j] * val_re;

        mu_grad_y_fft[i].x = -ky[j] * val_im;
        mu_grad_y_fft[i].y = ky[j] * val_re;

        mu_grad_z_fft[i].x = -kz[j] * val_im;
        mu_grad_z_fft[i].y = kz[j] * val_re;
    }
}

__global__ void normalize_and_compute_j(cufftReal *mu_grad_x, cufftReal *mu_grad_y, cufftReal *mu_grad_z, const cufftReal *Mc, cufftReal *j_x, cufftReal *j_y, cufftReal *j_z)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < N; i += stride)
    {
        mu_grad_x[i] /= N;
        mu_grad_y[i] /= N;
        mu_grad_z[i] /= N;

        j_x[i] = Mc[i] * mu_grad_x[i];
        j_y[i] = Mc[i] * mu_grad_y[i];
        j_z[i] = Mc[i] * mu_grad_z[i];
    }
}

__global__ void compute_rhs_fft(cufftComplex *rhs_fft, const cufftComplex *j_x_fft, const cufftComplex *j_y_fft, const cufftComplex *j_z_fft, const cufftReal *kx, const cufftReal *ky, const cufftReal *kz)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < SIZE_FFT; i += stride)
    {
        int rem = i % (NY * NX_COMPLEX);
        int z = i /(NY*NX_COMPLEX);
        int x = rem%NX_COMPLEX;
        int y = rem/NX_COMPLEX;
        int j = x + y*NX + z*NY*NX;

        cufftReal jx_re = j_x_fft[i].x;
        cufftReal jx_im = j_x_fft[i].y;

        cufftReal jy_re = j_y_fft[i].x;
        cufftReal jy_im = j_y_fft[i].y;

        cufftReal jz_re = j_z_fft[i].x;
        cufftReal jz_im = j_z_fft[i].y;

        rhs_fft[i].x = -kx[j] * jx_im - ky[j] * jy_im - kz[j] * jz_im;
        rhs_fft[i].y = kx[j] * jx_re + ky[j] * jy_re + kz[j] * jz_re;
    }
}

__global__ void update_c_fft(cufftComplex *c_fft, const cufftComplex *rhs_fft, const cufftReal *k2, const cufftReal *k4)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < SIZE_FFT; i += stride)
    {
        int rem = i % (NY * NX_COMPLEX);
        int z = i /(NY*NX_COMPLEX);
        int x = rem%NX_COMPLEX;
        int y = rem/NX_COMPLEX;
        int j = x + y*NX + z*NY*NX;
        cufftReal denom = 1.0f + A * DT * KAPPA_C * k4[j];
        if (denom < 1e-12f)
            denom = 1e-12f;
        c_fft[i].x = c_fft[i].x + ((DT * rhs_fft[i].x) / denom);
        c_fft[i].y = c_fft[i].y + ((DT * rhs_fft[i].y) / denom);
    }
}

__global__ void update_eta_fft(cufftComplex *eta_fft, const cufftComplex *d_eta_fft, const cufftReal *k2)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < N_ORIENT * SIZE_FFT; i += stride)
    {

        int local_idx = i % (SIZE_FFT);
        int rem = local_idx % (NY * NX_COMPLEX);
        int z = local_idx /(NY*NX_COMPLEX);
        int x = rem%NX_COMPLEX;
        int y = rem/NX_COMPLEX;
        int j = x + y*NX + z*NY*NX;

        cufftReal denom = 1.0f + 2.0f * DT * LAMBDA * KAPPA_H * k2[j];
        if (denom < 1e-12f)
            denom = 1e-12f;
        eta_fft[i].x = (eta_fft[i].x - DT * LAMBDA * d_eta_fft[i].x) / denom;
        eta_fft[i].y = (eta_fft[i].y - DT * LAMBDA * d_eta_fft[i].y) / denom;
    }
}

__global__ void normalize_c(cufftReal *c)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < N; i += stride)
        c[i] = c[i] / N;
}

__global__ void normalize_eta(cufftReal *eta)
{
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = blockDim.x * gridDim.x;
    for (int i = index; i < N * N_ORIENT; i += stride)
        eta[i] = eta[i] / N;
}

void time_step(
    cufftReal *d_c, cufftReal *d_gc, cufftReal *d_mu_grad_x, cufftReal *d_mu_grad_y, cufftReal *d_mu_grad_z,
    cufftReal *d_j_x, cufftReal *d_j_y, cufftReal *d_j_z, cufftComplex *d_c_fft, cufftComplex *d_gc_fft,
    cufftComplex *d_mu_grad_x_fft, cufftComplex *d_mu_grad_y_fft, cufftComplex *d_mu_grad_z_fft, cufftComplex *d_j_x_fft, cufftComplex *d_j_y_fft, cufftComplex *d_j_z_fft,
    cufftComplex *d_rhs_fft, cufftComplex *d_eta_fft, cufftComplex *d_d_eta_fft,
    cufftReal *d_kx, cufftReal *d_ky, cufftReal *d_kz, cufftReal *d_k2, cufftReal *d_k4, cufftReal *d_Mc,
    cufftReal *d_eta, cufftReal *d_d_eta, cufftHandle forward, cufftHandle backward, cufftHandle plan_fwd, cufftHandle plan_inv)
{
    compute_derivatives<<<BLOCKS_N, THREADS>>>(d_eta, d_c, d_gc, d_d_eta, d_Mc);
    cudaDeviceSynchronize();

    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("compute_derivatives Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    // Execute forward FFT on c and gc
    CUFFT_CHECK(cufftExecR2C(forward, d_c, d_c_fft));
    CUFFT_CHECK(cufftExecR2C(forward, d_gc, d_gc_fft));

    // Compute mu_grad_x_fft, mu_grad_y_fft and mu_grad_z_fft
    compute_mu_grad_fft<<<BLOCKS_FFT, THREADS>>>(d_mu_grad_x_fft, d_mu_grad_y_fft, d_mu_grad_z_fft, d_gc_fft, d_c_fft, d_kx, d_ky, d_kz, d_k2);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("compute_mu_grad_fft Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    // Inverse FFT mu_grad_x_fft and mu_grad_y_fft to real space
    CUFFT_CHECK(cufftExecC2R(backward, d_mu_grad_x_fft, d_mu_grad_x));
    CUFFT_CHECK(cufftExecC2R(backward, d_mu_grad_y_fft, d_mu_grad_y));
    CUFFT_CHECK(cufftExecC2R(backward, d_mu_grad_z_fft, d_mu_grad_z));

    // Normalize and compute fluxes j_x, j_y,j_z
    normalize_and_compute_j<<<BLOCKS_N, THREADS>>>(d_mu_grad_x, d_mu_grad_y, d_mu_grad_z, d_Mc, d_j_x, d_j_y, d_j_z);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("normalize_and_compute_j Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    // Forward FFT j_x, j_y and j_z
    CUFFT_CHECK(cufftExecR2C(forward, d_j_x, d_j_x_fft));
    CUFFT_CHECK(cufftExecR2C(forward, d_j_y, d_j_y_fft));
    CUFFT_CHECK(cufftExecR2C(forward, d_j_z, d_j_z_fft));

    // Compute rhs_fft
    compute_rhs_fft<<<BLOCKS_FFT, THREADS>>>(d_rhs_fft, d_j_x_fft, d_j_y_fft, d_j_z_fft, d_kx, d_ky, d_kz);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf(" compute_rhs_fft Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    // Update c_fft
    update_c_fft<<<BLOCKS_FFT, THREADS>>>(d_c_fft, d_rhs_fft, d_k2, d_k4);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("update_c_fft Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    // Inverse FFT c_fft to real c
    CUFFT_CHECK(cufftExecC2R(backward, d_c_fft, d_c));
    normalize_c<<<BLOCKS_N, THREADS>>>(d_c);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("normalize_c Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    // compute h_fft
    CUFFT_CHECK(cufftExecR2C(plan_fwd, d_eta, d_eta_fft));
    CUFFT_CHECK(cufftExecR2C(plan_fwd, d_d_eta, d_d_eta_fft));

    update_eta_fft<<<BLOCKS_ETA_FFT, THREADS>>>(d_eta_fft, d_d_eta_fft, d_k2);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("update_eta_fft Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    CUFFT_CHECK(cufftExecC2R(plan_inv, d_eta_fft, d_eta));
    normalize_eta<<<BLOCKS_ETA, THREADS>>>(d_eta);
    cudaDeviceSynchronize();
    err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf("normalize_eta Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }
}

void write_field_to_binary(const cufftReal *field, size_t size, const std::string &filename)
{
    std::ofstream out(filename, std::ios::binary);
    if (!out)
        return;
    out.write(reinterpret_cast<const char *>(field), size * sizeof(cufftReal));
    out.close();
}

int main()
{
    cufftReal *h_c, *h_eta;
    cufftReal *d_kx, *d_ky, *d_kz, *d_k2, *d_k4;
    cufftReal *d_c, *d_gc, *d_mu_grad_x, *d_mu_grad_y, *d_mu_grad_z, *d_j_x, *d_j_y, *d_j_z, *d_eta, *d_d_eta, *d_Mc;
    cufftComplex *d_c_fft, *d_gc_fft, *d_mu_grad_x_fft, *d_mu_grad_y_fft, *d_mu_grad_z_fft, *d_j_x_fft, *d_j_y_fft, *d_j_z_fft, *d_eta_fft, *d_d_eta_fft, *d_rhs_fft;

    cudaHostAlloc((void **)&h_c, N * sizeof(cufftReal), cudaHostAllocDefault);
    cudaHostAlloc((void **)&h_eta, N * N_ORIENT * sizeof(cufftReal), cudaHostAllocDefault);

    CUDA_CHECK(cudaMalloc((void **)&d_Mc, N * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_kx, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_ky, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_kz, N * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_k2, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_k4, N * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_c, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_gc, N * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_mu_grad_x, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_mu_grad_y, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_mu_grad_z, N * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_j_x, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_j_y, N * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_j_z, N * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_eta, N * N_ORIENT * sizeof(cufftReal)));
    CUDA_CHECK(cudaMalloc((void **)&d_d_eta, N * N_ORIENT * sizeof(cufftReal)));

    CUDA_CHECK(cudaMalloc((void **)&d_c_fft, SIZE_FFT * sizeof(cufftComplex)));
    CUDA_CHECK(cudaMalloc((void **)&d_gc_fft, SIZE_FFT * sizeof(cufftComplex)));

    CUDA_CHECK(cudaMalloc((void **)&d_mu_grad_x_fft, SIZE_FFT * sizeof(cufftComplex)));
    CUDA_CHECK(cudaMalloc((void **)&d_mu_grad_y_fft, SIZE_FFT * sizeof(cufftComplex)));
    CUDA_CHECK(cudaMalloc((void **)&d_mu_grad_z_fft, SIZE_FFT * sizeof(cufftComplex)));

    CUDA_CHECK(cudaMalloc((void **)&d_j_x_fft, SIZE_FFT * sizeof(cufftComplex)));
    CUDA_CHECK(cudaMalloc((void **)&d_j_y_fft, SIZE_FFT * sizeof(cufftComplex)));
    CUDA_CHECK(cudaMalloc((void **)&d_j_z_fft, SIZE_FFT * sizeof(cufftComplex)));

    CUDA_CHECK(cudaMalloc((void **)&d_rhs_fft, SIZE_FFT * sizeof(cufftComplex)));

    CUDA_CHECK(cudaMalloc((void **)&d_eta_fft, N_ORIENT * SIZE_FFT * sizeof(cufftComplex)));
    CUDA_CHECK(cudaMalloc((void **)&d_d_eta_fft, N_ORIENT * SIZE_FFT * sizeof(cufftComplex)));

    // Intialize the initial composition and order parameter
    initialize_fields(h_c, d_c, h_eta, d_eta);

    // create fft plan
    create_fft_plans();

    // Compute the K vectors
    compute_k_fields<<<BLOCKS_N, THREADS>>>(d_kx, d_ky, d_kz, d_k2, d_k4);
    cudaDeviceSynchronize();

    cudaError_t err = cudaGetLastError();
    if (err != cudaSuccess)
    {
        printf(" compute_k_fields Kernel launch failed: %s\n", cudaGetErrorString(err));
        exit(1);
    }

    for (size_t step = 0; step <= STEPS; ++step)
    {
        if (step % (STEPS / 10) == 0)
        {
            cudaMemcpy(h_c, d_c, N * sizeof(cufftReal), cudaMemcpyDeviceToHost);
            cudaMemcpy(h_eta, d_eta, N * N_ORIENT * sizeof(cufftReal), cudaMemcpyDeviceToHost);
            std::cout << "Time: " << step * DT << std::endl;
            write_field_to_binary(h_c, N, "c_new_" + std::to_string(int(step * DT)) + ".bin");
            write_field_to_binary(h_eta, N * N_ORIENT, "h_new_" + std::to_string(int(step * DT)) + ".bin");
        }
        time_step(d_c, d_gc, d_mu_grad_x, d_mu_grad_y, d_mu_grad_z, d_j_x, d_j_y, d_j_z,
                  d_c_fft, d_gc_fft, d_mu_grad_x_fft, d_mu_grad_y_fft, d_mu_grad_z_fft, d_j_x_fft, d_j_y_fft, d_j_z_fft,
                  d_rhs_fft, d_eta_fft, d_d_eta_fft,
                  d_kx, d_ky, d_kz, d_k2, d_k4, d_Mc, d_eta, d_d_eta,
                  forward, backward, plan_fwd, plan_inv);
    }

    // Free host pinned memory
    cudaFreeHost(h_c);
    cudaFreeHost(h_eta);

    // Free device memory
    cudaFree(d_Mc);
    cudaFree(d_kx);
    cudaFree(d_ky);
    cudaFree(d_kz);
    cudaFree(d_k2);
    cudaFree(d_k4);

    cudaFree(d_c);
    cudaFree(d_gc);
    cudaFree(d_mu_grad_x);
    cudaFree(d_mu_grad_y);
    cudaFree(d_mu_grad_z);
    cudaFree(d_j_x);
    cudaFree(d_j_y);
    cudaFree(d_j_z);
    cudaFree(d_eta);
    cudaFree(d_d_eta);

    cudaFree(d_c_fft);
    cudaFree(d_gc_fft);
    cudaFree(d_mu_grad_x_fft);
    cudaFree(d_mu_grad_y_fft);
    cudaFree(d_mu_grad_z_fft);
    cudaFree(d_j_x_fft);
    cudaFree(d_j_y_fft);
    cudaFree(d_j_z_fft);
    cudaFree(d_eta_fft);
    cudaFree(d_d_eta_fft);

    // Destroy cuFFT plans
    cufftDestroy(forward);
    cufftDestroy(backward);
    cufftDestroy(plan_fwd);
    cufftDestroy(plan_inv);

    return 0;
}