#pragma once

#include "../oracle/mat_v5_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v13 {

using oracle_v5::CahnHilliardParams;
using oracle_v5::CahnHilliardTrajectory;

// Deterministic initial battery-electrode concentration field (mean = c_bar, small spinodal perturbation)
inline std::vector<double> build_electrode_initial_field(std::size_t N,
                                                         double c_bar = 0.0,
                                                         double noise_amp = 0.05,
                                                         std::uint64_t seed = 51301ULL) {
    const std::size_t M = N * N;
    std::vector<double> c(M, 0.0);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> dist(-noise_amp, noise_amp);

    double sum = 0.0;
    for (std::size_t i = 0; i < M; ++i) {
        c[i] = dist(rng);
        sum += c[i];
    }
    const double mean = sum / static_cast<double>(M);
    for (std::size_t i = 0; i < M; ++i) {
        c[i] = c_bar + (c[i] - mean);
    }
    return c;
}

// Compute number of stable energy-dissipative substeps so dt_sub <= 0.01 * dx^4 / (M * eps^2)
inline int compute_stable_substeps(const CahnHilliardParams& p) {
    const double dx2 = p.dx * p.dx;
    const double max_dt_sub = 0.012 * (dx2 * dx2) / (p.mobility * (p.eps * p.eps + 0.25 * dx2));
    const int n_sub = std::max(1, static_cast<int>(std::ceil(p.dt / max_dt_sub)));
    return n_sub;
}

// Reference single-threaded scalar 2D periodic Cahn-Hilliard solver (exact variational stencil)
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline CahnHilliardTrajectory solve_cahn_hilliard_scalar(const CahnHilliardParams& p,
                                                         std::vector<double> c,
                                                         int n_steps,
                                                         int snapshot_stride = 25) {
    const std::size_t N = p.N;
    const std::size_t M = N * N;
    const int n_sub = compute_stable_substeps(p);
    const double dt_sub = p.dt / static_cast<double>(n_sub);
    const double inv_dx2 = 1.0 / (p.dx * p.dx);
    const double eps2_inv_dx2 = (p.eps * p.eps) * inv_dx2;
    const double dt_M_inv_dx2 = dt_sub * p.mobility * inv_dx2;

    CahnHilliardTrajectory traj;
    traj.snapshots.push_back(c);

    std::vector<double> mu(M, 0.0);
    std::vector<double> c_next(M, 0.0);

    for (int step = 0; step < n_steps; ++step) {
        for (int sub = 0; sub < n_sub; ++sub) {
            // Stage 1: discrete chemical potential mu = c^3 - c - eps^2 * lap(c)
            for (std::size_t y = 0; y < N; ++y) {
                const std::size_t yp = (y + 1) % N;
                const std::size_t ym = (y + N - 1) % N;
                const std::size_t row = y * N;
                const std::size_t row_p = yp * N;
                const std::size_t row_m = ym * N;
                for (std::size_t x = 0; x < N; ++x) {
                    const std::size_t xp = (x + 1) % N;
                    const std::size_t xm = (x + N - 1) % N;
                    const double cij = c[row + x];
                    const double lap = c[row + xp] + c[row + xm] + c[row_p + x] + c[row_m + x] - 4.0 * cij;
                    mu[row + x] = cij * cij * cij - cij - eps2_inv_dx2 * lap;
                }
            }

            // Stage 2: mass-conserving conservative update c_new = c + dt_sub * M * lap(mu)
            for (std::size_t y = 0; y < N; ++y) {
                const std::size_t yp = (y + 1) % N;
                const std::size_t ym = (y + N - 1) % N;
                const std::size_t row = y * N;
                const std::size_t row_p = yp * N;
                const std::size_t row_m = ym * N;
                for (std::size_t x = 0; x < N; ++x) {
                    const std::size_t xp = (x + 1) % N;
                    const std::size_t xm = (x + N - 1) % N;
                    const double mij = mu[row + x];
                    const double lap_mu = mu[row + xp] + mu[row + xm] + mu[row_p + x] + mu[row_m + x] - 4.0 * mij;
                    c_next[row + x] = c[row + x] + dt_M_inv_dx2 * lap_mu;
                }
            }
            c.swap(c_next);
        }

        if (snapshot_stride > 0 && (((step + 1) % snapshot_stride == 0) || (step + 1 == n_steps))) {
            traj.snapshots.push_back(c);
        }
    }

    // Final exact discrete chemical potential at c_T
    traj.final_mu = oracle_v5::compute_ch_chemical_potential(p, c);
    return traj;
}

// High-throughput AVX2+FMA+OpenMP 2D periodic Cahn-Hilliard solver with halo-padded rows
// Eliminates all modulo/branching inside inner loops and keeps a single OpenMP parallel region
// across all substeps between recorded snapshots.
inline CahnHilliardTrajectory solve_cahn_hilliard_avx2_omp(const CahnHilliardParams& p,
                                                           std::vector<double> c_init,
                                                           int n_steps,
                                                           int snapshot_stride = 25) {
    const std::size_t N = p.N;
    const std::size_t stride = N + 2; // Halo columns at x=0 (left periodic) and x=N+1 (right periodic)
    const int n_sub = compute_stable_substeps(p);
    const double dt_sub = p.dt / static_cast<double>(n_sub);
    const double inv_dx2 = 1.0 / (p.dx * p.dx);
    const double eps2_inv_dx2 = (p.eps * p.eps) * inv_dx2;
    const double dt_M_inv_dx2 = dt_sub * p.mobility * inv_dx2;

    CahnHilliardTrajectory traj;
    traj.snapshots.push_back(c_init);

    // Padded grids: (N + 2) rows x (N + 2) cols; interior is y in [1..N], x in [1..N]
    std::vector<double> c_pad((N + 2) * stride, 0.0);
    std::vector<double> c_next_pad((N + 2) * stride, 0.0);
    std::vector<double> mu_pad((N + 2) * stride, 0.0);

    for (std::size_t y = 0; y < N; ++y) {
        const double* src = &c_init[y * N];
        double* dst = &c_pad[(y + 1) * stride + 1];
        std::copy(src, src + N, dst);
        dst[-1] = src[N - 1];
        dst[N] = src[0];
    }
    // Periodic top/bottom halo rows
    std::copy(&c_pad[N * stride], &c_pad[(N + 1) * stride], &c_pad[0]);
    std::copy(&c_pad[1 * stride], &c_pad[2 * stride], &c_pad[(N + 1) * stride]);

    auto extract_interior = [&](const std::vector<double>& pad, std::vector<double>& out) {
        out.resize(N * N);
        for (std::size_t y = 0; y < N; ++y) {
            std::copy(&pad[(y + 1) * stride + 1], &pad[(y + 1) * stride + 1 + N], &out[y * N]);
        }
    };

    int step = 0;
    while (step < n_steps) {
        const int chunk = (snapshot_stride > 0)
                              ? std::min(snapshot_stride, n_steps - step)
                              : (n_steps - step);
        const int total_sub = chunk * n_sub;

        double* c_cur = c_pad.data();
        double* c_nxt = c_next_pad.data();
        double* mu_buf = mu_pad.data();

        #pragma omp parallel if (N >= 128)
        {
            for (int s = 0; s < total_sub; ++s) {
                double* A = (s & 1) ? c_nxt : c_cur;
                double* B = (s & 1) ? c_cur : c_nxt;

                // Stage 1: mu = c^3 - c - eps2_inv_dx2 * lap(c)
                #pragma omp for schedule(static)
                for (std::size_t y = 1; y <= N; ++y) {
                    const double* row_c = A + y * stride;
                    const double* row_u = A + (y - 1) * stride;
                    const double* row_d = A + (y + 1) * stride;
                    double* row_mu = mu_buf + y * stride;

                    std::size_t x = 1;
#if defined(__AVX2__) && defined(__FMA__)
                    const __m256d v_four = _mm256_set1_pd(4.0);
                    const __m256d v_eps2 = _mm256_set1_pd(eps2_inv_dx2);
                    for (; x + 3 <= N; x += 4) {
                        const __m256d vc = _mm256_loadu_pd(row_c + x);
                        const __m256d vl = _mm256_loadu_pd(row_c + x - 1);
                        const __m256d vr = _mm256_loadu_pd(row_c + x + 1);
                        const __m256d vu = _mm256_loadu_pd(row_u + x);
                        const __m256d vd = _mm256_loadu_pd(row_d + x);

                        const __m256d sum_nb = _mm256_add_pd(_mm256_add_pd(vl, vr), _mm256_add_pd(vu, vd));
                        const __m256d lap = _mm256_fnmadd_pd(v_four, vc, sum_nb);
                        const __m256d c2 = _mm256_mul_pd(vc, vc);
                        const __m256d poly = _mm256_fmsub_pd(c2, vc, vc); // c^3 - c
                        const __m256d vmu = _mm256_fnmadd_pd(v_eps2, lap, poly);
                        _mm256_storeu_pd(row_mu + x, vmu);
                    }
#endif
                    for (; x <= N; ++x) {
                        const double cij = row_c[x];
                        const double lap = row_c[x - 1] + row_c[x + 1] + row_u[x] + row_d[x] - 4.0 * cij;
                        row_mu[x] = cij * cij * cij - cij - eps2_inv_dx2 * lap;
                    }
                    // Left/right periodic halo columns for mu
                    row_mu[0] = row_mu[N];
                    row_mu[N + 1] = row_mu[1];
                    // Top/bottom periodic halo rows written directly (eliminates extra omp single barrier)
                    if (y == 1) {
                        std::copy(row_mu, row_mu + stride, mu_buf + (N + 1) * stride);
                    } else if (y == N) {
                        std::copy(row_mu, row_mu + stride, mu_buf);
                    }
                }

                // Stage 2: c_next = c + dt_M_inv_dx2 * lap(mu)
                #pragma omp for schedule(static)
                for (std::size_t y = 1; y <= N; ++y) {
                    const double* row_c = A + y * stride;
                    const double* row_m = mu_buf + y * stride;
                    const double* row_mu = mu_buf + (y - 1) * stride;
                    const double* row_md = mu_buf + (y + 1) * stride;
                    double* row_out = B + y * stride;

                    std::size_t x = 1;
#if defined(__AVX2__) && defined(__FMA__)
                    const __m256d v_four = _mm256_set1_pd(4.0);
                    const __m256d v_dtM = _mm256_set1_pd(dt_M_inv_dx2);
                    for (; x + 3 <= N; x += 4) {
                        const __m256d vc = _mm256_loadu_pd(row_c + x);
                        const __m256d vm = _mm256_loadu_pd(row_m + x);
                        const __m256d vml = _mm256_loadu_pd(row_m + x - 1);
                        const __m256d vmr = _mm256_loadu_pd(row_m + x + 1);
                        const __m256d vmu = _mm256_loadu_pd(row_mu + x);
                        const __m256d vmd = _mm256_loadu_pd(row_md + x);

                        const __m256d sum_nb = _mm256_add_pd(_mm256_add_pd(vml, vmr), _mm256_add_pd(vmu, vmd));
                        const __m256d lap_mu = _mm256_fnmadd_pd(v_four, vm, sum_nb);
                        const __m256d vout = _mm256_fmadd_pd(v_dtM, lap_mu, vc);
                        _mm256_storeu_pd(row_out + x, vout);
                    }
#endif
                    for (; x <= N; ++x) {
                        const double mij = row_m[x];
                        const double lap_mu = row_m[x - 1] + row_m[x + 1] + row_mu[x] + row_md[x] - 4.0 * mij;
                        row_out[x] = row_c[x] + dt_M_inv_dx2 * lap_mu;
                    }
                    // Left/right periodic halo columns for c_next
                    row_out[0] = row_out[N];
                    row_out[N + 1] = row_out[1];
                    // Top/bottom periodic halo rows written directly
                    if (y == 1) {
                        std::copy(row_out, row_out + stride, B + (N + 1) * stride);
                    } else if (y == N) {
                        std::copy(row_out, row_out + stride, B);
                    }
                }
            }
        }

        if (total_sub & 1) {
            c_pad.swap(c_next_pad);
        }

        step += chunk;
        std::vector<double> snap;
        extract_interior(c_pad, snap);
        traj.snapshots.push_back(std::move(snap));
    }

    traj.final_mu = oracle_v5::compute_ch_chemical_potential(p, traj.snapshots.back());
    return traj;
}

} // namespace northstar::mat::v13
