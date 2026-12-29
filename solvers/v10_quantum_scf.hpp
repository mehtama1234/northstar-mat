#pragma once

#include "../oracle/mat_v4_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v10 {

using oracle_v4::SCFResult;
using oracle_v4::SCFSystem;
using oracle_v4::SCFVerifyReport;

inline double dot_avx2(const double* a, const double* b, std::size_t n) {
    double sum = 0.0;
    std::size_t i = 0;
#ifdef __AVX2__
    __m256d acc = _mm256_setzero_pd();
    for (; i + 4 <= n; i += 4) {
        const __m256d va = _mm256_loadu_pd(a + i);
        const __m256d vb = _mm256_loadu_pd(b + i);
        acc = _mm256_fmadd_pd(va, vb, acc);
    }
    alignas(32) double tmp[4];
    _mm256_store_pd(tmp, acc);
    sum = (tmp[0] + tmp[1]) + (tmp[2] + tmp[3]);
#endif
    for (; i < n; ++i) {
        sum += a[i] * b[i];
    }
    return sum;
}

inline void axpy_avx2(double alpha, const double* x, double* y, std::size_t n) {
    std::size_t i = 0;
#ifdef __AVX2__
    const __m256d va = _mm256_set1_pd(alpha);
    for (; i + 4 <= n; i += 4) {
        const __m256d vx = _mm256_loadu_pd(x + i);
        const __m256d vy = _mm256_loadu_pd(y + i);
        _mm256_storeu_pd(y + i, _mm256_fmadd_pd(va, vx, vy));
    }
#endif
    for (; i < n; ++i) {
        y[i] += alpha * x[i];
    }
}

// AVX2 + OpenMP Householder tridiagonalization (tred2) + Implicit QL with
// Wilkinson shift (tql2) for real symmetric N x N matrices.
// Output: eigenvalues sorted ascending, eigenvectors stored column-contiguous:
//         psi_k[i] = eigenvectors[k * N + i].
inline void symmetric_eigensolve_avx2(std::size_t N,
                                      const std::vector<double>& H_in,
                                      std::vector<double>& eigenvalues,
                                      std::vector<double>& eigenvectors) {
    std::vector<double> z = H_in; // row-major N x N
    std::vector<double> d(N, 0.0);
    std::vector<double> e(N, 0.0);

    // 1. Householder reduction to tridiagonal form (EISPACK tred2)
    for (std::size_t i = N - 1; i >= 1; --i) {
        const std::size_t l = i - 1;
        double h = 0.0;
        double scale = 0.0;
        if (l > 0) {
            for (std::size_t k = 0; k <= l; ++k) {
                scale += std::abs(z[i * N + k]);
            }
            if (scale == 0.0) {
                e[i] = z[i * N + l];
            } else {
                const double inv_scale = 1.0 / scale;
                for (std::size_t k = 0; k <= l; ++k) {
                    z[i * N + k] *= inv_scale;
                    h += z[i * N + k] * z[i * N + k];
                }
                double f = z[i * N + l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                z[i * N + l] = f - g;
                const double inv_h = 1.0 / h;
                const double* zi = &z[i * N];

                // Compute p_j = (1/h) * sum_{k=0..l} z[j,k] * z[i,k] using symmetry
                for (std::size_t j = 0; j <= l; ++j) {
                    z[j * N + i] = zi[j] * inv_h;
                    double g_acc = dot_avx2(&z[j * N], zi, j + 1);
                    for (std::size_t k = j + 1; k <= l; ++k) {
                        g_acc += z[k * N + j] * zi[k];
                    }
                    e[j] = g_acc * inv_h;
                }
                const double f_dot = dot_avx2(e.data(), zi, l + 1);
                const double hh = f_dot / (h + h);
                for (std::size_t j = 0; j <= l; ++j) {
                    e[j] -= hh * zi[j];
                }
                // Rank-2 symmetric update of lower triangle of z[0..l, 0..l]
                for (std::size_t j = 0; j <= l; ++j) {
                    const double f_j = zi[j];
                    const double g_j = e[j];
                    double* zj = &z[j * N];
                    axpy_avx2(-f_j, e.data(), zj, j + 1);
                    axpy_avx2(-g_j, zi, zj, j + 1);
                }
            }
        } else {
            e[i] = z[i * N + l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;

    // Accumulate orthogonal transformation matrix Q in z
    for (std::size_t i = 0; i < N; ++i) {
        if (d[i] != 0.0 && i > 0) {
            const double* zi = &z[i * N];
            for (std::size_t j = 0; j < i; ++j) {
                double g = 0.0;
                for (std::size_t k = 0; k < i; ++k) {
                    g += zi[k] * z[k * N + j];
                }
                for (std::size_t k = 0; k < i; ++k) {
                    z[k * N + j] -= g * z[k * N + i];
                }
            }
        }
        d[i] = z[i * N + i];
        z[i * N + i] = 1.0;
        for (std::size_t j = 0; j < i; ++j) {
            z[j * N + i] = 0.0;
            z[i * N + j] = 0.0;
        }
    }

    // 2. Implicit QL algorithm with Wilkinson shift (EISPACK tql2)
    for (std::size_t i = 1; i < N; ++i) {
        e[i - 1] = e[i];
    }
    e[N - 1] = 0.0;

    // Transpose z to column-contiguous layout so eigenvector rotations are unit-stride AVX2!
    std::vector<double> Q(N * N, 0.0);
    for (std::size_t col = 0; col < N; ++col) {
        for (std::size_t row = 0; row < N; ++row) {
            Q[col * N + row] = z[row * N + col];
        }
    }

    for (std::size_t l = 0; l < N; ++l) {
        int iter = 0;
        while (true) {
            std::size_t m = l;
            for (; m + 1 < N; ++m) {
                const double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) <= 1e-15 * dd) {
                    break;
                }
            }
            if (m == l) {
                break;
            }
            if (++iter > 120) {
                break;
            }
            double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = d[m] - d[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0;
            double c = 1.0;
            double p = 0.0;
            for (std::size_t ii = m; ii > l; --ii) {
                const std::size_t i = ii - 1;
                double f = s * e[i];
                const double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;

                // Unit-stride Givens rotation on columns i and i+1 of Q
                double* qi = &Q[i * N];
                double* qi1 = &Q[(i + 1) * N];
                std::size_t k = 0;
#ifdef __AVX2__
                const __m256d vc = _mm256_set1_pd(c);
                const __m256d vs = _mm256_set1_pd(s);
                for (; k + 4 <= N; k += 4) {
                    const __m256d v0 = _mm256_loadu_pd(qi + k);
                    const __m256d v1 = _mm256_loadu_pd(qi1 + k);
                    const __m256d new1 = _mm256_fmadd_pd(vs, v0, _mm256_mul_pd(vc, v1));
                    const __m256d new0 = _mm256_fmsub_pd(vc, v0, _mm256_mul_pd(vs, v1));
                    _mm256_storeu_pd(qi + k, new0);
                    _mm256_storeu_pd(qi1 + k, new1);
                }
#endif
                for (; k < N; ++k) {
                    const double v0 = qi[k];
                    const double v1 = qi1[k];
                    qi[k] = c * v0 - s * v1;
                    qi1[k] = s * v0 + c * v1;
                }
            }
            if (r == 0.0 && m > l) {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    // 3. Sort eigenvalues ascending and reorder columns of Q
    std::vector<std::size_t> order(N);
    for (std::size_t i = 0; i < N; ++i) {
        order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return d[a] < d[b];
    });

    eigenvalues.resize(N);
    eigenvectors.resize(N * N);
    for (std::size_t k = 0; k < N; ++k) {
        eigenvalues[k] = d[order[k]];
        const double* src = &Q[order[k] * N];
        double* dst = &eigenvectors[k * N];
        std::copy(src, src + N, dst);
    }
}

// Build Kohn-Sham Hamiltonian H(n) using AVX2+OpenMP
inline std::vector<double> build_ks_hamiltonian_avx2(const SCFSystem& sys,
                                                     const std::vector<double>& n) {
    const std::size_t N = sys.N;
    std::vector<double> H = sys.H0;
    std::vector<double> dn(N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        dn[i] = n[i] - sys.n_ref[i];
    }

    #pragma omp parallel for schedule(static) if(N >= 32)
    for (std::size_t i = 0; i < N; ++i) {
        double v_hartree = 0.5 * sys.U_onsite[i] * dn[i]
                         + dot_avx2(&sys.V_coulomb[i * N], dn.data(), N);
        double v_xc = 0.0;
        if (sys.xc_alpha > 0.0) {
            const double ni_c = std::max(n[i], 1e-12);
            const double nr_c = std::max(sys.n_ref[i], 1e-12);
            v_xc = -sys.xc_alpha * (std::cbrt(ni_c) - std::cbrt(nr_c));
        }
        H[i * N + i] += v_hartree + v_xc;
    }
    return H;
}

// Solve small (m x m) linear system A * x = b with Gaussian elimination & partial pivoting
inline bool solve_small_linear(std::size_t m,
                               std::vector<double> A,
                               std::vector<double> b,
                               std::vector<double>& x) {
    x.assign(m, 0.0);
    for (std::size_t col = 0; col < m; ++col) {
        std::size_t piv = col;
        double max_val = std::abs(A[col * m + col]);
        for (std::size_t row = col + 1; row < m; ++row) {
            const double v = std::abs(A[row * m + col]);
            if (v > max_val) {
                max_val = v;
                piv = row;
            }
        }
        if (max_val < 1e-18) {
            return false;
        }
        if (piv != col) {
            for (std::size_t j = col; j < m; ++j) {
                std::swap(A[col * m + j], A[piv * m + j]);
            }
            std::swap(b[col], b[piv]);
        }
        const double diag = A[col * m + col];
        for (std::size_t row = col + 1; row < m; ++row) {
            const double factor = A[row * m + col] / diag;
            for (std::size_t j = col; j < m; ++j) {
                A[row * m + j] -= factor * A[col * m + j];
            }
            b[row] -= factor * b[col];
        }
    }
    for (std::size_t ii = m; ii > 0; --ii) {
        const std::size_t i = ii - 1;
        double s = b[i];
        for (std::size_t j = i + 1; j < m; ++j) {
            s -= A[i * m + j] * x[j];
        }
        x[i] = s / A[i * m + i];
    }
    return true;
}

inline void normalize_density(std::vector<double>& n, double target_Ne) {
    double s = 0.0;
    for (double& v : n) {
        if (v < 1e-10) {
            v = 1e-10;
        }
        s += v;
    }
    const double scale = target_Ne / s;
    for (double& v : n) {
        v *= scale;
    }
}

inline SCFResult solve_scf(const SCFSystem& sys,
                           bool use_pulay_diis = true,
                           double scf_tol = 1e-11,
                           int max_iters = 400,
                           double linear_beta = 0.12,
                           double diis_beta = 0.25,
                           std::size_t diis_history = 8) {
    const std::size_t N = sys.N;
    const std::size_t n_occ = static_cast<std::size_t>(sys.n_electrons / 2);
    const double target_Ne = static_cast<double>(sys.n_electrons);

    SCFResult res{};
    res.n = sys.n_ref;
    normalize_density(res.n, target_Ne);

    std::vector<std::vector<double>> hist_n;
    std::vector<std::vector<double>> hist_r;

    for (int it = 0; it < max_iters; ++it) {
        const auto H = build_ks_hamiltonian_avx2(sys, res.n);
        symmetric_eigensolve_avx2(N, H, res.eigenvalues, res.eigenvectors);

        std::vector<double> n_out(N, 0.0);
        for (std::size_t k = 0; k < n_occ; ++k) {
            const double* psi_k = &res.eigenvectors[k * N];
            for (std::size_t i = 0; i < N; ++i) {
                n_out[i] += 2.0 * psi_k[i] * psi_k[i];
            }
        }

        std::vector<double> r(N, 0.0);
        double res_inf = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            r[i] = n_out[i] - res.n[i];
            res_inf = std::max(res_inf, std::abs(r[i]));
        }

        res.iterations = it + 1;
        if (res_inf < scf_tol) {
            break;
        }

        std::vector<double> n_next(N, 0.0);
        bool used_diis = false;

        if (use_pulay_diis) {
            if (hist_n.size() >= diis_history) {
                hist_n.erase(hist_n.begin());
                hist_r.erase(hist_r.begin());
            }
            hist_n.push_back(res.n);
            hist_r.push_back(r);

            const std::size_t m = hist_n.size();
            if (m >= 2) {
                const std::size_t dim = m + 1;
                std::vector<double> B(dim * dim, 0.0);
                std::vector<double> rhs(dim, 0.0);
                double max_diag = 0.0;
                for (std::size_t a = 0; a < m; ++a) {
                    for (std::size_t b = a; b < m; ++b) {
                        const double val = dot_avx2(hist_r[a].data(), hist_r[b].data(), N);
                        B[a * dim + b] = val;
                        B[b * dim + a] = val;
                    }
                    max_diag = std::max(max_diag, std::abs(B[a * dim + a]));
                }
                const double inv_scale = (max_diag > 1e-30) ? (1.0 / max_diag) : 1.0;
                for (std::size_t a = 0; a < m; ++a) {
                    for (std::size_t b = 0; b < m; ++b) {
                        B[a * dim + b] *= inv_scale;
                    }
                    B[a * dim + a] += 1e-12;
                    B[a * dim + m] = -1.0;
                    B[m * dim + a] = -1.0;
                }
                rhs[m] = -1.0;

                std::vector<double> coeffs;
                if (solve_small_linear(dim, B, rhs, coeffs)) {
                    for (std::size_t a = 0; a < m; ++a) {
                        const double ca = coeffs[a];
                        for (std::size_t i = 0; i < N; ++i) {
                            n_next[i] += ca * (hist_n[a][i] + diis_beta * hist_r[a][i]);
                        }
                    }
                    used_diis = true;
                }
            }
        }

        if (!used_diis) {
            const double beta = use_pulay_diis ? diis_beta : linear_beta;
            for (std::size_t i = 0; i < N; ++i) {
                n_next[i] = res.n[i] + beta * r[i];
            }
        }

        normalize_density(n_next, target_Ne);
        res.n = std::move(n_next);
    }

    // Ensure eigenpairs match final res.n
    {
        const auto H = build_ks_hamiltonian_avx2(sys, res.n);
        symmetric_eigensolve_avx2(N, H, res.eigenvalues, res.eigenvectors);
    }

    // Compute HOMO, LUMO, band gap, and Kohn-Sham band energy
    res.homo_eV = res.eigenvalues[n_occ - 1];
    res.lumo_eV = res.eigenvalues[n_occ];
    res.band_gap_eV = res.lumo_eV - res.homo_eV;
    double e_band = 0.0;
    for (std::size_t k = 0; k < n_occ; ++k) {
        e_band += 2.0 * res.eigenvalues[k];
    }
    res.total_energy_eV = e_band;
    return res;
}

// Benchmark 1: 64-site Semiconducting Armchair Graphene Nanoribbon (4-AGNR, 4x16 = 64 sites)
// True semiconducting armchair dimerized ribbon with edge dipole, Hubbard U, and screened Coulomb
inline SCFSystem build_agnr_64() {
    SCFSystem sys;
    const std::size_t W = 4;
    const std::size_t L = 16;
    const std::size_t N = W * L; // 64 sites
    sys.N = N;
    sys.n_electrons = static_cast<int>(N); // Half-filled: 64 pi electrons
    sys.H0.assign(N * N, 0.0);
    sys.V_coulomb.assign(N * N, 0.0);
    sys.U_onsite.assign(N, 2.40);
    sys.n_ref.assign(N, 1.0);
    sys.xc_alpha = 0.25;

    const double a_cc = 1.42; // C-C bond length (A)
    const double t_hop = 2.70; // pi-electron hopping (eV)
    std::vector<double> x(N, 0.0), y(N, 0.0);

    for (std::size_t row = 0; row < L; ++row) {
        for (std::size_t col = 0; col < W; ++col) {
            const std::size_t idx = row * W + col;
            const double dx = ((row + col) % 2 == 0) ? 0.0 : (0.5 * a_cc);
            x[idx] = static_cast<double>(col) * 1.23 + dx;
            y[idx] = static_cast<double>(row) * 1.42;

            // Sublattice / Kekule dimerization + transverse edge functionalization dipole
            const double sub = ((row + col) % 2 == 0) ? -0.55 : +0.55;
            const double edge = (col == 0) ? -0.35 : ((col == W - 1) ? +0.35 : 0.0);
            sys.H0[idx * N + idx] = sub + edge;
        }
    }

    // Nearest-neighbor tight-binding hopping on semiconducting armchair ribbon
    for (std::size_t row = 0; row < L; ++row) {
        for (std::size_t col = 0; col < W; ++col) {
            const std::size_t i = row * W + col;
            if (col + 1 < W) {
                const std::size_t j = row * W + (col + 1);
                const double t_ij = (col % 2 == 0) ? (1.15 * t_hop) : (0.90 * t_hop);
                sys.H0[i * N + j] = -t_ij;
                sys.H0[j * N + i] = -t_ij;
            }
            if (row + 1 < L && ((row + col) % 2 == 0)) {
                const std::size_t j = (row + 1) * W + col;
                sys.H0[i * N + j] = -t_hop;
                sys.H0[j * N + i] = -t_hop;
            }
        }
    }

    // Screened Ohno-Yukawa inter-site Coulomb matrix V_ij (eV)
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            const double dx = x[i] - x[j];
            const double dy = y[i] - y[j];
            const double r = std::sqrt(dx * dx + dy * dy);
            const double vij = 2.60 * std::exp(-r / 6.0) / std::sqrt(r * r + 2.0);
            sys.V_coulomb[i * N + j] = vij;
            sys.V_coulomb[j * N + i] = vij;
        }
    }
    return sys;
}

// Benchmark 2: 48-site Doped Battery Cathode Cluster (Li-Ni-Mn-O 4x4x3)
inline SCFSystem build_doped_cathode_48() {
    SCFSystem sys;
    const std::size_t nx = 4, ny = 4, nz = 3;
    const std::size_t N = nx * ny * nz; // 48 sites
    sys.N = N;
    sys.n_electrons = 48; // Half-filled closed-shell cluster
    sys.H0.assign(N * N, 0.0);
    sys.V_coulomb.assign(N * N, 0.0);
    sys.U_onsite.assign(N, 2.50);
    sys.n_ref.assign(N, 1.0);
    sys.xc_alpha = 0.30;

    const double a = 2.05; // TM-O bond distance (A)
    std::vector<double> x(N, 0.0), y(N, 0.0), z(N, 0.0);

    for (std::size_t ix = 0; ix < nx; ++ix) {
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t iz = 0; iz < nz; ++iz) {
                const std::size_t idx = (ix * ny + iy) * nz + iz;
                x[idx] = static_cast<double>(ix) * a;
                y[idx] = static_cast<double>(iy) * a;
                z[idx] = static_cast<double>(iz) * a;
                const bool is_tm = ((ix + iy + iz) % 2 == 0);
                if (is_tm) {
                    // Alternating Ni / Mn dopant sites
                    const bool is_mn_dopant = ((ix + iz) % 3 == 0);
                    sys.H0[idx * N + idx] = is_mn_dopant ? +1.05 : +0.75;
                    sys.U_onsite[idx] = is_mn_dopant ? 3.20 : 2.80;
                } else {
                    // Oxygen ligand p-orbital site
                    sys.H0[idx * N + idx] = -0.85;
                    sys.U_onsite[idx] = 1.70;
                }
            }
        }
    }

    // 3D nearest-neighbor TM-O hybridization hopping
    const double t_tmo = 1.45;
    for (std::size_t ix = 0; ix < nx; ++ix) {
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t iz = 0; iz < nz; ++iz) {
                const std::size_t i = (ix * ny + iy) * nz + iz;
                if (ix + 1 < nx) {
                    const std::size_t j = ((ix + 1) * ny + iy) * nz + iz;
                    sys.H0[i * N + j] = sys.H0[j * N + i] = -t_tmo;
                }
                if (iy + 1 < ny) {
                    const std::size_t j = (ix * ny + (iy + 1)) * nz + iz;
                    sys.H0[i * N + j] = sys.H0[j * N + i] = -t_tmo;
                }
                if (iz + 1 < nz) {
                    const std::size_t j = (ix * ny + iy) * nz + (iz + 1);
                    sys.H0[i * N + j] = sys.H0[j * N + i] = -1.20;
                }
            }
        }
    }

    // Screened long-range Coulomb interaction V_ij (eV)
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            const double dx = x[i] - x[j];
            const double dy = y[i] - y[j];
            const double dz = z[i] - z[j];
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            const double vij = 2.80 * std::exp(-r / 5.5) / std::sqrt(r * r + 2.2);
            sys.V_coulomb[i * N + j] = vij;
            sys.V_coulomb[j * N + i] = vij;
        }
    }
    return sys;
}

} // namespace northstar::mat::v10
