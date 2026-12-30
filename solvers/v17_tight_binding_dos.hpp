#pragma once

#include "../oracle/mat_v7_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v17 {

using cpx = oracle_v7::cpx;

namespace detail {

// Exact analytical diagonalization of 2x2 traceless Hermitian matrix [[0, h01], [conj(h01), 0]].
inline void diag_2x2_offdiag(
    const cpx& h01,
    std::vector<double>& evals,
    std::vector<cpx>& evecs) {
    evals.resize(2);
    evecs.resize(4);
    const double r = std::abs(h01);
    evals[0] = -r;
    evals[1] = r;
    if (r > 0.0) {
        const cpx phase = h01 / r;
        const double inv_s2 = 1.0 / std::sqrt(2.0);
        // Band 0 (E = -r): (-phase, 1) / sqrt(2)
        evecs[0] = -phase * inv_s2;
        evecs[1] = cpx(inv_s2, 0.0);
        // Band 1 (E = +r): (phase, 1) / sqrt(2)
        evecs[2] = phase * inv_s2;
        evecs[3] = cpx(inv_s2, 0.0);
    } else {
        evecs[0] = cpx(1.0, 0.0);
        evecs[1] = cpx(0.0, 0.0);
        evecs[2] = cpx(0.0, 0.0);
        evecs[3] = cpx(1.0, 0.0);
    }
}

// Cyclic Hermitian Jacobi eigensolver for general n x n Hermitian matrices.
// Returns sorted ascending eigenvalues and eigenvectors[band * n + orb].
inline void diag_hermitian_jacobi(
    std::vector<cpx> A,
    std::size_t n,
    std::vector<double>& evals,
    std::vector<cpx>& evecs,
    int max_sweeps = 50) {
    std::vector<cpx> V(n * n, cpx(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        V[i * n + i] = cpx(1.0, 0.0);
    }

    double scale = 0.0;
    for (const cpx& z : A) {
        scale = std::max(scale, std::abs(z));
    }
    if (scale == 0.0) scale = 1.0;
    const double tol = 1.0e-15 * scale;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_off = 0.0;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                max_off = std::max(max_off, std::abs(A[p * n + q]));
            }
        }
        if (max_off <= tol) {
            break;
        }

        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const cpx apq = A[p * n + q];
                const double r = std::abs(apq);
                if (r <= tol * 0.1) {
                    continue;
                }
                const cpx u = apq / r; // |u| = 1, apq = r * u
                const cpx uc = std::conj(u);

                const double app = A[p * n + p].real();
                const double aqq = A[q * n + q].real();
                const double tau = (aqq - app) / (2.0 * r);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::hypot(1.0, tau)))
                    : (-1.0 / (-tau + std::hypot(1.0, tau)));
                const double c = 1.0 / std::hypot(1.0, t);
                const double s = t * c;

                A[p * n + p] = cpx(app - t * r, 0.0);
                A[q * n + q] = cpx(aqq + t * r, 0.0);
                A[p * n + q] = cpx(0.0, 0.0);
                A[q * n + p] = cpx(0.0, 0.0);

                for (std::size_t k = 0; k < n; ++k) {
                    if (k == p || k == q) continue;
                    const cpx akp = A[k * n + p];
                    const cpx akq = A[k * n + q];
                    const cpx new_kp = c * akp - s * uc * akq;
                    const cpx new_kq = s * u * akp + c * akq;
                    A[k * n + p] = new_kp;
                    A[p * n + k] = std::conj(new_kp);
                    A[k * n + q] = new_kq;
                    A[q * n + k] = std::conj(new_kq);
                }

                for (std::size_t k = 0; k < n; ++k) {
                    const cpx vkp = V[k * n + p];
                    const cpx vkq = V[k * n + q];
                    V[k * n + p] = c * vkp - s * uc * vkq;
                    V[k * n + q] = s * u * vkp + c * vkq;
                }
            }
        }
    }

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return A[a * n + a].real() < A[b * n + b].real();
    });

    evals.resize(n);
    evecs.resize(n * n);
    for (std::size_t band = 0; band < n; ++band) {
        const std::size_t col = order[band];
        evals[band] = A[col * n + col].real();
        for (std::size_t i = 0; i < n; ++i) {
            evecs[band * n + i] = V[i * n + col];
        }
    }
}

// Gaussian DOS accumulation helper (scalar reference)
inline void accumulate_gaussian_dos(
    double E,
    double E_min,
    double inv_dE,
    double sigma,
    double weight,
    std::vector<double>& dos_g) {
    const std::size_t nbins = dos_g.size();
    const double dE = 1.0 / inv_dE;
    const double inv_2s2 = 0.5 / (sigma * sigma);
    const double pre = weight / (sigma * std::sqrt(2.0 * oracle_v7::PI));
    const double cutoff = 6.0 * sigma;
    const int i_lo = std::max(0, static_cast<int>(std::floor((E - cutoff - E_min) * inv_dE)));
    const int i_hi = std::min(static_cast<int>(nbins) - 1,
                              static_cast<int>(std::ceil((E + cutoff - E_min) * inv_dE)));
    for (int b = i_lo; b <= i_hi; ++b) {
        const double diff = (E_min + static_cast<double>(b) * dE) - E;
        dos_g[static_cast<std::size_t>(b)] += pre * std::exp(-diff * diff * inv_2s2);
    }
}

// Exact Gaussian recurrence accumulation (only 1 std::exp per eigenvalue, bit-close < 1e-13)
inline void accumulate_gaussian_dos_fast(
    double E,
    double E_min,
    double dE,
    double inv_dE,
    double sigma,
    double pre,
    double c_step,
    std::vector<double>& dos_g) {
    const std::size_t nbins = dos_g.size();
    const double inv_s2 = 1.0 / (sigma * sigma);
    const double inv_2s2 = 0.5 * inv_s2;
    const double cutoff = 6.0 * sigma;
    const int i_lo = std::max(0, static_cast<int>(std::floor((E - cutoff - E_min) * inv_dE)));
    const int i_hi = std::min(static_cast<int>(nbins) - 1,
                              static_cast<int>(std::ceil((E + cutoff - E_min) * inv_dE)));
    if (i_lo > i_hi) return;
    const double d0 = (E_min + static_cast<double>(i_lo) * dE) - E;
    double g = pre * std::exp(-d0 * d0 * inv_2s2);
    double r = std::exp(-(d0 * dE + 0.5 * dE * dE) * inv_s2);
    for (int b = i_lo; b <= i_hi; ++b) {
        dos_g[static_cast<std::size_t>(b)] += g;
        g *= r;
        r *= c_step;
    }
}

// Zero-allocation stack 8x8 Hermitian Jacobi (eigenvalues only) for OpenMP k-mesh DOS
inline void diag_hermitian_8x8_evals_stack(
    std::array<cpx, 64>& A,
    std::array<double, 8>& evals,
    int max_sweeps = 40) {
    constexpr std::size_t n = 8;
    double scale = 0.0;
    for (const cpx& z : A) scale = std::max(scale, std::abs(z));
    if (scale == 0.0) scale = 1.0;
    const double tol = 1.0e-15 * scale;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_off = 0.0;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                max_off = std::max(max_off, std::abs(A[p * n + q]));
            }
        }
        if (max_off <= tol) break;

        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const cpx apq = A[p * n + q];
                const double r = std::abs(apq);
                if (r <= tol * 0.1) continue;
                const cpx u = apq / r;
                const cpx uc = std::conj(u);
                const double app = A[p * n + p].real();
                const double aqq = A[q * n + q].real();
                const double tau = (aqq - app) / (2.0 * r);
                const double t = (tau >= 0.0)
                    ? (1.0 / (tau + std::hypot(1.0, tau)))
                    : (-1.0 / (-tau + std::hypot(1.0, tau)));
                const double c = 1.0 / std::hypot(1.0, t);
                const double s = t * c;

                A[p * n + p] = cpx(app - t * r, 0.0);
                A[q * n + q] = cpx(aqq + t * r, 0.0);
                A[p * n + q] = cpx(0.0, 0.0);
                A[q * n + p] = cpx(0.0, 0.0);

                for (std::size_t k = 0; k < n; ++k) {
                    if (k == p || k == q) continue;
                    const cpx akp = A[k * n + p];
                    const cpx akq = A[k * n + q];
                    const cpx new_kp = c * akp - s * uc * akq;
                    const cpx new_kq = s * u * akp + c * akq;
                    A[k * n + p] = new_kp;
                    A[p * n + k] = std::conj(new_kp);
                    A[k * n + q] = new_kq;
                    A[q * n + k] = std::conj(new_kq);
                }
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        evals[i] = A[i * n + i].real();
    }
}

inline void build_silicon_sp3_H_stack(
    const oracle_v7::SiliconSP3Params& p,
    const std::array<double, 3>& k_cart,
    std::array<cpx, 64>& H) {
    H.fill(cpx(0.0, 0.0));
    const double q = 0.25 * p.a_A;
    const double kx = k_cart[0] * q;
    const double ky = k_cart[1] * q;
    const double kz = k_cart[2] * q;
    const double th1 =  kx + ky + kz;
    const double th2 =  kx - ky - kz;
    const double th3 = -kx + ky - kz;
    const double th4 = -kx - ky + kz;
    const cpx e1(std::cos(th1), std::sin(th1));
    const cpx e2(std::cos(th2), std::sin(th2));
    const cpx e3(std::cos(th3), std::sin(th3));
    const cpx e4(std::cos(th4), std::sin(th4));
    const cpx g0 = 0.25 * (e1 + e2 + e3 + e4);
    const cpx g1 = 0.25 * (e1 + e2 - e3 - e4);
    const cpx g2 = 0.25 * (e1 - e2 + e3 - e4);
    const cpx g3 = 0.25 * (e1 - e2 - e3 + e4);

    H[0 * 8 + 0] = cpx(p.E_s, 0.0);
    H[1 * 8 + 1] = cpx(p.E_p, 0.0);
    H[2 * 8 + 2] = cpx(p.E_p, 0.0);
    H[3 * 8 + 3] = cpx(p.E_p, 0.0);
    H[4 * 8 + 4] = cpx(p.E_s, 0.0);
    H[5 * 8 + 5] = cpx(p.E_p, 0.0);
    H[6 * 8 + 6] = cpx(p.E_p, 0.0);
    H[7 * 8 + 7] = cpx(p.E_p, 0.0);

    auto set_pair = [&](std::size_t r, std::size_t c, cpx val) {
        H[r * 8 + c] = val;
        H[c * 8 + r] = std::conj(val);
    };
    set_pair(0, 4, p.V_ss * g0);
    set_pair(0, 5, p.V_sp * g1);
    set_pair(0, 6, p.V_sp * g2);
    set_pair(0, 7, p.V_sp * g3);
    set_pair(1, 4, -p.V_sp * g1);
    set_pair(2, 4, -p.V_sp * g2);
    set_pair(3, 4, -p.V_sp * g3);
    set_pair(1, 5, p.V_xx * g0);
    set_pair(2, 6, p.V_xx * g0);
    set_pair(3, 7, p.V_xx * g0);
    set_pair(1, 6, p.V_xy * g3);
    set_pair(1, 7, p.V_xy * g2);
    set_pair(2, 5, p.V_xy * g3);
    set_pair(2, 7, p.V_xy * g1);
    set_pair(3, 5, p.V_xy * g2);
    set_pair(3, 6, p.V_xy * g1);
}

} // namespace detail

// ============================================================================
// 1. 2D Graphene Honeycomb Band Structure (Gamma -> M -> K -> Gamma) & DOS
// ============================================================================

inline oracle_v7::GrapheneResult solve_graphene_internal(
    const oracle_v7::GrapheneParams& p,
    std::size_t pts_per_seg,
    bool use_omp_avx2) {
    oracle_v7::GrapheneResult res{};
    const double a = std::sqrt(3.0) * p.a_cc_A;
    // Reciprocal lattice vectors: b1 = (2pi/a)(1, -1/sqrt(3)), b2 = (2pi/a)(0, 2/sqrt(3))
    const double b_scale = 2.0 * oracle_v7::PI / a;
    const double inv_s3 = 1.0 / std::sqrt(3.0);
    const std::array<double, 2> b1 = {b_scale, -b_scale * inv_s3};
    const std::array<double, 2> b2 = {0.0, 2.0 * b_scale * inv_s3};

    // High-symmetry path in fractional coords:
    // Gamma = (0, 0), M = (1/2, 0), K = (1/3, 2/3), Gamma = (0, 0)
    const std::array<std::array<double, 2>, 4> nodes = {{
        {0.0, 0.0},
        {0.5, 0.0},
        {1.0 / 3.0, 2.0 / 3.0},
        {0.0, 0.0}
    }};

    res.band_path.reserve(3 * pts_per_seg + 1);
    double s_acc = 0.0;
    std::array<double, 2> prev_kc = {0.0, 0.0};
    for (std::size_t seg = 0; seg < 3; ++seg) {
        const std::size_t n_start = (seg == 0) ? 0 : 1;
        for (std::size_t j = n_start; j <= pts_per_seg; ++j) {
            const double alpha = static_cast<double>(j) / static_cast<double>(pts_per_seg);
            const double u = (1.0 - alpha) * nodes[seg][0] + alpha * nodes[seg + 1][0];
            const double v = (1.0 - alpha) * nodes[seg][1] + alpha * nodes[seg + 1][1];
            const double kx = u * b1[0] + v * b2[0];
            const double ky = u * b1[1] + v * b2[1];
            if (!res.band_path.empty()) {
                s_acc += std::hypot(kx - prev_kc[0], ky - prev_kc[1]);
            }
            prev_kc = {kx, ky};

            oracle_v7::KPointEigenpair kp{};
            kp.k_frac = {u, v, 0.0};
            kp.k_cart = {kx, ky, 0.0};
            kp.path_s = s_acc;

            const auto H = oracle_v7::build_graphene_H(p, kp.k_frac);
            detail::diag_2x2_offdiag(H[1], kp.eigenvalues, kp.eigenvectors);

            if (seg == 0 && j == pts_per_seg) res.idx_M = res.band_path.size();
            if (seg == 1 && j == pts_per_seg) res.idx_K = res.band_path.size();
            res.band_path.push_back(std::move(kp));
        }
    }

    res.dirac_gap_K_eV = std::abs(res.band_path[res.idx_K].eigenvalues[1]
                                - res.band_path[res.idx_K].eigenvalues[0]);

    // Dirac velocity v_F via symmetric finite difference around K along kx
    // (cancels O(dq) trigonal warping, leaving O(dq^2) ~ 1e-12 error)
    const double dq = 1.0e-6; // rad/A
    const double du = dq * a / (2.0 * oracle_v7::PI);
    const double dv = 0.5 * du;
    const auto H_plus = oracle_v7::build_graphene_H(p, {1.0 / 3.0 + du, 2.0 / 3.0 + dv, 0.0});
    const auto H_minus = oracle_v7::build_graphene_H(p, {1.0 / 3.0 - du, 2.0 / 3.0 - dv, 0.0});
    const double E_plus = std::abs(H_plus[1]);
    const double E_minus = std::abs(H_minus[1]);
    const double dE_dk_eV_A = 0.5 * (E_plus + E_minus) / dq;
    res.fermi_velocity_m_s = (dE_dk_eV_A * oracle_v7::ANGSTROM_TO_M) / oracle_v7::HBAR_EV_S;

    // Dense 2D Brillouin-zone DOS (nk x nk mesh)
    const std::size_t nk = p.dos_nk;
    const std::size_t nbins = p.dos_nbins;
    const double E_min = -3.0 * p.t_eV - 6.0 * p.dos_sigma_eV;
    const double E_max =  3.0 * p.t_eV + 6.0 * p.dos_sigma_eV;
    const double dE = (E_max - E_min) / static_cast<double>(nbins - 1);
    const double inv_dE = 1.0 / dE;
    const double k_weight = 1.0 / static_cast<double>(nk * nk);

    res.dos_E.resize(nbins);
    res.dos_g.assign(nbins, 0.0);
    for (std::size_t b = 0; b < nbins; ++b) {
        res.dos_E[b] = E_min + static_cast<double>(b) * dE;
    }

    // Precompute 1D trig tables for u, v in [0, 1)
    std::vector<double> cos_t(nk), sin_t(nk);
    for (std::size_t i = 0; i < nk; ++i) {
        const double phi = 2.0 * oracle_v7::PI * static_cast<double>(i) / static_cast<double>(nk);
        cos_t[i] = std::cos(phi);
        sin_t[i] = std::sin(phi);
    }

    if (!use_omp_avx2) {
        for (std::size_t iu = 0; iu < nk; ++iu) {
            const double cu = cos_t[iu];
            const double su = sin_t[iu];
            for (std::size_t iv = 0; iv < nk; ++iv) {
                const double cv = cos_t[iv];
                const double sv = sin_t[iv];
                const double cuv = cu * cv + su * sv;
                const double arg = std::max(0.0, 3.0 + 2.0 * (cu + cv + cuv));
                const double E = p.t_eV * std::sqrt(arg);
                detail::accumulate_gaussian_dos(-E, E_min, inv_dE, p.dos_sigma_eV, k_weight, res.dos_g);
                detail::accumulate_gaussian_dos( E, E_min, inv_dE, p.dos_sigma_eV, k_weight, res.dos_g);
            }
        }
    } else {
        int nthreads = 1;
#ifdef _OPENMP
        nthreads = omp_get_max_threads();
#endif
        std::vector<std::vector<double>> tls_dos(
            static_cast<std::size_t>(nthreads), std::vector<double>(nbins, 0.0));
        const double pre = k_weight / (p.dos_sigma_eV * std::sqrt(2.0 * oracle_v7::PI));
        const double c_step = std::exp(-(dE * dE) / (p.dos_sigma_eV * p.dos_sigma_eV));

#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            auto& local_dos = tls_dos[static_cast<std::size_t>(tid)];

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t iu = 0; iu < nk; ++iu) {
                const double cu = cos_t[iu];
                const double su = sin_t[iu];
                std::size_t iv = 0;
#if defined(__AVX2__)
                const __m256d v_cu = _mm256_set1_pd(cu);
                const __m256d v_su = _mm256_set1_pd(su);
                const __m256d v_two = _mm256_set1_pd(2.0);
                const __m256d v_three = _mm256_set1_pd(3.0);
                const __m256d v_zero = _mm256_setzero_pd();
                const __m256d v_t = _mm256_set1_pd(p.t_eV);
                alignas(32) double e_buf[4];

                for (; iv + 4 <= nk; iv += 4) {
                    const __m256d v_cv = _mm256_loadu_pd(&cos_t[iv]);
                    const __m256d v_sv = _mm256_loadu_pd(&sin_t[iv]);
                    const __m256d v_cuv = _mm256_fmadd_pd(v_cu, v_cv, _mm256_mul_pd(v_su, v_sv));
                    const __m256d v_sum = _mm256_add_pd(_mm256_add_pd(v_cu, v_cv), v_cuv);
                    const __m256d v_arg = _mm256_max_pd(v_zero, _mm256_fmadd_pd(v_two, v_sum, v_three));
                    const __m256d v_E = _mm256_mul_pd(v_t, _mm256_sqrt_pd(v_arg));
                    _mm256_store_pd(e_buf, v_E);
                    for (int lane = 0; lane < 4; ++lane) {
                        detail::accumulate_gaussian_dos_fast(-e_buf[lane], E_min, dE, inv_dE, p.dos_sigma_eV, pre, c_step, local_dos);
                        detail::accumulate_gaussian_dos_fast( e_buf[lane], E_min, dE, inv_dE, p.dos_sigma_eV, pre, c_step, local_dos);
                    }
                }
#endif
                for (; iv < nk; ++iv) {
                    const double cv = cos_t[iv];
                    const double sv = sin_t[iv];
                    const double cuv = cu * cv + su * sv;
                    const double arg = std::max(0.0, 3.0 + 2.0 * (cu + cv + cuv));
                    const double E = p.t_eV * std::sqrt(arg);
                    detail::accumulate_gaussian_dos_fast(-E, E_min, dE, inv_dE, p.dos_sigma_eV, pre, c_step, local_dos);
                    detail::accumulate_gaussian_dos_fast( E, E_min, dE, inv_dE, p.dos_sigma_eV, pre, c_step, local_dos);
                }
            }
        }

        for (int t = 0; t < nthreads; ++t) {
            for (std::size_t b = 0; b < nbins; ++b) {
                res.dos_g[b] += tls_dos[static_cast<std::size_t>(t)][b];
            }
        }
    }

    // Trapezoidal integral and van Hove / Dirac DOS probes
    double integral = 0.0;
    for (std::size_t b = 0; b + 1 < nbins; ++b) {
        integral += 0.5 * (res.dos_g[b] + res.dos_g[b + 1]) * dE;
    }
    res.integrated_dos = integral;

    double vh_peak = 0.0;
    double dirac_dos = std::numeric_limits<double>::infinity();
    for (std::size_t b = 0; b < nbins; ++b) {
        const double E = res.dos_E[b];
        if (std::abs(std::abs(E) - p.t_eV) < 0.25 * p.t_eV) {
            vh_peak = std::max(vh_peak, res.dos_g[b]);
        }
        if (std::abs(E) < 0.08 * p.t_eV) {
            dirac_dos = std::min(dirac_dos, res.dos_g[b]);
        }
    }
    res.van_hove_peak_dos = vh_peak;
    res.dirac_point_dos = dirac_dos;
    return res;
}

inline oracle_v7::GrapheneResult solve_graphene_scalar(
    const oracle_v7::GrapheneParams& p,
    std::size_t pts_per_seg = 40) {
    return solve_graphene_internal(p, pts_per_seg, false);
}

inline oracle_v7::GrapheneResult solve_graphene_avx2_omp(
    const oracle_v7::GrapheneParams& p,
    std::size_t pts_per_seg = 40) {
    return solve_graphene_internal(p, pts_per_seg, true);
}

// ============================================================================
// 2. 1D Su-Schrieffer-Heeger (SSH) Topological Insulator & Zak Phase
// ============================================================================

inline oracle_v7::SSHResult solve_ssh_chain(const oracle_v7::SSHParams& p) {
    oracle_v7::SSHResult res{};
    const std::size_t M = p.n_kpts;
    res.bloch_kpts.resize(M);

    double min_gap = std::numeric_limits<double>::infinity();
    for (std::size_t m = 0; m < M; ++m) {
        const double k = 2.0 * oracle_v7::PI * static_cast<double>(m) / static_cast<double>(M);
        auto& kp = res.bloch_kpts[m];
        kp.k_cart = {k, 0.0, 0.0};
        kp.k_frac = {static_cast<double>(m) / static_cast<double>(M), 0.0, 0.0};
        kp.path_s = k;
        const auto H = oracle_v7::build_ssh_H(p, k);
        detail::diag_2x2_offdiag(H[1], kp.eigenvalues, kp.eigenvectors);
        min_gap = std::min(min_gap, kp.eigenvalues[1] - kp.eigenvalues[0]);
    }
    res.band_gap_eV = min_gap;

    // Gauge-invariant Wilson loop for quantized Zak phase
    cpx wilson(1.0, 0.0);
    for (std::size_t m = 0; m < M; ++m) {
        const auto& a = res.bloch_kpts[m].eigenvectors;
        const auto& b = res.bloch_kpts[(m + 1) % M].eigenvectors;
        const cpx ov = std::conj(a[0]) * b[0] + std::conj(a[1]) * b[1];
        wilson *= ov;
    }
    double zak = -std::arg(wilson);
    if (zak < 0.0) zak += 2.0 * oracle_v7::PI;
    // Snap wrap-around near 2*pi to 0.0
    if (std::abs(zak - 2.0 * oracle_v7::PI) < 1.0e-12) zak = 0.0;
    res.zak_phase_rad = zak;
    res.winding_number = (std::abs(zak - oracle_v7::PI) < 0.5) ? 1 : 0;

    // Open-boundary chain (2 * open_cells sites) via Hermitian Jacobi
    const std::size_t N = 2 * p.open_cells;
    const auto H_open = oracle_v7::build_ssh_open_H(p);
    std::vector<cpx> open_evecs;
    detail::diag_hermitian_jacobi(H_open, N, res.open_eigenvalues, open_evecs, 80);

    std::size_t best_idx = 0;
    double best_abs = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < N; ++i) {
        const double ae = std::abs(res.open_eigenvalues[i]);
        if (ae < best_abs) {
            best_abs = ae;
            best_idx = i;
        }
    }
    res.min_abs_open_energy_eV = best_abs;
    res.edge_mode_vec.assign(
        open_evecs.begin() + static_cast<std::ptrdiff_t>(best_idx * N),
        open_evecs.begin() + static_cast<std::ptrdiff_t>((best_idx + 1) * N));

    // Edge localization weight on first 2 unit cells (4 sites) and last 2 unit cells (4 sites)
    double edge_w = 0.0;
    const std::size_t edge_sites = std::min<std::size_t>(4, N / 2);
    for (std::size_t i = 0; i < edge_sites; ++i) {
        edge_w += std::norm(res.edge_mode_vec[i]);
        edge_w += std::norm(res.edge_mode_vec[N - 1 - i]);
    }
    res.edge_localization_weight = edge_w;
    return res;
}

// ============================================================================
// 3. 3D Diamond-Cubic Silicon sp^3 8-Band Chadi-Cohen / Slater-Koster Solver
// ============================================================================

inline oracle_v7::SiliconSP3Result solve_silicon_sp3_internal(
    const oracle_v7::SiliconSP3Params& p,
    std::size_t pts_per_seg,
    bool use_omp) {
    oracle_v7::SiliconSP3Result res{};
    const double k0 = 2.0 * oracle_v7::PI / p.a_A;

    // Classic FCC high-symmetry path: L -> Gamma -> X -> K -> Gamma
    // In units of 2*pi/a:
    // L = (0.5, 0.5, 0.5), Gamma = (0,0,0), X = (1,0,0), K = (0.75, 0.75, 0), Gamma = (0,0,0)
    const std::array<std::array<double, 3>, 5> nodes = {{
        {0.5, 0.5, 0.5},
        {0.0, 0.0, 0.0},
        {1.0, 0.0, 0.0},
        {0.75, 0.75, 0.0},
        {0.0, 0.0, 0.0}
    }};

    res.band_path.reserve(4 * pts_per_seg + 1);
    double s_acc = 0.0;
    std::array<double, 3> prev_kc = {0.0, 0.0, 0.0};
    double vbm = -std::numeric_limits<double>::infinity();
    double cbm = std::numeric_limits<double>::infinity();

    for (std::size_t seg = 0; seg < 4; ++seg) {
        const std::size_t n_start = (seg == 0) ? 0 : 1;
        for (std::size_t j = n_start; j <= pts_per_seg; ++j) {
            const double alpha = static_cast<double>(j) / static_cast<double>(pts_per_seg);
            const double ux = (1.0 - alpha) * nodes[seg][0] + alpha * nodes[seg + 1][0];
            const double uy = (1.0 - alpha) * nodes[seg][1] + alpha * nodes[seg + 1][1];
            const double uz = (1.0 - alpha) * nodes[seg][2] + alpha * nodes[seg + 1][2];
            const std::array<double, 3> kc = {ux * k0, uy * k0, uz * k0};
            if (!res.band_path.empty()) {
                const double dx = kc[0] - prev_kc[0];
                const double dy = kc[1] - prev_kc[1];
                const double dz = kc[2] - prev_kc[2];
                s_acc += std::sqrt(dx * dx + dy * dy + dz * dz);
            }
            prev_kc = kc;

            oracle_v7::KPointEigenpair kp{};
            kp.k_frac = {ux, uy, uz};
            kp.k_cart = kc;
            kp.path_s = s_acc;

            const auto H = oracle_v7::build_silicon_sp3_H(p, kc);
            detail::diag_hermitian_jacobi(H, 8, kp.eigenvalues, kp.eigenvectors);

            vbm = std::max(vbm, kp.eigenvalues[3]);
            cbm = std::min(cbm, kp.eigenvalues[4]);
            if (seg == 0 && j == pts_per_seg) {
                res.idx_Gamma = res.band_path.size();
            }
            res.band_path.push_back(std::move(kp));
        }
    }

    res.vbm_eV = vbm;
    res.cbm_eV = cbm;
    res.indirect_gap_eV = cbm - vbm;
    res.direct_gap_gamma_eV =
        res.band_path[res.idx_Gamma].eigenvalues[4] - res.band_path[res.idx_Gamma].eigenvalues[3];

    // 3D Monkhorst-Pack k-mesh over primitive FCC BZ:
    // Reciprocal lattice vectors of FCC diamond:
    // b1 = (2pi/a)(-1, 1, 1), b2 = (2pi/a)(1, -1, 1), b3 = (2pi/a)(1, 1, -1)
    const std::size_t nk = p.dos_nk;
    const std::size_t nbins = p.dos_nbins;
    const double E_min = -16.0;
    const double E_max =  14.0;
    const double dE = (E_max - E_min) / static_cast<double>(nbins - 1);
    const double inv_dE = 1.0 / dE;
    const std::size_t total_k = nk * nk * nk;
    const double k_weight = 1.0 / static_cast<double>(total_k);

    res.dos_E.resize(nbins);
    res.dos_g.assign(nbins, 0.0);
    for (std::size_t b = 0; b < nbins; ++b) {
        res.dos_E[b] = E_min + static_cast<double>(b) * dE;
    }

    auto eval_k_index = [&](std::size_t flat, std::vector<double>& local_dos) {
        const std::size_t i1 = flat / (nk * nk);
        const std::size_t rem = flat % (nk * nk);
        const std::size_t i2 = rem / nk;
        const std::size_t i3 = rem % nk;
        const double u1 = (static_cast<double>(i1) + 0.5) / static_cast<double>(nk);
        const double u2 = (static_cast<double>(i2) + 0.5) / static_cast<double>(nk);
        const double u3 = (static_cast<double>(i3) + 0.5) / static_cast<double>(nk);
        const std::array<double, 3> kc = {
            k0 * (-u1 + u2 + u3),
            k0 * ( u1 - u2 + u3),
            k0 * ( u1 + u2 - u3)
        };
        const auto H = oracle_v7::build_silicon_sp3_H(p, kc);
        std::vector<double> evals;
        std::vector<cpx> evecs;
        detail::diag_hermitian_jacobi(H, 8, evals, evecs);
        for (std::size_t band = 0; band < 8; ++band) {
            detail::accumulate_gaussian_dos(evals[band], E_min, inv_dE, p.dos_sigma_eV, k_weight, local_dos);
        }
    };

    if (!use_omp) {
        for (std::size_t flat = 0; flat < total_k; ++flat) {
            eval_k_index(flat, res.dos_g);
        }
    } else {
        int nthreads = 1;
#ifdef _OPENMP
        nthreads = omp_get_max_threads();
#endif
        std::vector<std::vector<double>> tls_dos(
            static_cast<std::size_t>(nthreads), std::vector<double>(nbins, 0.0));
        const double pre = k_weight / (p.dos_sigma_eV * std::sqrt(2.0 * oracle_v7::PI));
        const double c_step = std::exp(-(dE * dE) / (p.dos_sigma_eV * p.dos_sigma_eV));

#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            auto& local_dos = tls_dos[static_cast<std::size_t>(tid)];
            std::array<cpx, 64> H_stack{};
            std::array<double, 8> evals_stack{};

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t flat = 0; flat < total_k; ++flat) {
                const std::size_t i1 = flat / (nk * nk);
                const std::size_t rem = flat % (nk * nk);
                const std::size_t i2 = rem / nk;
                const std::size_t i3 = rem % nk;
                const double u1 = (static_cast<double>(i1) + 0.5) / static_cast<double>(nk);
                const double u2 = (static_cast<double>(i2) + 0.5) / static_cast<double>(nk);
                const double u3 = (static_cast<double>(i3) + 0.5) / static_cast<double>(nk);
                const std::array<double, 3> kc = {
                    k0 * (-u1 + u2 + u3),
                    k0 * ( u1 - u2 + u3),
                    k0 * ( u1 + u2 - u3)
                };
                detail::build_silicon_sp3_H_stack(p, kc, H_stack);
                detail::diag_hermitian_8x8_evals_stack(H_stack, evals_stack);
                for (std::size_t band = 0; band < 8; ++band) {
                    detail::accumulate_gaussian_dos_fast(
                        evals_stack[band], E_min, dE, inv_dE, p.dos_sigma_eV, pre, c_step, local_dos);
                }
            }
        }

        for (int t = 0; t < nthreads; ++t) {
            for (std::size_t b = 0; b < nbins; ++b) {
                res.dos_g[b] += tls_dos[static_cast<std::size_t>(t)][b];
            }
        }
    }

    double integral = 0.0;
    for (std::size_t b = 0; b + 1 < nbins; ++b) {
        integral += 0.5 * (res.dos_g[b] + res.dos_g[b + 1]) * dE;
    }
    res.integrated_dos = integral;
    return res;
}

inline oracle_v7::SiliconSP3Result solve_silicon_sp3_scalar(
    const oracle_v7::SiliconSP3Params& p,
    std::size_t pts_per_seg = 30) {
    return solve_silicon_sp3_internal(p, pts_per_seg, false);
}

inline oracle_v7::SiliconSP3Result solve_silicon_sp3_omp(
    const oracle_v7::SiliconSP3Params& p,
    std::size_t pts_per_seg = 30) {
    return solve_silicon_sp3_internal(p, pts_per_seg, true);
}

} // namespace northstar::mat::v17
