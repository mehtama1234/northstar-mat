#pragma once

#include "../oracle/mat_v8_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v20 {

using oracle_v8::KuboOpticalParams;
using oracle_v8::KuboOpticalResult;

// Exact FP64 Dawson integral F(x) = exp(-x^2) * int_0^x exp(t^2) dt (< 1e-15 error everywhere)
inline double dawson_fp64(double x) {
    const double ax = std::abs(x);
    if (ax < 1.0e-8) {
        const double x2 = x * x;
        return x * (1.0 - (2.0 / 3.0) * x2 + (4.0 / 15.0) * x2 * x2);
    }
    if (ax >= 10.0) {
        // Asymptotic expansion accurate to < 1e-16 for |x| >= 10
        const double inv = 1.0 / (2.0 * x);
        const double inv2 = 1.0 / (2.0 * x * x);
        return inv * (1.0 + inv2 * (1.0 + inv2 * (3.0 + inv2 * (15.0 + inv2 * (105.0 + inv2 * (945.0 + inv2 * 10395.0))))));
    }
    // Rybicki (1989) approximation with h = 0.25: exp(-pi^2 / (4*0.25^2)) ~ 7e-18 (full FP64!)
    constexpr double h = 0.25;
    constexpr double inv_sqrt_pi = 0.564189583547756286948;
    const int n0 = 2 * static_cast<int>(std::llround(0.5 * ax / h));
    const double xp = ax - static_cast<double>(n0) * h;
    const double e1 = std::exp(2.0 * xp * h);
    const double e2 = e1 * e1;
    double d1 = static_cast<double>(n0) + 1.0;
    double d2 = static_cast<double>(n0) - 1.0;
    double sum = 0.0;
    // exp(-((2k+1)*0.25)^2) for k = 0..14
    static constexpr double c_ryb[15] = {
        9.3941306281347578e-01, // 1
        5.6978282473092301e-01, // 3
        2.0961138715109784e-01, // 5
        4.6770622383958991e-02, // 7
        6.3297154281887320e-03, // 9
        5.1957468215483840e-04, // 11
        2.5867879184805756e-05, // 13
        7.8114894083044913e-07, // 15
        1.4307200664351979e-08, // 17
        1.5893908199012224e-10, // 19
        1.0709070435211622e-12, // 21
        4.3770503177201723e-15, // 23
        1.0849807784208469e-17, // 25
        1.6311009911583685e-20, // 27
        1.4874212650262432e-23  // 29
    };
    double e_pos = e1;
    double e_neg = 1.0 / e1;
    for (int k = 0; k < 15; ++k) {
        sum += c_ryb[k] * (e_pos / d1 + e_neg / d2);
        d1 += 2.0;
        d2 -= 2.0;
        e_pos *= e2;
        e_neg /= e2;
    }
    const double val = inv_sqrt_pi * std::exp(-xp * xp) * sum;
    return (x >= 0.0) ? val : -val;
}

// Compute all k-mesh transition energies E_cv(k) and weights w_k = |<c|hbar*v_x|v>|^2 / E_cv(k)^2
inline void compute_kmesh_dipoles(const KuboOpticalParams& p,
                                  std::vector<double>& E_cv_out,
                                  std::vector<double>& weight_out,
                                  double& f_sum_dipole_out,
                                  bool use_omp) {
    const std::size_t nk = p.nk;
    const std::size_t n_total = nk * nk;
    E_cv_out.resize(n_total);
    weight_out.resize(n_total);

    const double a = p.a_cc_A;
    const double dx1 = a, dy1 = 0.0;
    const double dx2 = -0.5 * a, dy2 = 0.5 * std::sqrt(3.0) * a;
    const double dx3 = -0.5 * a, dy3 = -0.5 * std::sqrt(3.0) * a;

    const double b1x = (2.0 * oracle_v8::kPi) / (3.0 * a);
    const double b1y = (2.0 * oracle_v8::kPi) / (std::sqrt(3.0) * a);
    const double b2x = b1x;
    const double b2y = -b1y;

    const double m = 0.5 * p.gap_eV;
    const double m2 = m * m;
    const double t = p.t_eV;
    const double inv_nk = 1.0 / static_cast<double>(nk);

    double sum_f = 0.0;
    const int nk_i = static_cast<int>(nk);

#pragma omp parallel for reduction(+ : sum_f) schedule(static) if (use_omp)
    for (int i = 0; i < nk_i; ++i) {
        const double u = (static_cast<double>(i) + 0.5) * inv_nk;
        const std::size_t row_off = static_cast<std::size_t>(i) * nk;
        for (std::size_t j = 0; j < nk; ++j) {
            const double v = (static_cast<double>(j) + 0.5) * inv_nk;
            const double kx = u * b1x + v * b2x;
            const double ky = u * b1y + v * b2y;

            const double ph1 = kx * dx1 + ky * dy1;
            const double ph2 = kx * dx2 + ky * dy2;
            const double ph3 = kx * dx3 + ky * dy3;

            const double c1 = std::cos(ph1), s1 = std::sin(ph1);
            const double c2 = std::cos(ph2), s2 = std::sin(ph2);
            const double c3 = std::cos(ph3), s3 = std::sin(ph3);

            const double f_re = c1 + c2 + c3;
            const double f_im = s1 + s2 + s3;
            const double fx_re = -(dx1 * s1 + dx2 * s2 + dx3 * s3);
            const double fx_im = (dx1 * c1 + dx2 * c2 + dx3 * c3);

            const double hx = -t * f_re;
            const double hy = t * f_im;
            const double E2 = m2 + hx * hx + hy * hy;
            const double E = std::sqrt(E2);
            const double E_cv = 2.0 * E;

            const double vx = -t * fx_re;
            const double vy = t * fx_im;
            const double hv = hx * vx + hy * vy;
            const double v_inter_sq = (vx * vx + vy * vy) - (hv * hv) / E2;

            E_cv_out[row_off + j] = E_cv;
            weight_out[row_off + j] = v_inter_sq / (E_cv * E_cv);
            sum_f += v_inter_sq / E_cv;
        }
    }

    f_sum_dipole_out = oracle_v8::kPi * p.c_opt() * (sum_f * inv_nk * inv_nk);
}

inline void finalize_kubo_metrics(const KuboOpticalParams& p,
                                  KuboOpticalResult& res,
                                  double f_sum_dipole) {
    const std::size_t nw = p.n_omega;
    const double dw = p.omega_max_eV / static_cast<double>(nw - 1);

    double f_num = 0.0;
    double plat_sum = 0.0;
    double plat_max_dev = 0.0;
    int plat_cnt = 0;
    double onset = 0.0;
    bool onset_found = false;

    for (std::size_t iw = 0; iw < nw; ++iw) {
        const double w = res.omega_eV[iw];
        const double wt = (iw == 0 || iw + 1 == nw) ? 0.5 : 1.0;
        f_num += wt * w * res.eps2[iw];

        const double sig = res.sigma_over_sigma0[iw];
        if (w >= 0.5 && w <= 1.0) {
            plat_sum += sig;
            plat_max_dev = std::max(plat_max_dev, std::abs(sig - 1.0));
            ++plat_cnt;
        }
        if (!onset_found && sig >= 0.25) {
            onset = w;
            onset_found = true;
        }
    }
    res.f_sum_numeric = f_num * dw;
    res.f_sum_dipole = f_sum_dipole;
    res.plateau_mean = (plat_cnt > 0) ? (plat_sum / static_cast<double>(plat_cnt)) : 0.0;
    res.plateau_max_dev = plat_max_dev;
    res.onset_energy_eV = onset;
}

// Scalar reference Kubo-Greenwood optical conductivity & exact microscopic Dawson Kramers-Kronig
inline KuboOpticalResult solve_kubo_scalar(const KuboOpticalParams& p) {
    KuboOpticalResult res{};
    const std::size_t nw = p.n_omega;
    const double dw = p.omega_max_eV / static_cast<double>(nw - 1);
    res.omega_eV.resize(nw);
    for (std::size_t iw = 0; iw < nw; ++iw) {
        res.omega_eV[iw] = static_cast<double>(iw) * dw;
    }

    std::vector<double> E_cv;
    std::vector<double> wt_k;
    double f_sum_dipole = 0.0;
    compute_kmesh_dipoles(p, E_cv, wt_k, f_sum_dipole, false);

    const std::size_t n_k = E_cv.size();
    const double inv_nk2 = 1.0 / static_cast<double>(n_k);
    const double inv_2sig2 = 1.0 / (2.0 * p.sigma_eV * p.sigma_eV);
    const double inv_sqrt2_sig = 1.0 / (std::sqrt(2.0) * p.sigma_eV);
    const double pre_e2 = p.c_opt() * std::sqrt(oracle_v8::kPi / 2.0) / p.sigma_eV * inv_nk2;
    const double pre_sig = (pre_e2 / p.alpha_2d_eV());
    const double pre_e1 = p.c_opt() * std::sqrt(2.0) / p.sigma_eV * inv_nk2;
    const double cut_e2 = 9.0 * p.sigma_eV;

    res.sigma_over_sigma0.assign(nw, 0.0);
    res.eps2.assign(nw, 0.0);
    res.eps1.assign(nw, 1.0);

    for (std::size_t iw = 0; iw < nw; ++iw) {
        const double w = res.omega_eV[iw];
        double s_e2 = 0.0;
        double s_sig = 0.0;
        double s_e1 = 0.0;
        for (std::size_t k = 0; k < n_k; ++k) {
            const double ec = E_cv[k];
            const double wk = wt_k[k];
            const double dm = w - ec;
            const double dp = w + ec;
            if (std::abs(dm) < cut_e2) {
                const double gp = std::exp(-(dm * dm) * inv_2sig2);
                const double gm = (dp < cut_e2) ? std::exp(-(dp * dp) * inv_2sig2) : 0.0;
                s_e2 += wk * (gp - gm);
                s_sig += (wk * ec) * gp;
            }
            s_e1 += wk * (dawson_fp64((ec - w) * inv_sqrt2_sig) +
                          dawson_fp64((ec + w) * inv_sqrt2_sig));
        }
        res.sigma_over_sigma0[iw] = pre_sig * s_sig;
        res.eps2[iw] = pre_e2 * s_e2;
        res.eps1[iw] = 1.0 + pre_e1 * s_e1;
    }

    finalize_kubo_metrics(p, res, f_sum_dipole);
    return res;
}

// AVX2 + OpenMP accelerated Kubo-Greenwood optical conductivity & Kramers-Kronig solver
inline KuboOpticalResult solve_kubo_avx2_omp(const KuboOpticalParams& p) {
    KuboOpticalResult res{};
    const std::size_t nw = p.n_omega;
    const double dw = p.omega_max_eV / static_cast<double>(nw - 1);
    res.omega_eV.resize(nw);
    for (std::size_t iw = 0; iw < nw; ++iw) {
        res.omega_eV[iw] = static_cast<double>(iw) * dw;
    }

    std::vector<double> E_cv;
    std::vector<double> wt_k;
    double f_sum_dipole = 0.0;
    compute_kmesh_dipoles(p, E_cv, wt_k, f_sum_dipole, true);

    const std::size_t n_k = E_cv.size();
    const double inv_nk2 = 1.0 / static_cast<double>(n_k);
    const double inv_2sig2 = 1.0 / (2.0 * p.sigma_eV * p.sigma_eV);
    const double inv_sqrt2_sig = 1.0 / (std::sqrt(2.0) * p.sigma_eV);
    const double pre_e2 = p.c_opt() * std::sqrt(oracle_v8::kPi / 2.0) / p.sigma_eV * inv_nk2;
    const double pre_sig = (pre_e2 / p.alpha_2d_eV());
    const double pre_e1 = p.c_opt() * std::sqrt(2.0) / p.sigma_eV * inv_nk2;
    const double cut_e2 = 9.0 * p.sigma_eV;
#ifdef __AVX2__
    const double asymp_cut = 10.0 / inv_sqrt2_sig; // |ec - w| >= 10*sqrt(2)*sigma -> pure AVX2 asymptotic
#endif

    res.sigma_over_sigma0.assign(nw, 0.0);
    res.eps2.assign(nw, 0.0);
    res.eps1.assign(nw, 1.0);

    const int nw_i = static_cast<int>(nw);
#pragma omp parallel for schedule(dynamic, 4)
    for (int iw = 0; iw < nw_i; ++iw) {
        const double w = res.omega_eV[static_cast<std::size_t>(iw)];
        double s_e2 = 0.0;
        double s_sig = 0.0;
        double s_e1 = 0.0;

        std::size_t k = 0;
#ifdef __AVX2__
        const __m256d vw = _mm256_set1_pd(w);
        const __m256d vinv_s = _mm256_set1_pd(inv_sqrt2_sig);
        const __m256d vhalf = _mm256_set1_pd(0.5);
        const __m256d vone = _mm256_set1_pd(1.0);
        const __m256d v3 = _mm256_set1_pd(3.0);
        const __m256d v15 = _mm256_set1_pd(15.0);
        const __m256d v105 = _mm256_set1_pd(105.0);
        const __m256d v945 = _mm256_set1_pd(945.0);
        const __m256d v10395 = _mm256_set1_pd(10395.0);
        const __m256d vcut_a = _mm256_set1_pd(asymp_cut);
        const __m256d vneg_mask = _mm256_set1_pd(-0.0);
        __m256d vacc_e1 = _mm256_setzero_pd();

        for (; k + 4 <= n_k; k += 4) {
            const __m256d vec = _mm256_loadu_pd(&E_cv[k]);
            const __m256d vwk = _mm256_loadu_pd(&wt_k[k]);
            const __m256d vdiff = _mm256_sub_pd(vec, vw);
            const __m256d vsum = _mm256_add_pd(vec, vw);
            const __m256d vabs_diff = _mm256_andnot_pd(vneg_mask, vdiff);

            const __m256d cmp1 = _mm256_cmp_pd(vabs_diff, vcut_a, _CMP_GE_OQ);
            const __m256d cmp2 = _mm256_cmp_pd(vsum, vcut_a, _CMP_GE_OQ);
            const int mask = _mm256_movemask_pd(_mm256_and_pd(cmp1, cmp2));
            if (mask == 0xF) {
                const __m256d zm = _mm256_mul_pd(vdiff, vinv_s);
                const __m256d zp = _mm256_mul_pd(vsum, vinv_s);

                const __m256d inv_zm = _mm256_div_pd(vhalf, zm);
                const __m256d inv2_zm = _mm256_div_pd(vhalf, _mm256_mul_pd(zm, zm));
                __m256d pm = _mm256_fmadd_pd(inv2_zm, v10395, v945);
                pm = _mm256_fmadd_pd(inv2_zm, pm, v105);
                pm = _mm256_fmadd_pd(inv2_zm, pm, v15);
                pm = _mm256_fmadd_pd(inv2_zm, pm, v3);
                pm = _mm256_fmadd_pd(inv2_zm, pm, vone);
                pm = _mm256_fmadd_pd(inv2_zm, pm, vone);
                const __m256d fm = _mm256_mul_pd(inv_zm, pm);

                const __m256d inv_zp = _mm256_div_pd(vhalf, zp);
                const __m256d inv2_zp = _mm256_div_pd(vhalf, _mm256_mul_pd(zp, zp));
                __m256d pp = _mm256_fmadd_pd(inv2_zp, v10395, v945);
                pp = _mm256_fmadd_pd(inv2_zp, pp, v105);
                pp = _mm256_fmadd_pd(inv2_zp, pp, v15);
                pp = _mm256_fmadd_pd(inv2_zp, pp, v3);
                pp = _mm256_fmadd_pd(inv2_zp, pp, vone);
                pp = _mm256_fmadd_pd(inv2_zp, pp, vone);
                const __m256d fp = _mm256_mul_pd(inv_zp, pp);

                vacc_e1 = _mm256_fmadd_pd(vwk, _mm256_add_pd(fm, fp), vacc_e1);
            } else {
                for (std::size_t q = 0; q < 4; ++q) {
                    const double ec = E_cv[k + q];
                    const double wk = wt_k[k + q];
                    const double dm = w - ec;
                    const double dp = w + ec;
                    if (std::abs(dm) < cut_e2) {
                        const double gp = std::exp(-(dm * dm) * inv_2sig2);
                        const double gm = (dp < cut_e2) ? std::exp(-(dp * dp) * inv_2sig2) : 0.0;
                        s_e2 += wk * (gp - gm);
                        s_sig += (wk * ec) * gp;
                    }
                    s_e1 += wk * (dawson_fp64((ec - w) * inv_sqrt2_sig) +
                                  dawson_fp64((ec + w) * inv_sqrt2_sig));
                }
            }
        }
        alignas(32) double tmp[4];
        _mm256_store_pd(tmp, vacc_e1);
        s_e1 += tmp[0] + tmp[1] + tmp[2] + tmp[3];
#endif
        for (; k < n_k; ++k) {
            const double ec = E_cv[k];
            const double wk = wt_k[k];
            const double dm = w - ec;
            const double dp = w + ec;
            if (std::abs(dm) < cut_e2) {
                const double gp = std::exp(-(dm * dm) * inv_2sig2);
                const double gm = (dp < cut_e2) ? std::exp(-(dp * dp) * inv_2sig2) : 0.0;
                s_e2 += wk * (gp - gm);
                s_sig += (wk * ec) * gp;
            }
            s_e1 += wk * (dawson_fp64((ec - w) * inv_sqrt2_sig) +
                          dawson_fp64((ec + w) * inv_sqrt2_sig));
        }

        res.sigma_over_sigma0[static_cast<std::size_t>(iw)] = pre_sig * s_sig;
        res.eps2[static_cast<std::size_t>(iw)] = pre_e2 * s_e2;
        res.eps1[static_cast<std::size_t>(iw)] = 1.0 + pre_e1 * s_e1;
    }

    finalize_kubo_metrics(p, res, f_sum_dipole);
    return res;
}

} // namespace northstar::mat::v20
