#pragma once

#include "../oracle/mat_v7_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v18 {

using cpx = oracle_v7::cpx;

namespace detail {

// Invert an n x n complex matrix via Gauss-Jordan with partial pivoting.
// Returns true on success.
inline bool invert_complex_matrix(
    std::vector<cpx> A,
    std::size_t n,
    std::vector<cpx>& inv_out) {
    inv_out.assign(n * n, cpx(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        inv_out[i * n + i] = cpx(1.0, 0.0);
    }

    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = col;
        double max_norm = std::norm(A[col * n + col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            const double nr = std::norm(A[r * n + col]);
            if (nr > max_norm) {
                max_norm = nr;
                piv = r;
            }
        }
        if (max_norm <= 1.0e-300 || !std::isfinite(max_norm)) {
            return false;
        }
        if (piv != col) {
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(A[col * n + j], A[piv * n + j]);
                std::swap(inv_out[col * n + j], inv_out[piv * n + j]);
            }
        }

        const cpx inv_diag = cpx(1.0, 0.0) / A[col * n + col];
        for (std::size_t j = col; j < n; ++j) {
            A[col * n + j] *= inv_diag;
        }
        for (std::size_t j = 0; j < n; ++j) {
            inv_out[col * n + j] *= inv_diag;
        }

        for (std::size_t r = 0; r < n; ++r) {
            if (r == col) continue;
            const cpx factor = A[r * n + col];
            if (factor == cpx(0.0, 0.0)) continue;
            for (std::size_t j = col; j < n; ++j) {
                A[r * n + j] -= factor * A[col * n + j];
            }
            for (std::size_t j = 0; j < n; ++j) {
                inv_out[r * n + j] -= factor * inv_out[col * n + j];
            }
        }
    }
    return true;
}

inline void mat_mul_cpx(
    const std::vector<cpx>& A,
    const std::vector<cpx>& B,
    std::vector<cpx>& C,
    std::size_t n) {
    C.assign(n * n, cpx(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t k = 0; k < n; ++k) {
            const cpx aik = A[i * n + k];
            if (aik == cpx(0.0, 0.0)) continue;
            for (std::size_t j = 0; j < n; ++j) {
                C[i * n + j] += aik * B[k * n + j];
            }
        }
    }
}

// Analytical 1D semi-infinite lead surface self-energy
inline cpx lead_1d_self_energy(double E, double eps0, double t) {
    const double z = (E - eps0) / (2.0 * t);
    if (std::abs(z) < 1.0) {
        return cpx(t * z, -t * std::sqrt(1.0 - z * z));
    }
    if (z >= 1.0) {
        return cpx(t * (z - std::sqrt(z * z - 1.0)), 0.0);
    }
    return cpx(t * (z + std::sqrt(z * z - 1.0)), 0.0);
}

// Sancho-Rubio iterative surface Green's function decimation for a general
// W x W semi-infinite lead with principal layer H00 and inter-layer coupling V = -tx * I_W.
// Returns Sigma^r = V^H * g_s^r * V = tx^2 * g_s^r.
inline std::vector<cpx> sancho_rubio_ribbon_self_energy(
    double E,
    std::size_t W,
    double tx,
    double ty,
    double eta = 1.0e-11,
    int max_iter = 90) {
    std::vector<cpx> H00(W * W, cpx(0.0, 0.0));
    std::vector<cpx> eps_s(W * W, cpx(0.0, 0.0));
    std::vector<cpx> eps(W * W, cpx(0.0, 0.0));
    std::vector<cpx> alpha(W * W, cpx(0.0, 0.0));
    std::vector<cpx> beta(W * W, cpx(0.0, 0.0));

    for (std::size_t y = 0; y < W; ++y) {
        if (y > 0) {
            H00[y * W + (y - 1)] = cpx(-ty, 0.0);
            eps_s[y * W + (y - 1)] = cpx(-ty, 0.0);
            eps[y * W + (y - 1)] = cpx(-ty, 0.0);
        }
        if (y + 1 < W) {
            H00[y * W + (y + 1)] = cpx(-ty, 0.0);
            eps_s[y * W + (y + 1)] = cpx(-ty, 0.0);
            eps[y * W + (y + 1)] = cpx(-ty, 0.0);
        }
        alpha[y * W + y] = cpx(-tx, 0.0);
        beta[y * W + y] = cpx(-tx, 0.0);
    }

    const cpx zE(E, eta);
    std::vector<cpx> M(W * W), g(W * W);
    std::vector<cpx> g_alpha(W * W), g_beta(W * W);
    std::vector<cpx> a_gb(W * W), b_ga(W * W), a_new(W * W), b_new(W * W);

    for (int it = 0; it < max_iter; ++it) {
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t j = 0; j < W; ++j) {
                M[i * W + j] = (i == j ? zE : cpx(0.0, 0.0)) - eps[i * W + j];
            }
        }
        if (!invert_complex_matrix(M, W, g)) {
            break;
        }
        mat_mul_cpx(g, alpha, g_alpha, W);
        mat_mul_cpx(g, beta, g_beta, W);
        mat_mul_cpx(alpha, g_beta, a_gb, W);
        mat_mul_cpx(beta, g_alpha, b_ga, W);
        mat_mul_cpx(alpha, g_alpha, a_new, W);
        mat_mul_cpx(beta, g_beta, b_new, W);

        double max_ab = 0.0;
        for (std::size_t k = 0; k < W * W; ++k) {
            eps_s[k] += a_gb[k];
            eps[k] += a_gb[k] + b_ga[k];
            max_ab = std::max(max_ab, std::max(std::abs(a_new[k]), std::abs(b_new[k])));
        }
        alpha.swap(a_new);
        beta.swap(b_new);
        if (max_ab < 1.0e-14) {
            break;
        }
    }

    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t j = 0; j < W; ++j) {
            M[i * W + j] = (i == j ? zE : cpx(0.0, 0.0)) - eps_s[i * W + j];
        }
    }
    std::vector<cpx> sig(W * W, cpx(0.0, 0.0));
    invert_complex_matrix(M, W, sig);
    const double tx2 = tx * tx;
    for (cpx& v : sig) {
        v *= tx2;
    }

    // 3-step exact matrix Newton-Raphson polish on F(Sigma) = Sigma*(E*I - H00 - Sigma) - tx^2*I = 0
    // Eliminates finite-eta bias to machine precision while staying locked on the retarded branch.
    std::vector<cpx> D(W * W), F(W * W), J(W * W), Jinv(W * W), delta(W * W);
    for (int nit = 0; nit < 3; ++nit) {
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t j = 0; j < W; ++j) {
                const cpx e_h = (i == j ? cpx(E, 0.0) : cpx(0.0, 0.0)) - H00[i * W + j];
                D[i * W + j] = e_h - sig[i * W + j];
                J[i * W + j] = e_h - 2.0 * sig[i * W + j];
            }
        }
        mat_mul_cpx(sig, D, F, W);
        double max_f = 0.0;
        for (std::size_t i = 0; i < W; ++i) {
            F[i * W + i] -= cpx(tx2, 0.0);
        }
        for (const cpx& v : F) max_f = std::max(max_f, std::abs(v));
        if (max_f < 1.0e-15) break;
        if (!invert_complex_matrix(J, W, Jinv)) break;
        mat_mul_cpx(F, Jinv, delta, W);
        for (std::size_t k = 0; k < W * W; ++k) {
            sig[k] -= delta[k];
        }
    }
    return sig;
}

// Compute 1D NEGF Green's function (optional full Gr) and transmission T(E)
// with arbitrary left/right lead onsite shifts eps_L, eps_R.
inline double compute_1d_negf_point(
    double E,
    double t,
    const std::vector<double>& V,
    double eps_L,
    double eps_R,
    std::vector<cpx>* out_Gr = nullptr) {
    const std::size_t M = V.size();
    const cpx sigL = lead_1d_self_energy(E, eps_L, t);
    const cpx sigR = lead_1d_self_energy(E, eps_R, t);
    const double gamL = -2.0 * sigL.imag();
    const double gamR = -2.0 * sigR.imag();

    if (out_Gr == nullptr && (gamL <= 0.0 || gamR <= 0.0)) {
        return 0.0;
    }

    // Build A = E I - H_C - Sigma_L - Sigma_R
    std::vector<cpx> A(M * M, cpx(0.0, 0.0));
    for (std::size_t i = 0; i < M; ++i) {
        cpx d(E - V[i], 0.0);
        if (i == 0) d -= sigL;
        if (i + 1 == M) d -= sigR;
        A[i * M + i] = d;
        if (i > 0) A[i * M + (i - 1)] = cpx(t, 0.0);
        if (i + 1 < M) A[i * M + (i + 1)] = cpx(t, 0.0);
    }

    std::vector<cpx> Gr;
    if (!invert_complex_matrix(std::move(A), M, Gr)) {
        if (out_Gr != nullptr) out_Gr->assign(M * M, cpx(0.0, 0.0));
        return 0.0;
    }
    const double T = gamL * gamR * std::norm(Gr[0 * M + (M - 1)]);
    if (out_Gr != nullptr) {
        *out_Gr = std::move(Gr);
    }
    return T;
}

inline double fermi_dirac(double E, double mu, double kBT) {
    const double x = (E - mu) / kBT;
    if (x > 60.0) return 0.0;
    if (x < -60.0) return 1.0;
    return 1.0 / (1.0 + std::exp(x));
}

} // namespace detail

// ============================================================================
// Standard Device Parameter Builders
// ============================================================================

inline oracle_v7::NEGF1DParams build_pristine_1d_wire_params(std::size_t L = 16, double t_eV = 1.0) {
    oracle_v7::NEGF1DParams p{};
    p.L = L;
    p.t_eV = t_eV;
    p.onsite_V_eV.assign(L, 0.0);
    p.is_pristine_wire = true;
    p.check_rtd_resonance = false;
    return p;
}

inline oracle_v7::NEGF1DParams build_symmetric_rtd_params() {
    // Symmetric 15-site double-barrier RTD:
    // Barriers of height 1.2 eV at {3, 4} and {10, 11}, 5-site well at {5, 6, 7, 8, 9}
    oracle_v7::NEGF1DParams p{};
    p.L = 15;
    p.t_eV = 1.0;
    p.onsite_V_eV.assign(p.L, 0.0);
    p.onsite_V_eV[3] = 1.2;
    p.onsite_V_eV[4] = 1.2;
    p.onsite_V_eV[10] = 1.2;
    p.onsite_V_eV[11] = 1.2;
    p.is_pristine_wire = false;
    p.check_rtd_resonance = true;
    return p;
}

inline oracle_v7::NEGFRibbonParams build_ribbon_params(bool has_defect) {
    oracle_v7::NEGFRibbonParams p{};
    p.W = 4;
    p.L = 8;
    p.tx_eV = 1.0;
    p.ty_eV = 1.0;
    p.has_defect = has_defect;
    p.defect_x = 4;
    p.defect_y = 1;
    p.defect_V_eV = 2.0;
    return p;
}

// ============================================================================
// 1. 1D NEGF Solver (Pristine Ballistic Wire & Symmetric Double-Barrier RTD)
// ============================================================================

inline oracle_v7::NEGF1DResult solve_negf_1d_internal(
    const oracle_v7::NEGF1DParams& p,
    std::size_t n_energy,
    bool use_omp) {
    oracle_v7::NEGF1DResult res{};
    res.E_grid.resize(n_energy);
    res.T_grid.resize(n_energy);

    const double E_min = -1.98 * p.t_eV;
    const double E_max =  1.98 * p.t_eV;
    const double dE = (E_max - E_min) / static_cast<double>(n_energy - 1);

    for (std::size_t k = 0; k < n_energy; ++k) {
        res.E_grid[k] = E_min + static_cast<double>(k) * dE;
    }

    if (!use_omp) {
        for (std::size_t k = 0; k < n_energy; ++k) {
            res.T_grid[k] = detail::compute_1d_negf_point(
                res.E_grid[k], p.t_eV, p.onsite_V_eV, 0.0, 0.0, nullptr);
        }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t k = 0; k < n_energy; ++k) {
            res.T_grid[k] = detail::compute_1d_negf_point(
                res.E_grid[k], p.t_eV, p.onsite_V_eV, 0.0, 0.0, nullptr);
        }
    }

    // Collect 16 full-matrix G^r probes across the spectrum for strict Dyson verification
    const std::size_t n_probes = std::min<std::size_t>(16, n_energy);
    res.probes.resize(n_probes);
    for (std::size_t i = 0; i < n_probes; ++i) {
        const std::size_t idx = (i * (n_energy - 1)) / std::max<std::size_t>(1, n_probes - 1);
        res.probes[i].E_eV = res.E_grid[idx];
        res.probes[i].T_E = detail::compute_1d_negf_point(
            res.probes[i].E_eV, p.t_eV, p.onsite_V_eV, 0.0, 0.0, &res.probes[i].Gr);
    }

    // For symmetric RTD, refine the first resonant peak E_r to exact T(E_r) = 1.0 via golden-section search
    if (p.check_rtd_resonance && n_energy >= 8) {
        // Locate first local maximum in the lower half of the band (E < 0.0)
        std::size_t best_k = 1;
        double best_T = -1.0;
        for (std::size_t k = 1; k + 1 < n_energy; ++k) {
            if (res.E_grid[k] < 0.0 && res.T_grid[k] > best_T) {
                best_T = res.T_grid[k];
                best_k = k;
            }
        }
        double a = res.E_grid[best_k > 0 ? best_k - 1 : 0];
        double b = res.E_grid[best_k + 1 < n_energy ? best_k + 1 : n_energy - 1];
        const double inv_phi = 0.6180339887498948482;
        double c = b - inv_phi * (b - a);
        double d = a + inv_phi * (b - a);
        double fc = detail::compute_1d_negf_point(c, p.t_eV, p.onsite_V_eV, 0.0, 0.0);
        double fd = detail::compute_1d_negf_point(d, p.t_eV, p.onsite_V_eV, 0.0, 0.0);
        for (int it = 0; it < 75; ++it) {
            if (fc < fd) {
                a = c;
                c = d;
                fc = fd;
                d = a + inv_phi * (b - a);
                fd = detail::compute_1d_negf_point(d, p.t_eV, p.onsite_V_eV, 0.0, 0.0);
            } else {
                b = d;
                d = c;
                fd = fc;
                c = b - inv_phi * (b - a);
                fc = detail::compute_1d_negf_point(c, p.t_eV, p.onsite_V_eV, 0.0, 0.0);
            }
        }
        const double E_r = 0.5 * (a + b);
        std::vector<cpx> Gr_peak;
        const double T_r = detail::compute_1d_negf_point(E_r, p.t_eV, p.onsite_V_eV, 0.0, 0.0, &Gr_peak);
        res.peak_resonance_E_eV = E_r;
        res.peak_resonance_T = T_r;
        res.probes.push_back(oracle_v7::NEGFProbe{E_r, T_r, std::move(Gr_peak)});
    } else {
        auto it = std::max_element(res.T_grid.begin(), res.T_grid.end());
        const std::size_t idx = static_cast<std::size_t>(std::distance(res.T_grid.begin(), it));
        res.peak_resonance_E_eV = res.E_grid[idx];
        res.peak_resonance_T = res.T_grid[idx];
    }

    return res;
}

inline oracle_v7::NEGF1DResult solve_negf_1d_scalar(
    const oracle_v7::NEGF1DParams& p,
    std::size_t n_energy = 2048) {
    return solve_negf_1d_internal(p, n_energy, false);
}

inline oracle_v7::NEGF1DResult solve_negf_1d_omp(
    const oracle_v7::NEGF1DParams& p,
    std::size_t n_energy = 2048) {
    return solve_negf_1d_internal(p, n_energy, true);
}

// ============================================================================
// 2. RTD Landauer I(V) Curve with Negative Differential Resistance (NDR)
// ============================================================================

inline oracle_v7::NEGFIVResult compute_rtd_iv_curve(
    const oracle_v7::NEGF1DParams& p_rtd,
    double E_res_0,
    std::size_t n_bias = 77,
    double V_max = 3.8) {
    oracle_v7::NEGFIVResult iv{};
    iv.bias_V.resize(n_bias);
    iv.current_uA.resize(n_bias, 0.0);

    // Place emitter Fermi level just below the first resonance E_res_0
    // so that increasing bias pulls E_res_0 into the emitter Fermi sea (peak)
    // and then drops E_res_0 below the emitter conduction band edge (valley -> NDR).
    const double E_F = E_res_0 - 0.18;
    const double kBT = 0.006635; // 77 K in eV
    const std::size_t n_quad = 320;

    for (std::size_t ib = 0; ib < n_bias; ++ib) {
        iv.bias_V[ib] = V_max * static_cast<double>(ib) / static_cast<double>(n_bias - 1);
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t ib = 0; ib < n_bias; ++ib) {
        const double V = iv.bias_V[ib];
        if (V <= 1.0e-12) {
            iv.current_uA[ib] = 0.0;
            continue;
        }
        const double eps_L =  0.5 * V;
        const double eps_R = -0.5 * V;
        const double mu_L = E_F + 0.5 * V;
        const double mu_R = E_F - 0.5 * V;

        std::vector<double> V_site(p_rtd.L);
        for (std::size_t i = 0; i < p_rtd.L; ++i) {
            const double frac = 0.5 - static_cast<double>(i) / static_cast<double>(p_rtd.L - 1);
            V_site[i] = p_rtd.onsite_V_eV[i] + V * frac;
        }

        // Integrate over active bias + thermal window within overlapping lead bands
        const double E_lo = std::max(std::max(eps_L, eps_R) - 2.0 * p_rtd.t_eV + 1.0e-5, mu_R - 10.0 * kBT);
        const double E_hi = std::min(std::min(eps_L, eps_R) + 2.0 * p_rtd.t_eV - 1.0e-5, mu_L + 10.0 * kBT);
        if (E_hi <= E_lo) {
            iv.current_uA[ib] = 0.0;
            continue;
        }
        const double dE = (E_hi - E_lo) / static_cast<double>(n_quad - 1);
        double integral = 0.0;
        for (std::size_t q = 0; q < n_quad; ++q) {
            const double E = E_lo + static_cast<double>(q) * dE;
            const double f_diff = detail::fermi_dirac(E, mu_L, kBT) - detail::fermi_dirac(E, mu_R, kBT);
            const double T = detail::compute_1d_negf_point(E, p_rtd.t_eV, V_site, eps_L, eps_R);
            const double w = (q == 0 || q + 1 == n_quad) ? 0.5 : 1.0;
            integral += w * T * f_diff * dE;
        }
        iv.current_uA[ib] = std::max(0.0, oracle_v7::G0_MICRO_S * integral);
    }

    // Identify peak and subsequent valley (NDR)
    std::size_t peak_idx = 0;
    for (std::size_t ib = 1; ib < n_bias; ++ib) {
        if (iv.current_uA[ib] > iv.current_uA[peak_idx]) {
            peak_idx = ib;
        }
    }
    iv.peak_bias_V = iv.bias_V[peak_idx];
    iv.peak_current_uA = iv.current_uA[peak_idx];

    std::size_t valley_idx = peak_idx;
    double min_after = iv.peak_current_uA;
    for (std::size_t ib = peak_idx + 1; ib < n_bias; ++ib) {
        if (iv.current_uA[ib] < min_after) {
            min_after = iv.current_uA[ib];
            valley_idx = ib;
        }
    }
    iv.valley_bias_V = iv.bias_V[valley_idx];
    iv.valley_current_uA = iv.current_uA[valley_idx];
    iv.pvr = (iv.valley_current_uA > 1.0e-12) ? (iv.peak_current_uA / iv.valley_current_uA) : 0.0;
    iv.has_ndr = (valley_idx > peak_idx) && (iv.pvr > 1.2);
    return iv;
}

// ============================================================================
// 3. Multi-Channel 2D Nanoribbon NEGF (Sancho-Rubio + Full M x M Dyson)
// ============================================================================

inline double compute_ribbon_negf_point(
    const oracle_v7::NEGFRibbonParams& p,
    double E,
    std::vector<cpx>* out_Gr = nullptr) {
    const std::size_t W = p.W;
    const std::size_t L = p.L;
    const std::size_t M = W * L;

    const auto sigW = detail::sancho_rubio_ribbon_self_energy(E, W, p.tx_eV, p.ty_eV);

    // Broadening matrix Gamma = i * (Sigma^r - Sigma^a)
    std::vector<cpx> gamW(W * W, cpx(0.0, 0.0));
    double max_gam = 0.0;
    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t j = 0; j < W; ++j) {
            const cpx g = cpx(0.0, 1.0) * (sigW[i * W + j] - std::conj(sigW[j * W + i]));
            gamW[i * W + j] = g;
            max_gam = std::max(max_gam, std::abs(g));
        }
    }
    if (out_Gr == nullptr && max_gam < 1.0e-14) {
        return 0.0;
    }

    // Build A = E I - H_C - Sigma_L - Sigma_R
    std::vector<cpx> A(M * M, cpx(0.0, 0.0));
    for (std::size_t x = 0; x < L; ++x) {
        for (std::size_t y = 0; y < W; ++y) {
            const std::size_t idx = x * W + y;
            double V = 0.0;
            if (p.has_defect && x == p.defect_x && y == p.defect_y) {
                V = p.defect_V_eV;
            }
            A[idx * M + idx] = cpx(E - V, 0.0);
            if (y > 0) A[idx * M + (idx - 1)] = cpx(p.ty_eV, 0.0);
            if (y + 1 < W) A[idx * M + (idx + 1)] = cpx(p.ty_eV, 0.0);
            if (x > 0) A[idx * M + (idx - W)] = cpx(p.tx_eV, 0.0);
            if (x + 1 < L) A[idx * M + (idx + W)] = cpx(p.tx_eV, 0.0);
        }
    }
    const std::size_t r_off = (L - 1) * W;
    for (std::size_t y1 = 0; y1 < W; ++y1) {
        for (std::size_t y2 = 0; y2 < W; ++y2) {
            A[y1 * M + y2] -= sigW[y1 * W + y2];
            A[(r_off + y1) * M + (r_off + y2)] -= sigW[y1 * W + y2];
        }
    }

    std::vector<cpx> Gr;
    if (!detail::invert_complex_matrix(std::move(A), M, Gr)) {
        if (out_Gr != nullptr) out_Gr->assign(M * M, cpx(0.0, 0.0));
        return 0.0;
    }

    // T(E) = Re Tr[Gamma_L * Gr_{0, L-1} * Gamma_R * (Gr_{0, L-1})^H]
    std::vector<cpx> X(W * W, cpx(0.0, 0.0));
    std::vector<cpx> Y(W * W, cpx(0.0, 0.0));
    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t j = 0; j < W; ++j) {
            cpx ax(0.0, 0.0);
            cpx ay(0.0, 0.0);
            for (std::size_t k = 0; k < W; ++k) {
                ax += gamW[i * W + k] * Gr[k * M + (r_off + j)];
                ay += gamW[i * W + k] * std::conj(Gr[j * M + (r_off + k)]);
            }
            X[i * W + j] = ax;
            Y[i * W + j] = ay;
        }
    }
    cpx tr(0.0, 0.0);
    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t k = 0; k < W; ++k) {
            tr += X[i * W + k] * Y[k * W + i];
        }
    }

    if (out_Gr != nullptr) {
        *out_Gr = std::move(Gr);
    }
    return tr.real();
}

struct RibbonWorkspace {
    std::vector<cpx> H00, eps_s, eps, alpha, beta;
    std::vector<cpx> M, g, g_alpha, g_beta, a_gb, b_ga, a_new, b_new;
    std::vector<cpx> sig, D, F, J, Jinv, delta;
    std::vector<cpx> gamW, A, Gr, X, Y;
    void resize(std::size_t W, std::size_t L) {
        const std::size_t WW = W * W;
        const std::size_t MM = (W * L) * (W * L);
        if (H00.size() != WW) {
            H00.resize(WW); eps_s.resize(WW); eps.resize(WW); alpha.resize(WW); beta.resize(WW);
            M.resize(WW); g.resize(WW); g_alpha.resize(WW); g_beta.resize(WW);
            a_gb.resize(WW); b_ga.resize(WW); a_new.resize(WW); b_new.resize(WW);
            sig.resize(WW); D.resize(WW); F.resize(WW); J.resize(WW); Jinv.resize(WW); delta.resize(WW);
            gamW.resize(WW); X.resize(WW); Y.resize(WW);
        }
        if (A.size() != MM) {
            A.resize(MM); Gr.resize(MM);
        }
    }
};

inline bool invert_complex_matrix_inplace(
    std::vector<cpx>& A,
    std::size_t n,
    std::vector<cpx>& inv_out) {
    std::fill(inv_out.begin(), inv_out.end(), cpx(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        inv_out[i * n + i] = cpx(1.0, 0.0);
    }
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = col;
        double max_norm = std::norm(A[col * n + col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            const double nr = std::norm(A[r * n + col]);
            if (nr > max_norm) {
                max_norm = nr;
                piv = r;
            }
        }
        if (max_norm <= 1.0e-300 || !std::isfinite(max_norm)) return false;
        if (piv != col) {
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(A[col * n + j], A[piv * n + j]);
                std::swap(inv_out[col * n + j], inv_out[piv * n + j]);
            }
        }
        const cpx inv_diag = cpx(1.0, 0.0) / A[col * n + col];
        for (std::size_t j = col; j < n; ++j) A[col * n + j] *= inv_diag;
        for (std::size_t j = 0; j < n; ++j) inv_out[col * n + j] *= inv_diag;
        for (std::size_t r = 0; r < n; ++r) {
            if (r == col) continue;
            const cpx factor = A[r * n + col];
            if (factor == cpx(0.0, 0.0)) continue;
            for (std::size_t j = col; j < n; ++j) A[r * n + j] -= factor * A[col * n + j];
            for (std::size_t j = 0; j < n; ++j) inv_out[r * n + j] -= factor * inv_out[col * n + j];
        }
    }
    return true;
}

inline void mat_mul_cpx_ws(
    const std::vector<cpx>& A,
    const std::vector<cpx>& B,
    std::vector<cpx>& C,
    std::size_t n) {
    std::fill(C.begin(), C.end(), cpx(0.0, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t k = 0; k < n; ++k) {
            const cpx aik = A[i * n + k];
            if (aik == cpx(0.0, 0.0)) continue;
            for (std::size_t j = 0; j < n; ++j) {
                C[i * n + j] += aik * B[k * n + j];
            }
        }
    }
}

inline double compute_ribbon_negf_point_ws(
    const oracle_v7::NEGFRibbonParams& p,
    double E,
    RibbonWorkspace& ws) {
    const std::size_t W = p.W;
    const std::size_t L = p.L;
    const std::size_t WW = W * W;
    ws.resize(W, L);

    std::fill(ws.H00.begin(), ws.H00.end(), cpx(0.0, 0.0));
    std::fill(ws.eps_s.begin(), ws.eps_s.end(), cpx(0.0, 0.0));
    std::fill(ws.eps.begin(), ws.eps.end(), cpx(0.0, 0.0));
    std::fill(ws.alpha.begin(), ws.alpha.end(), cpx(0.0, 0.0));
    std::fill(ws.beta.begin(), ws.beta.end(), cpx(0.0, 0.0));

    for (std::size_t y = 0; y < W; ++y) {
        if (y > 0) {
            ws.H00[y * W + (y - 1)] = cpx(-p.ty_eV, 0.0);
            ws.eps_s[y * W + (y - 1)] = cpx(-p.ty_eV, 0.0);
            ws.eps[y * W + (y - 1)] = cpx(-p.ty_eV, 0.0);
        }
        if (y + 1 < W) {
            ws.H00[y * W + (y + 1)] = cpx(-p.ty_eV, 0.0);
            ws.eps_s[y * W + (y + 1)] = cpx(-p.ty_eV, 0.0);
            ws.eps[y * W + (y + 1)] = cpx(-p.ty_eV, 0.0);
        }
        ws.alpha[y * W + y] = cpx(-p.tx_eV, 0.0);
        ws.beta[y * W + y] = cpx(-p.tx_eV, 0.0);
    }

    const cpx zE(E, 1.0e-11);
    for (int it = 0; it < 90; ++it) {
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t j = 0; j < W; ++j) {
                ws.M[i * W + j] = (i == j ? zE : cpx(0.0, 0.0)) - ws.eps[i * W + j];
            }
        }
        if (!invert_complex_matrix_inplace(ws.M, W, ws.g)) break;
        mat_mul_cpx_ws(ws.g, ws.alpha, ws.g_alpha, W);
        mat_mul_cpx_ws(ws.g, ws.beta, ws.g_beta, W);
        mat_mul_cpx_ws(ws.alpha, ws.g_beta, ws.a_gb, W);
        mat_mul_cpx_ws(ws.beta, ws.g_alpha, ws.b_ga, W);
        mat_mul_cpx_ws(ws.alpha, ws.g_alpha, ws.a_new, W);
        mat_mul_cpx_ws(ws.beta, ws.g_beta, ws.b_new, W);

        double max_ab = 0.0;
        for (std::size_t k = 0; k < WW; ++k) {
            ws.eps_s[k] += ws.a_gb[k];
            ws.eps[k] += ws.a_gb[k] + ws.b_ga[k];
            max_ab = std::max(max_ab, std::max(std::abs(ws.a_new[k]), std::abs(ws.b_new[k])));
        }
        ws.alpha.swap(ws.a_new);
        ws.beta.swap(ws.b_new);
        if (max_ab < 1.0e-14) break;
    }

    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t j = 0; j < W; ++j) {
            ws.M[i * W + j] = (i == j ? zE : cpx(0.0, 0.0)) - ws.eps_s[i * W + j];
        }
    }
    invert_complex_matrix_inplace(ws.M, W, ws.sig);
    const double tx2 = p.tx_eV * p.tx_eV;
    for (cpx& v : ws.sig) v *= tx2;

    for (int nit = 0; nit < 3; ++nit) {
        for (std::size_t i = 0; i < W; ++i) {
            for (std::size_t j = 0; j < W; ++j) {
                const cpx e_h = (i == j ? cpx(E, 0.0) : cpx(0.0, 0.0)) - ws.H00[i * W + j];
                ws.D[i * W + j] = e_h - ws.sig[i * W + j];
                ws.J[i * W + j] = e_h - 2.0 * ws.sig[i * W + j];
            }
        }
        mat_mul_cpx_ws(ws.sig, ws.D, ws.F, W);
        double max_f = 0.0;
        for (std::size_t i = 0; i < W; ++i) ws.F[i * W + i] -= cpx(tx2, 0.0);
        for (const cpx& v : ws.F) max_f = std::max(max_f, std::abs(v));
        if (max_f < 1.0e-15) break;
        if (!invert_complex_matrix_inplace(ws.J, W, ws.Jinv)) break;
        mat_mul_cpx_ws(ws.F, ws.Jinv, ws.delta, W);
        for (std::size_t k = 0; k < WW; ++k) ws.sig[k] -= ws.delta[k];
    }

    double max_gam = 0.0;
    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t j = 0; j < W; ++j) {
            const cpx gv = cpx(0.0, 1.0) * (ws.sig[i * W + j] - std::conj(ws.sig[j * W + i]));
            ws.gamW[i * W + j] = gv;
            max_gam = std::max(max_gam, std::abs(gv));
        }
    }
    if (max_gam < 1.0e-14) return 0.0;

    // Exact block-tridiagonal Recursive Green's Function (RGF): O(L * W^3) vs O(L^3 * W^3).
    // Forward sweep: gL[0] = A_0^{-1}, gL[x] = (A_x - tx^2 * gL[x-1])^{-1}.
    // Backward sweep: G_{0, L-1} = (-tx)^{L-1} * gL[0] * gL[1] * ... * gL[L-1].
    std::vector<std::vector<cpx>> gL(L, std::vector<cpx>(WW, cpx(0.0, 0.0)));
    for (std::size_t x = 0; x < L; ++x) {
        std::fill(ws.M.begin(), ws.M.end(), cpx(0.0, 0.0));
        for (std::size_t y = 0; y < W; ++y) {
            double V = 0.0;
            if (p.has_defect && x == p.defect_x && y == p.defect_y) V = p.defect_V_eV;
            ws.M[y * W + y] = cpx(E - V, 0.0);
            if (y > 0) ws.M[y * W + (y - 1)] = cpx(p.ty_eV, 0.0);
            if (y + 1 < W) ws.M[y * W + (y + 1)] = cpx(p.ty_eV, 0.0);
        }
        if (x == 0) {
            for (std::size_t k = 0; k < WW; ++k) ws.M[k] -= ws.sig[k];
        }
        if (x + 1 == L) {
            for (std::size_t k = 0; k < WW; ++k) ws.M[k] -= ws.sig[k];
        }
        if (x > 0) {
            for (std::size_t k = 0; k < WW; ++k) ws.M[k] -= tx2 * gL[x - 1][k];
        }
        if (!invert_complex_matrix_inplace(ws.M, W, gL[x])) return 0.0;
    }

    // Backward recursion for G_{0, L-1} stored in ws.D (W x W)
    ws.D = gL[L - 1];
    for (int x = static_cast<int>(L) - 2; x >= 0; --x) {
        mat_mul_cpx_ws(gL[static_cast<std::size_t>(x)], ws.D, ws.F, W);
        for (std::size_t k = 0; k < WW; ++k) {
            ws.D[k] = -p.tx_eV * ws.F[k];
        }
    }

    // T(E) = Re Tr[Gamma_L * G_{0, L-1} * Gamma_R * (G_{0, L-1})^H]
    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t j = 0; j < W; ++j) {
            cpx ax(0.0, 0.0), ay(0.0, 0.0);
            for (std::size_t k = 0; k < W; ++k) {
                ax += ws.gamW[i * W + k] * ws.D[k * W + j];
                ay += ws.gamW[i * W + k] * std::conj(ws.D[j * W + k]);
            }
            ws.X[i * W + j] = ax;
            ws.Y[i * W + j] = ay;
        }
    }
    cpx tr(0.0, 0.0);
    for (std::size_t i = 0; i < W; ++i) {
        for (std::size_t k = 0; k < W; ++k) {
            tr += ws.X[i * W + k] * ws.Y[k * W + i];
        }
    }
    return tr.real();
}

inline oracle_v7::NEGFRibbonResult solve_negf_ribbon_internal(
    const oracle_v7::NEGFRibbonParams& p,
    std::size_t n_energy,
    bool use_omp) {
    oracle_v7::NEGFRibbonResult res{};
    res.E_grid.resize(n_energy);
    res.T_grid.resize(n_energy, 0.0);

    // Span full 2D ribbon bandwidth [-(2*tx + 2*ty), +(2*tx + 2*ty)]
    const double E_max = 2.0 * p.tx_eV + 2.0 * p.ty_eV - 0.05;
    const double E_min = -E_max;
    const double dE = (E_max - E_min) / static_cast<double>(n_energy - 1);
    for (std::size_t k = 0; k < n_energy; ++k) {
        res.E_grid[k] = E_min + static_cast<double>(k) * dE;
    }

    if (!use_omp) {
        for (std::size_t k = 0; k < n_energy; ++k) {
            res.T_grid[k] = compute_ribbon_negf_point(p, res.E_grid[k], nullptr);
        }
    } else {
#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            RibbonWorkspace ws;
            ws.resize(p.W, p.L);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
            for (std::size_t k = 0; k < n_energy; ++k) {
                res.T_grid[k] = compute_ribbon_negf_point_ws(p, res.E_grid[k], ws);
            }
        }
    }

    double max_T = 0.0;
    for (double T : res.T_grid) {
        max_T = std::max(max_T, T);
    }
    res.max_channels_observed = static_cast<int>(std::llround(max_T));

    // Collect 12 interior probe energies well away from subband Van Hove edges
    // for strict < 1e-12 Dyson & Sancho-Rubio vs analytical eigenmode verification
    const std::vector<double> probe_Es = {
        -3.10, -2.50, -1.90, -1.30, -0.75, -0.25,
         0.25,  0.75,  1.30,  1.90,  2.50,  3.10
    };
    res.probes.resize(probe_Es.size());
    for (std::size_t i = 0; i < probe_Es.size(); ++i) {
        res.probes[i].E_eV = probe_Es[i];
        res.probes[i].T_E = compute_ribbon_negf_point(p, probe_Es[i], &res.probes[i].Gr);
    }
    return res;
}

inline oracle_v7::NEGFRibbonResult solve_negf_ribbon_scalar(
    const oracle_v7::NEGFRibbonParams& p,
    std::size_t n_energy = 2048) {
    return solve_negf_ribbon_internal(p, n_energy, false);
}

inline oracle_v7::NEGFRibbonResult solve_negf_ribbon_omp(
    const oracle_v7::NEGFRibbonParams& p,
    std::size_t n_energy = 2048) {
    return solve_negf_ribbon_internal(p, n_energy, true);
}

} // namespace northstar::mat::v18
