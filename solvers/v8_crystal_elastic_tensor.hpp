#pragma once

#include "../oracle/mat_v3_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v8 {

using oracle::K_COULOMB_EV_A;
using oracle_v2::EV_PER_A3_TO_GPA;
using oracle_v2::MLIPParams;
using oracle_v3::CrystalModelType;
using oracle_v3::CrystalSpec;
using oracle_v3::ElasticTensorResult;
using oracle_v3::ElasticVerifyReport;
using oracle_v3::INV_SQRT_PI;
using oracle_v3::PI;

struct CrystalElasticSummary {
    std::string name;
    std::string lattice;
    std::size_t num_atoms = 0;
    double a0_A = 0.0;
    CrystalSpec spec{};
    ElasticTensorResult tensor{};
    ElasticVerifyReport verify{};
};

// OpenMP-accelerated 3x3 triclinic Cauchy virial stress solver (independent of oracle loop)
inline std::array<double, 9> compute_stress_omp_GPa(const CrystalSpec& spec,
                                                    const std::vector<double>& sx,
                                                    const std::vector<double>& sy,
                                                    const std::vector<double>& sz,
                                                    const std::vector<double>& q,
                                                    double L0,
                                                    const std::array<double, 9>& eps) {
    std::array<double, 9> H{};
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            H[r * 3 + c] = ((r == c ? 1.0 : 0.0) + eps[r * 3 + c]) * L0;
        }
    }
    const double detH =
        H[0] * (H[4] * H[8] - H[5] * H[7]) -
        H[1] * (H[3] * H[8] - H[5] * H[6]) +
        H[2] * (H[3] * H[7] - H[4] * H[6]);
    const double V = std::abs(detH);
    const std::size_t N = sx.size();
    const double rc = spec.rc_A;
    const double rc2 = rc * rc;
    const double inv_rc = 1.0 / rc;

    double w0 = 0.0, w1 = 0.0, w2 = 0.0;
    double w3 = 0.0, w4 = 0.0, w5 = 0.0;
    double w6 = 0.0, w7 = 0.0, w8 = 0.0;

    if (spec.model == CrystalModelType::FCC_LJ_ARGON) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : w0, w1, w2, w3, w4, w5, w6, w7, w8)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dsx = sx[i] - sx[j];
                double dsy = sy[i] - sy[j];
                double dsz = sz[i] - sz[j];
                dsx -= std::round(dsx);
                dsy -= std::round(dsy);
                dsz -= std::round(dsz);
                const double dx = H[0] * dsx + H[1] * dsy + H[2] * dsz;
                const double dy = H[3] * dsx + H[4] * dsy + H[5] * dsz;
                const double dz = H[6] * dsx + H[7] * dsy + H[8] * dsz;
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double sr = spec.lj_sigma * inv_r;
                    const double sr2 = sr * sr;
                    const double sr6 = sr2 * sr2 * sr2;
                    const double sr12 = sr6 * sr6;
                    const double u0 = 4.0 * spec.lj_epsilon * (sr12 - sr6);
                    const double du0 = -24.0 * spec.lj_epsilon * inv_r * (2.0 * sr12 - sr6);
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_rc, fc, dfc);
                    const double c = (du0 * fc + u0 * dfc) * inv_r;
                    w0 += c * dx * dx; w1 += c * dx * dy; w2 += c * dx * dz;
                    w3 += c * dy * dx; w4 += c * dy * dy; w5 += c * dy * dz;
                    w6 += c * dz * dx; w7 += c * dz * dy; w8 += c * dz * dz;
                }
            }
        }
    } else if (spec.model == CrystalModelType::FCC_EAM_MLIP) {
        const MLIPParams& mp = spec.mlip;
        const double mrc = mp.rc;
        const double mrc2 = mrc * mrc;
        const double inv_mrc = 1.0 / mrc;
        std::vector<double> rho(N, 0.0);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            double ri = 0.0;
            for (std::size_t j = 0; j < N; ++j) {
                if (i == j) continue;
                double dsx = sx[i] - sx[j];
                double dsy = sy[i] - sy[j];
                double dsz = sz[i] - sz[j];
                dsx -= std::round(dsx);
                dsy -= std::round(dsy);
                dsz -= std::round(dsz);
                const double dx = H[0] * dsx + H[1] * dsy + H[2] * dsz;
                const double dy = H[3] * dsx + H[4] * dsy + H[5] * dsz;
                const double dz = H[6] * dsx + H[7] * dsy + H[8] * dsz;
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < mrc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_mrc, fc, dfc);
                    const double drs = r - mp.bp_rs;
                    ri += std::exp(-mp.bp_eta * drs * drs) * fc;
                }
            }
            rho[i] = ri;
        }
        std::vector<double> dF(N, 0.0);
        for (std::size_t i = 0; i < N; ++i) {
            dF[i] = oracle_v2::mlip_embedding_deriv(rho[i], mp);
        }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : w0, w1, w2, w3, w4, w5, w6, w7, w8)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dsx = sx[i] - sx[j];
                double dsy = sy[i] - sy[j];
                double dsz = sz[i] - sz[j];
                dsx -= std::round(dsx);
                dsy -= std::round(dsy);
                dsz -= std::round(dsz);
                const double dx = H[0] * dsx + H[1] * dsy + H[2] * dsz;
                const double dy = H[3] * dsx + H[4] * dsy + H[5] * dsz;
                const double dz = H[6] * dsx + H[7] * dsy + H[8] * dsz;
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < mrc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_mrc, fc, dfc);
                    const double e1 = std::exp(-mp.pair_alpha * (r - mp.pair_r0));
                    const double e2 = e1 * e1;
                    const double phi0 = mp.pair_De * (e2 - 2.0 * e1);
                    const double dphi0 = -2.0 * mp.pair_alpha * mp.pair_De * (e2 - e1);
                    const double dphi = dphi0 * fc + phi0 * dfc;
                    const double drs = r - mp.bp_rs;
                    const double g_bp = std::exp(-mp.bp_eta * drs * drs);
                    const double dpsi = g_bp * (-2.0 * mp.bp_eta * drs * fc + dfc);
                    const double c = (dphi + (dF[i] + dF[j]) * dpsi) * inv_r;
                    w0 += c * dx * dx; w1 += c * dx * dy; w2 += c * dx * dz;
                    w3 += c * dy * dx; w4 += c * dy * dy; w5 += c * dy * dz;
                    w6 += c * dz * dx; w7 += c * dz * dy; w8 += c * dz * dz;
                }
            }
        }
    } else {
        // Ionic Rock-Salt NaCl: Born-Mayer + Triclinic Ewald (half-space k-vectors + OpenMP)
        const double alpha = spec.ewald_alpha;
        const double alpha2 = alpha * alpha;
        const double two_alpha_over_sqrt_pi = 2.0 * alpha * INV_SQRT_PI;
        const double inv_bm_rho = 1.0 / spec.bm_rho_A;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : w0, w1, w2, w3, w4, w5, w6, w7, w8)
#endif
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = i + 1; j < N; ++j) {
                double dsx = sx[i] - sx[j];
                double dsy = sy[i] - sy[j];
                double dsz = sz[i] - sz[j];
                dsx -= std::round(dsx);
                dsy -= std::round(dsy);
                dsz -= std::round(dsz);
                const double dx = H[0] * dsx + H[1] * dsy + H[2] * dsz;
                const double dy = H[3] * dsx + H[4] * dsy + H[5] * dsz;
                const double dz = H[6] * dsx + H[7] * dsy + H[8] * dsz;
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc2 && r2 > 0.0) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double inv_r2 = inv_r * inv_r;
                    double fc = 0.0, dfc = 0.0;
                    oracle_v2::mlip_cutoff(r, inv_rc, fc, dfc);
                    const double u_bm = spec.bm_A_eV * std::exp(-r * inv_bm_rho);
                    const double du_bm = -u_bm * inv_bm_rho;
                    double c = (du_bm * fc + u_bm * dfc) * inv_r;

                    const double ar = alpha * r;
                    const double erfc_ar = std::erfc(ar);
                    const double exp_mar2 = std::exp(-ar * ar);
                    const double qq = K_COULOMB_EV_A * q[i] * q[j];
                    c -= qq * (erfc_ar * inv_r + two_alpha_over_sqrt_pi * exp_mar2) * inv_r2;

                    w0 += c * dx * dx; w1 += c * dx * dy; w2 += c * dx * dz;
                    w3 += c * dy * dx; w4 += c * dy * dy; w5 += c * dy * dz;
                    w6 += c * dz * dx; w7 += c * dz * dy; w8 += c * dz * dz;
                }
            }
        }

        const double inv_det = 1.0 / detH;
        std::array<double, 9> B{};
        B[0] = 2.0 * PI * (H[4] * H[8] - H[5] * H[7]) * inv_det;
        B[1] = 2.0 * PI * (H[5] * H[6] - H[3] * H[8]) * inv_det;
        B[2] = 2.0 * PI * (H[3] * H[7] - H[4] * H[6]) * inv_det;
        B[3] = 2.0 * PI * (H[2] * H[7] - H[1] * H[8]) * inv_det;
        B[4] = 2.0 * PI * (H[0] * H[8] - H[2] * H[6]) * inv_det;
        B[5] = 2.0 * PI * (H[1] * H[6] - H[0] * H[7]) * inv_det;
        B[6] = 2.0 * PI * (H[1] * H[5] - H[2] * H[4]) * inv_det;
        B[7] = 2.0 * PI * (H[2] * H[3] - H[0] * H[5]) * inv_det;
        B[8] = 2.0 * PI * (H[0] * H[4] - H[1] * H[3]) * inv_det;

        const double inv_4alpha2 = 1.0 / (4.0 * alpha2);
        const double inv_2alpha2 = 1.0 / (2.0 * alpha2);
        const double four_pi_over_V = (4.0 * PI) / V;
        const int kmax = spec.ewald_kmax;
        const int k2_max = kmax * kmax;

        struct KVec { int nx, ny, nz; };
        std::vector<KVec> kvecs;
        for (int nx = 0; nx <= kmax; ++nx) {
            const int ny_min = (nx == 0) ? 0 : -kmax;
            for (int ny = ny_min; ny <= kmax; ++ny) {
                const int nz_min = (nx == 0 && ny == 0) ? 1 : -kmax;
                for (int nz = nz_min; nz <= kmax; ++nz) {
                    if (nx * nx + ny * ny + nz * nz <= k2_max) {
                        kvecs.push_back({nx, ny, nz});
                    }
                }
            }
        }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+ : w0, w1, w2, w3, w4, w5, w6, w7, w8)
#endif
        for (std::size_t ki = 0; ki < kvecs.size(); ++ki) {
            const double dnx = static_cast<double>(kvecs[ki].nx);
            const double dny = static_cast<double>(kvecs[ki].ny);
            const double dnz = static_cast<double>(kvecs[ki].nz);
            const double kx = B[0] * dnx + B[1] * dny + B[2] * dnz;
            const double ky = B[3] * dnx + B[4] * dny + B[5] * dnz;
            const double kz = B[6] * dnx + B[7] * dny + B[8] * dnz;
            const double k2 = kx * kx + ky * ky + kz * kz;
            const double ak = four_pi_over_V * std::exp(-k2 * inv_4alpha2) / k2;

            double sc = 0.0, ss = 0.0;
            for (std::size_t j = 0; j < N; ++j) {
                const double phase = 2.0 * PI * (dnx * sx[j] + dny * sy[j] + dnz * sz[j]);
                sc += q[j] * std::cos(phase);
                ss += q[j] * std::sin(phase);
            }
            // Half-space factor 2 cancels 0.5
            const double u_k = K_COULOMB_EV_A * ak * (sc * sc + ss * ss);
            const double coeff = 2.0 / k2 + inv_2alpha2;

            w0 += u_k * (-1.0 + coeff * kx * kx);
            w1 += u_k * (coeff * kx * ky);
            w2 += u_k * (coeff * kx * kz);
            w3 += u_k * (coeff * ky * kx);
            w4 += u_k * (-1.0 + coeff * ky * ky);
            w5 += u_k * (coeff * ky * kz);
            w6 += u_k * (coeff * kz * kx);
            w7 += u_k * (coeff * kz * ky);
            w8 += u_k * (-1.0 + coeff * kz * kz);
        }
    }

    const double scale = EV_PER_A3_TO_GPA / V;
    return {w0 * scale, w1 * scale, w2 * scale,
            w3 * scale, w4 * scale, w5 * scale,
            w6 * scale, w7 * scale, w8 * scale};
}

// Bisection to locate zero-pressure equilibrium lattice parameter a0 (P(a0) = 0)
inline double find_equilibrium_a0(CrystalSpec spec, double a_lo, double a_hi, int iters = 32) {
    std::vector<double> sx, sy, sz, q;
    double L0 = 0.0;
    const std::array<double, 9> eps0 = {0, 0, 0, 0, 0, 0, 0, 0, 0};

    auto eval_pressure = [&](double a) {
        spec.a0_A = a;
        oracle_v3::build_crystal_fractional(spec, sx, sy, sz, q, L0);
        const auto s = compute_stress_omp_GPa(spec, sx, sy, sz, q, L0, eps0);
        return -(s[0] + s[4] + s[8]) / 3.0; // Positive under compression (small a), negative under tension (large a)
    };

    double lo = a_lo, hi = a_hi;
    for (int it = 0; it < iters; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (eval_pressure(mid) > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

inline ElasticTensorResult solve_elastic_tensor(const CrystalSpec& spec, double strain_delta = 1e-5) {
    ElasticTensorResult res{};
    std::vector<double> sx, sy, sz, q;
    double L0 = 0.0;
    oracle_v3::build_crystal_fractional(spec, sx, sy, sz, q, L0);

    const std::array<double, 9> eps0 = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    const auto s0 = compute_stress_omp_GPa(spec, sx, sy, sz, q, L0, eps0);
    res.residual_pressure_GPa = -(s0[0] + s0[4] + s0[8]) / 3.0;

    std::array<double, 9> ep_x = eps0, em_x = eps0;
    ep_x[0] = +strain_delta;
    em_x[0] = -strain_delta;
    const auto sp_x = compute_stress_omp_GPa(spec, sx, sy, sz, q, L0, ep_x);
    const auto sm_x = compute_stress_omp_GPa(spec, sx, sy, sz, q, L0, em_x);

    res.C11_GPa = (sp_x[0] - sm_x[0]) / (2.0 * strain_delta);
    res.C12_GPa = 0.5 * ((sp_x[4] - sm_x[4]) + (sp_x[8] - sm_x[8])) / (2.0 * strain_delta);

    std::array<double, 9> ep_s = eps0, em_s = eps0;
    ep_s[1] = +0.5 * strain_delta;
    ep_s[3] = +0.5 * strain_delta;
    em_s[1] = -0.5 * strain_delta;
    em_s[3] = -0.5 * strain_delta;
    const auto sp_s = compute_stress_omp_GPa(spec, sx, sy, sz, q, L0, ep_s);
    const auto sm_s = compute_stress_omp_GPa(spec, sx, sy, sz, q, L0, em_s);

    res.C44_GPa = (sp_s[1] - sm_s[1]) / (2.0 * strain_delta);
    res.born_stable = ((res.C11_GPa - res.C12_GPa) > 0.0) &&
                      ((res.C11_GPa + 2.0 * res.C12_GPa) > 0.0) &&
                      (res.C44_GPa > 0.0);

    res.K_VRH_GPa = (res.C11_GPa + 2.0 * res.C12_GPa) / 3.0;
    if (res.born_stable) {
        const double G_V = (res.C11_GPa - res.C12_GPa + 3.0 * res.C44_GPa) / 5.0;
        const double G_R = (5.0 * (res.C11_GPa - res.C12_GPa) * res.C44_GPa) /
                           (4.0 * res.C44_GPa + 3.0 * (res.C11_GPa - res.C12_GPa));
        res.G_VRH_GPa = 0.5 * (G_V + G_R);
        res.poisson_ratio = (3.0 * res.K_VRH_GPa - 2.0 * res.G_VRH_GPa) /
                            (2.0 * (3.0 * res.K_VRH_GPa + res.G_VRH_GPa));
    }
    res.cauchy_pressure_GPa = res.C12_GPa - res.C44_GPa;
    return res;
}

inline std::vector<CrystalElasticSummary> run_elastic_suite() {
    std::vector<CrystalElasticSummary> results;

    // 1. FCC LJ Argon (central pair potential -> Cauchy relation C12 - C44 ~ 0)
    {
        CrystalSpec s{};
        s.model = CrystalModelType::FCC_LJ_ARGON;
        s.reps = 3;
        s.rc_A = 7.2;
        s.lj_epsilon = 0.010323;
        s.lj_sigma = 3.405;
        s.a0_A = find_equilibrium_a0(s, 5.00, 5.60);

        CrystalElasticSummary out;
        out.name = "FCC LJ Argon";
        out.lattice = "FCC (3x3x3)";
        out.num_atoms = static_cast<std::size_t>(s.reps * s.reps * s.reps * 4);
        out.a0_A = s.a0_A;
        out.spec = s;
        out.tensor = solve_elastic_tensor(s);
        out.verify = oracle_v3::verify_elastic_tensor(s, out.tensor);
        results.push_back(out);
    }

    // 2. FCC EAM Metal (from v4_avx2_mlip -> many-body metallic positive Cauchy pressure C12 > C44)
    {
        CrystalSpec s{};
        s.model = CrystalModelType::FCC_EAM_MLIP;
        s.reps = 4;
        s.mlip = MLIPParams{};
        s.mlip.rc = 6.0;
        s.rc_A = 6.0;
        s.a0_A = find_equilibrium_a0(s, 3.40, 4.60);
        s.mlip.box_L = static_cast<double>(s.reps) * s.a0_A;

        CrystalElasticSummary out;
        out.name = "FCC EAM Metal (v4 MLIP)";
        out.lattice = "FCC (4x4x4)";
        out.num_atoms = static_cast<std::size_t>(s.reps * s.reps * s.reps * 4);
        out.a0_A = s.a0_A;
        out.spec = s;
        out.tensor = solve_elastic_tensor(s);
        out.verify = oracle_v3::verify_elastic_tensor(s, out.tensor);
        results.push_back(out);
    }

    // 3. Ionic Rock-Salt NaCl Crystal (Born-Mayer + 3D Ewald Electrostatics)
    {
        CrystalSpec s{};
        s.model = CrystalModelType::IONIC_ROCKSALT_NACL;
        s.reps = 2;
        s.rc_A = 5.2;
        s.bm_A_eV = 1256.0;
        s.bm_rho_A = 0.317;
        s.ewald_alpha = 0.72;
        s.ewald_kmax = 8;
        s.a0_A = find_equilibrium_a0(s, 5.25, 6.10);

        CrystalElasticSummary out;
        out.name = "Ionic Rock-Salt NaCl";
        out.lattice = "B1 Rock-Salt (2x2x2)";
        out.num_atoms = static_cast<std::size_t>(s.reps * s.reps * s.reps * 8);
        out.a0_A = s.a0_A;
        out.spec = s;
        out.tensor = solve_elastic_tensor(s);
        out.verify = oracle_v3::verify_elastic_tensor(s, out.tensor);
        results.push_back(out);
    }

    return results;
}

} // namespace northstar::mat::v8
