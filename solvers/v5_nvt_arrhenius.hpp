#pragma once

#include "../oracle/mlip_dock_oracle.hpp"
#include "v2_avx2_omp_md.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v5 {

using oracle::AtomSystem;
using oracle::ForceParams;
using oracle::ForceResult;
using oracle::K_ACC_A2_FS2_PER_EV_U;
using oracle::K_BOLTZMANN_EV_K;
using oracle_v2::ArrheniusVerifyReport;
using oracle_v2::NVTPoint;

struct NVTTemperatureRun {
    double T_target_K = 0.0;
    double T_avg_K = 0.0;
    double T_std_K = 0.0;
    double temp_rel_err = 0.0;
    double D_cm2_s = 0.0;
    double sigma_mS_cm = 0.0;
    std::vector<double> msd_time_ps;
    std::vector<double> msd_A2;
};

struct ArrheniusResult {
    std::vector<NVTTemperatureRun> runs;
    double Ea_eV = 0.0;
    double D0_cm2_s = 0.0;
    double r2 = 0.0;
    double max_temp_rel_err = 0.0;
    double n_Li_per_A3 = 0.0;
    bool oracle_verified = false;
    ArrheniusVerifyReport report;
};

inline NVTTemperatureRun run_nvt_langevin_diffusion(double T_target_K,
                                                    int eq_steps = 400,
                                                    int prod_steps = 2400,
                                                    uint64_t seed = 2026) {
    NVTTemperatureRun out{};
    out.T_target_K = T_target_K;

    constexpr int n_side = 4;
    constexpr double a_lat = 3.80;                     // Superionic channel spacing (A)
    constexpr double L = static_cast<double>(n_side) * a_lat; // 15.20 A
    constexpr double invL = 1.0 / L;
    constexpr double two_pi_over_a = 2.0 * 3.14159265358979323846 / a_lat;
    constexpr double U_barrier_eV = 0.145;             // Superionic hopping barrier (eV)
    constexpr double f_lat_amp = 0.5 * U_barrier_eV * two_pi_over_a;
    constexpr double li_mass_u = 6.941;
    constexpr double dt_fs = 2.0;
    constexpr double gamma_inv_fs = 0.015;             // Langevin friction (1/fs)

    // 128 mobile Li+ ions (2 per 3.8 A cubic subcell, high superionic density)
    constexpr std::size_t N = 128;
    AtomSystem sys;
    sys.resize(N);

    ForceParams fp{};
    fp.box_L = L;
    fp.rc = 5.5;
    fp.lj_epsilon = 0.008;
    fp.lj_sigma = 2.15;
    fp.kappa = 0.70;
    fp.eps_r = 8.0;

    std::mt19937_64 rng(seed + static_cast<uint64_t>(T_target_K * 100.0));
    std::uniform_real_distribution<double> jit(-0.25, 0.25);
    std::normal_distribution<double> g01(0.0, 1.0);

    const double sigma_v0 = std::sqrt(K_BOLTZMANN_EV_K * T_target_K * K_ACC_A2_FS2_PER_EV_U / li_mass_u);
    std::size_t idx = 0;
    for (int ix = 0; ix < n_side; ++ix) {
        for (int iy = 0; iy < n_side; ++iy) {
            for (int iz = 0; iz < n_side; ++iz) {
                for (int b = 0; b < 2; ++b) {
                    const double shift = (b == 0) ? 0.0 : 0.5;
                    double x = (static_cast<double>(ix) + shift) * a_lat + jit(rng);
                    double y = (static_cast<double>(iy) + shift) * a_lat + jit(rng);
                    double z = (static_cast<double>(iz) + shift) * a_lat + jit(rng);
                    x -= L * std::floor(x * invL);
                    y -= L * std::floor(y * invL);
                    z -= L * std::floor(z * invL);
                    sys.x[idx] = x;
                    sys.y[idx] = y;
                    sys.z[idx] = z;
                    sys.q[idx] = 1.0;
                    sys.m[idx] = li_mass_u;
                    sys.vx[idx] = sigma_v0 * g01(rng);
                    sys.vy[idx] = sigma_v0 * g01(rng);
                    sys.vz[idx] = sigma_v0 * g01(rng);
                    ++idx;
                }
            }
        }
    }

    // Unwrapped coordinates for exact Einstein MSD(t)
    std::vector<double> ux = sys.x;
    std::vector<double> uy = sys.y;
    std::vector<double> uz = sys.z;

    const double inv_m_acc = K_ACC_A2_FS2_PER_EV_U / li_mass_u;
    const double c1 = std::exp(-gamma_inv_fs * dt_fs);
    const double c2 = std::sqrt(std::max(0.0, 1.0 - c1 * c1)) * sigma_v0;

    // Scalar-fast pair + periodic 3D lattice force evaluator (no nested OpenMP overhead inside parallel T loop)
    std::vector<double> fx(N, 0.0), fy(N, 0.0), fz(N, 0.0);
    const oracle::CutoffConstants cc = oracle::precompute_cutoff(fp);
    const double sig2 = fp.lj_sigma * fp.lj_sigma;
    const double eps24 = 24.0 * fp.lj_epsilon;

    auto compute_total_forces = [&]() {
        for (std::size_t i = 0; i < N; ++i) {
            fx[i] = -f_lat_amp * std::sin(two_pi_over_a * sys.x[i]);
            fy[i] = -f_lat_amp * std::sin(two_pi_over_a * sys.y[i]);
            fz[i] = -f_lat_amp * std::sin(two_pi_over_a * sys.z[i]);
        }
        for (std::size_t i = 0; i < N; ++i) {
            const double xi = sys.x[i], yi = sys.y[i], zi = sys.z[i];
            for (std::size_t j = i + 1; j < N; ++j) {
                const double dx = oracle::minimum_image(xi - sys.x[j], L, invL);
                const double dy = oracle::minimum_image(yi - sys.y[j], L, invL);
                const double dz = oracle::minimum_image(zi - sys.z[j], L, invL);
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < cc.rc2 && r2 > 1e-12) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double inv_r2 = inv_r * inv_r;
                    const double sr2 = sig2 * inv_r2;
                    const double sr6 = sr2 * sr2 * sr2;
                    const double sr12 = sr6 * sr6;
                    const double f_lj = eps24 * inv_r * (2.0 * sr12 - sr6) + cc.du_lj_rc;

                    const double exp_kr = std::exp(-fp.kappa * r);
                    const double du_y0 = -exp_kr * inv_r2 * (1.0 + fp.kappa * r);
                    const double f_y = cc.coul_pref * (-du_y0 + cc.du_y0_rc);

                    const double f_over_r = (f_lj + f_y) * inv_r;
                    const double fx_ij = f_over_r * dx;
                    const double fy_ij = f_over_r * dy;
                    const double fz_ij = f_over_r * dz;
                    fx[i] += fx_ij;
                    fy[i] += fy_ij;
                    fz[i] += fz_ij;
                    fx[j] -= fx_ij;
                    fy[j] -= fy_ij;
                    fz[j] -= fz_ij;
                }
            }
        }
    };

    compute_total_forces();

    auto baoab_step = [&]() {
        // B: half-kick
        for (std::size_t i = 0; i < N; ++i) {
            sys.vx[i] += 0.5 * dt_fs * fx[i] * inv_m_acc;
            sys.vy[i] += 0.5 * dt_fs * fy[i] * inv_m_acc;
            sys.vz[i] += 0.5 * dt_fs * fz[i] * inv_m_acc;
        }
        // A: half-drift
        for (std::size_t i = 0; i < N; ++i) {
            const double dx = 0.5 * dt_fs * sys.vx[i];
            const double dy = 0.5 * dt_fs * sys.vy[i];
            const double dz = 0.5 * dt_fs * sys.vz[i];
            ux[i] += dx;
            uy[i] += dy;
            uz[i] += dz;
            sys.x[i] += dx;
            sys.y[i] += dy;
            sys.z[i] += dz;
        }
        // O: exact Ornstein-Uhlenbeck thermostat
        for (std::size_t i = 0; i < N; ++i) {
            sys.vx[i] = c1 * sys.vx[i] + c2 * g01(rng);
            sys.vy[i] = c1 * sys.vy[i] + c2 * g01(rng);
            sys.vz[i] = c1 * sys.vz[i] + c2 * g01(rng);
        }
        // A: half-drift + PBC wrap
        for (std::size_t i = 0; i < N; ++i) {
            const double dx = 0.5 * dt_fs * sys.vx[i];
            const double dy = 0.5 * dt_fs * sys.vy[i];
            const double dz = 0.5 * dt_fs * sys.vz[i];
            ux[i] += dx;
            uy[i] += dy;
            uz[i] += dz;
            sys.x[i] += dx;
            sys.y[i] += dy;
            sys.z[i] += dz;
            sys.x[i] -= L * std::floor(sys.x[i] * invL);
            sys.y[i] -= L * std::floor(sys.y[i] * invL);
            sys.z[i] -= L * std::floor(sys.z[i] * invL);
        }
        // Forces
        compute_total_forces();
        // B: half-kick
        for (std::size_t i = 0; i < N; ++i) {
            sys.vx[i] += 0.5 * dt_fs * fx[i] * inv_m_acc;
            sys.vy[i] += 0.5 * dt_fs * fy[i] * inv_m_acc;
            sys.vz[i] += 0.5 * dt_fs * fz[i] * inv_m_acc;
        }
    };

    // Equilibration phase
    for (int s = 0; s < eq_steps; ++s) {
        baoab_step();
    }

    // Production phase: measure canonical temperature & unwrapped MSD(t)
    const std::vector<double> u0x = ux;
    const std::vector<double> u0y = uy;
    const std::vector<double> u0z = uz;

    double sum_T = 0.0;
    double sum_T2 = 0.0;
    const int sample_stride = std::max(1, prod_steps / 40);
    out.msd_time_ps.push_back(0.0);
    out.msd_A2.push_back(0.0);

    for (int s = 1; s <= prod_steps; ++s) {
        baoab_step();
        const double ke = oracle::compute_kinetic_energy(sys);
        const double T_inst = (2.0 * ke) / (3.0 * static_cast<double>(N) * K_BOLTZMANN_EV_K);
        sum_T += T_inst;
        sum_T2 += T_inst * T_inst;

        if (s % sample_stride == 0) {
            double msd = 0.0;
            for (std::size_t i = 0; i < N; ++i) {
                const double dx = ux[i] - u0x[i];
                const double dy = uy[i] - u0y[i];
                const double dz = uz[i] - u0z[i];
                msd += dx * dx + dy * dy + dz * dz;
            }
            msd /= static_cast<double>(N);
            out.msd_time_ps.push_back(static_cast<double>(s) * dt_fs * 1e-3);
            out.msd_A2.push_back(msd);
        }
    }

    out.T_avg_K = sum_T / static_cast<double>(prod_steps);
    const double var_T = std::max(0.0, (sum_T2 / static_cast<double>(prod_steps)) - out.T_avg_K * out.T_avg_K);
    out.T_std_K = std::sqrt(var_T);
    out.temp_rel_err = std::abs(out.T_avg_K - T_target_K) / T_target_K;

    // Linear OLS fit on diffusive regime (last 70% of production window) -> Einstein D = slope / 6
    const std::size_t m = out.msd_time_ps.size();
    const std::size_t start_k = std::max<std::size_t>(1, (m * 3) / 10);
    double mean_t = 0.0, mean_msd = 0.0;
    const std::size_t count = m - start_k;
    for (std::size_t k = start_k; k < m; ++k) {
        mean_t += out.msd_time_ps[k];
        mean_msd += out.msd_A2[k];
    }
    mean_t /= static_cast<double>(count);
    mean_msd /= static_cast<double>(count);

    double stt = 0.0, stm = 0.0;
    for (std::size_t k = start_k; k < m; ++k) {
        const double dt_k = out.msd_time_ps[k] - mean_t;
        const double dm_k = out.msd_A2[k] - mean_msd;
        stt += dt_k * dt_k;
        stm += dt_k * dm_k;
    }
    const double slope_A2_per_ps = std::max(1e-9, stm / std::max(1e-18, stt));
    // 1 A^2/ps = 1e-16 cm^2 / 1e-12 s = 1e-4 cm^2/s
    out.D_cm2_s = (slope_A2_per_ps / 6.0) * 1e-4;
    const double n_Li = static_cast<double>(N) / (L * L * L);
    out.sigma_mS_cm = oracle::compute_nernst_einstein_mS_cm(out.D_cm2_s, n_Li, T_target_K);
    return out;
}

inline ArrheniusResult run_arrhenius_sweep(int eq_steps = 400, int prod_steps = 2400) {
    const std::vector<double> temps = {300.0, 450.0, 600.0};
    ArrheniusResult res{};
    res.runs.resize(temps.size());

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t i = 0; i < temps.size(); ++i) {
        res.runs[i] = run_nvt_langevin_diffusion(temps[i], eq_steps, prod_steps, 4242 + i * 997);
    }

    // Exact OLS Arrhenius regression: ln(D) = ln(D0) - Ea / (k_B * T)
    const std::size_t n = res.runs.size();
    std::vector<double> xs(n), ys(n);
    std::vector<NVTPoint> pts(n);
    double mx = 0.0, my = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        xs[i] = 1.0 / (K_BOLTZMANN_EV_K * res.runs[i].T_target_K);
        ys[i] = std::log(res.runs[i].D_cm2_s);
        mx += xs[i];
        my += ys[i];
        pts[i] = {res.runs[i].T_target_K, res.runs[i].T_avg_K, res.runs[i].D_cm2_s};
    }
    mx /= static_cast<double>(n);
    my /= static_cast<double>(n);

    double sxx = 0.0, sxy = 0.0, syy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double dx = xs[i] - mx;
        const double dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    const double slope = sxy / std::max(1e-18, sxx);
    const double intercept = my - slope * mx;
    res.Ea_eV = -slope;
    res.D0_cm2_s = std::exp(intercept);
    double ss_res = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double err = ys[i] - (intercept + slope * xs[i]);
        ss_res += err * err;
    }
    res.r2 = 1.0 - ss_res / std::max(1e-18, syy);
    res.n_Li_per_A3 = 128.0 / (15.20 * 15.20 * 15.20);

    res.report = oracle_v2::verify_nvt_arrhenius(pts, res.Ea_eV, res.D0_cm2_s);
    res.max_temp_rel_err = res.report.max_temp_rel_err;
    res.oracle_verified = res.report.passed;
    return res;
}

} // namespace northstar::mat::v5
