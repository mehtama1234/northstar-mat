#pragma once

#include "../oracle/md_oracle.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace northstar::mat::v0 {

using oracle::AtomSystem;
using oracle::CutoffConstants;
using oracle::ForceParams;
using oracle::ForceResult;
using oracle::K_ACC_A2_FS2_PER_EV_U;

inline ForceResult compute_forces(const AtomSystem& sys, const ForceParams& p) {
    ForceResult out;
    const std::size_t N = sys.N;
    out.fx.assign(N, 0.0);
    out.fy.assign(N, 0.0);
    out.fz.assign(N, 0.0);

    const CutoffConstants c = oracle::precompute_cutoff(p);
    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double sig2 = p.lj_sigma * p.lj_sigma;
    const double eps4 = 4.0 * p.lj_epsilon;
    const double eps24 = 24.0 * p.lj_epsilon;

    double total_u = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        const double xi = sys.x[i];
        const double yi = sys.y[i];
        const double zi = sys.z[i];
        const double qi = sys.q[i];

        double fxi = 0.0, fyi = 0.0, fzi = 0.0;
        for (std::size_t j = i + 1; j < N; ++j) {
            double dx = xi - sys.x[j];
            double dy = yi - sys.y[j];
            double dz = zi - sys.z[j];
            dx -= L * std::round(dx * invL);
            dy -= L * std::round(dy * invL);
            dz -= L * std::round(dz * invL);

            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < c.rc2 && r2 > 0.0) {
                const double r = std::sqrt(r2);
                const double inv_r = 1.0 / r;
                const double inv_r2 = inv_r * inv_r;

                const double sr2 = sig2 * inv_r2;
                const double sr6 = sr2 * sr2 * sr2;
                const double sr12 = sr6 * sr6;
                const double u_lj = eps4 * (sr12 - sr6) - c.u_lj_rc - (r - c.rc) * c.du_lj_rc;
                const double f_lj = eps24 * inv_r * (2.0 * sr12 - sr6) + c.du_lj_rc;

                const double qq = c.coul_pref * qi * sys.q[j];
                double u_y = 0.0;
                double f_y = 0.0;
                if (qq != 0.0) {
                    const double exp_kr = std::exp(-p.kappa * r);
                    const double u_y0 = exp_kr * inv_r;
                    const double du_y0 = -exp_kr * inv_r2 * (1.0 + p.kappa * r);
                    u_y = qq * (u_y0 - c.u_y0_rc - (r - c.rc) * c.du_y0_rc);
                    f_y = qq * (-du_y0 + c.du_y0_rc);
                }

                total_u += (u_lj + u_y);

                const double f_over_r = (f_lj + f_y) * inv_r;
                const double fx_ij = f_over_r * dx;
                const double fy_ij = f_over_r * dy;
                const double fz_ij = f_over_r * dz;

                fxi += fx_ij;
                fyi += fy_ij;
                fzi += fz_ij;

                out.fx[j] -= fx_ij;
                out.fy[j] -= fy_ij;
                out.fz[j] -= fz_ij;
            }
        }
        out.fx[i] += fxi;
        out.fy[i] += fyi;
        out.fz[i] += fzi;
    }

    out.potential_energy = total_u;
    return out;
}

inline void run_nve(AtomSystem& sys, const ForceParams& p, double dt_fs, int steps) {
    ForceResult f = compute_forces(sys, p);
    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double half_dt = 0.5 * dt_fs;

    for (int s = 0; s < steps; ++s) {
        for (std::size_t i = 0; i < sys.N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += half_dt * f.fx[i] * inv_m;
            sys.vy[i] += half_dt * f.fy[i] * inv_m;
            sys.vz[i] += half_dt * f.fz[i] * inv_m;
            sys.x[i] += dt_fs * sys.vx[i];
            sys.y[i] += dt_fs * sys.vy[i];
            sys.z[i] += dt_fs * sys.vz[i];
            sys.x[i] -= L * std::floor(sys.x[i] * invL);
            sys.y[i] -= L * std::floor(sys.y[i] * invL);
            sys.z[i] -= L * std::floor(sys.z[i] * invL);
        }
        f = compute_forces(sys, p);
        for (std::size_t i = 0; i < sys.N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += half_dt * f.fx[i] * inv_m;
            sys.vy[i] += half_dt * f.fy[i] * inv_m;
            sys.vz[i] += half_dt * f.fz[i] * inv_m;
        }
    }
}

} // namespace northstar::mat::v0
