#pragma once

#include "../oracle/md_oracle.hpp"
#include "v0_scalar_allpairs.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace northstar::mat::v1 {

using oracle::AtomSystem;
using oracle::CutoffConstants;
using oracle::ForceParams;
using oracle::ForceResult;
using oracle::K_ACC_A2_FS2_PER_EV_U;

inline ForceResult compute_forces(const AtomSystem& sys, const ForceParams& p) {
    const std::size_t N = sys.N;
    const int nc = static_cast<int>(std::floor(p.box_L / p.rc));
    if (nc < 3) {
        return v0::compute_forces(sys, p);
    }

    ForceResult out;
    out.fx.assign(N, 0.0);
    out.fy.assign(N, 0.0);
    out.fz.assign(N, 0.0);

    const CutoffConstants c = oracle::precompute_cutoff(p);
    const double L = p.box_L;
    const double invL = 1.0 / L;
    const double inv_cell = static_cast<double>(nc) * invL;
    const double sig2 = p.lj_sigma * p.lj_sigma;
    const double eps4 = 4.0 * p.lj_epsilon;
    const double eps24 = 24.0 * p.lj_epsilon;

    const int ncells = nc * nc * nc;
    std::vector<int> head(static_cast<std::size_t>(ncells), -1);
    std::vector<int> next(N, -1);

    for (std::size_t i = 0; i < N; ++i) {
        double wx = sys.x[i] - L * std::floor(sys.x[i] * invL);
        double wy = sys.y[i] - L * std::floor(sys.y[i] * invL);
        double wz = sys.z[i] - L * std::floor(sys.z[i] * invL);
        int cx = static_cast<int>(wx * inv_cell);
        int cy = static_cast<int>(wy * inv_cell);
        int cz = static_cast<int>(wz * inv_cell);
        if (cx >= nc) cx = nc - 1;
        if (cy >= nc) cy = nc - 1;
        if (cz >= nc) cz = nc - 1;
        if (cx < 0) cx = 0;
        if (cy < 0) cy = 0;
        if (cz < 0) cz = 0;
        const int cid = (cz * nc + cy) * nc + cx;
        next[i] = head[static_cast<std::size_t>(cid)];
        head[static_cast<std::size_t>(cid)] = static_cast<int>(i);
    }

    // 13 forward half-shell neighbor offsets (each inter-cell pair visited exactly once)
    static constexpr int OFFSETS[13][3] = {
        {1, 0, 0},  {1, 1, 0},  {0, 1, 0},  {-1, 1, 0},
        {0, 0, 1},  {1, 0, 1},  {1, 1, 1},  {0, 1, 1},
        {-1, 1, 1}, {-1, 0, 1}, {-1, -1, 1}, {0, -1, 1}, {1, -1, 1}
    };

    double total_u = 0.0;

    auto eval_pair = [&](std::size_t i, std::size_t j) {
        double dx = sys.x[i] - sys.x[j];
        double dy = sys.y[i] - sys.y[j];
        double dz = sys.z[i] - sys.z[j];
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

            const double qq = c.coul_pref * sys.q[i] * sys.q[j];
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

            out.fx[i] += fx_ij;
            out.fy[i] += fy_ij;
            out.fz[i] += fz_ij;

            out.fx[j] -= fx_ij;
            out.fy[j] -= fy_ij;
            out.fz[j] -= fz_ij;
        }
    };

    for (int cz = 0; cz < nc; ++cz) {
        for (int cy = 0; cy < nc; ++cy) {
            for (int cx = 0; cx < nc; ++cx) {
                const int cid = (cz * nc + cy) * nc + cx;
                // Intra-cell pairs
                for (int i = head[static_cast<std::size_t>(cid)]; i != -1; i = next[static_cast<std::size_t>(i)]) {
                    for (int j = next[static_cast<std::size_t>(i)]; j != -1; j = next[static_cast<std::size_t>(j)]) {
                        eval_pair(static_cast<std::size_t>(i), static_cast<std::size_t>(j));
                    }
                }
                // 13 forward half-shell neighbor cells
                for (int d = 0; d < 13; ++d) {
                    int nx = cx + OFFSETS[d][0];
                    int ny = cy + OFFSETS[d][1];
                    int nz = cz + OFFSETS[d][2];
                    if (nx < 0) nx += nc;
                    else if (nx >= nc) nx -= nc;
                    if (ny < 0) ny += nc;
                    else if (ny >= nc) ny -= nc;
                    if (nz < 0) nz += nc;
                    else if (nz >= nc) nz -= nc;
                    const int ncid = (nz * nc + ny) * nc + nx;
                    for (int i = head[static_cast<std::size_t>(cid)]; i != -1; i = next[static_cast<std::size_t>(i)]) {
                        for (int j = head[static_cast<std::size_t>(ncid)]; j != -1; j = next[static_cast<std::size_t>(j)]) {
                            eval_pair(static_cast<std::size_t>(i), static_cast<std::size_t>(j));
                        }
                    }
                }
            }
        }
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

} // namespace northstar::mat::v1
