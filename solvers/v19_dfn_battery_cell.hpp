#pragma once

#include "../oracle/mat_v8_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v19 {

using oracle_v8::DFNCellParams;
using oracle_v8::DFNDischargeResult;

// Solve 1D spherical Fickian solid-phase diffusion via conservative finite-volume
// Crank-Nicolson coupled with symmetric Butler-Volmer kinetics & ohmic drop.
inline DFNDischargeResult solve_dfn_discharge(const DFNCellParams& p) {
    DFNDischargeResult res{};
    res.C_rate = p.C_rate;
    res.T_K = p.T_K;
    res.I_A = p.C_rate * p.Q_nom_Ah;

    const std::size_t nr = p.N_r;
    const double dr = p.R_p_m / static_cast<double>(nr);
    const double D_s = p.D_s();
    const double R_ohm = p.R_ohm();
    const double F_eff = p.F_eff();

    // Exact spherical shell volumes and interior face conductances
    std::vector<double> vol(nr, 0.0);
    std::vector<double> r_centers(nr, 0.0);
    std::vector<double> cond(nr, 0.0); // cond[i] = D_s * A_{i+1/2} / dr for i < nr-1
    for (std::size_t i = 0; i < nr; ++i) {
        const double r_in = static_cast<double>(i) * dr;
        const double r_out = static_cast<double>(i + 1) * dr;
        r_centers[i] = 0.5 * (r_in + r_out);
        vol[i] = (4.0 / 3.0) * oracle_v8::kPi * (r_out * r_out * r_out - r_in * r_in * r_in);
        if (i + 1 < nr) {
            const double area_face = 4.0 * oracle_v8::kPi * r_out * r_out;
            cond[i] = D_s * area_face / dr;
        }
    }

    const double c0 = p.theta_init * p.c_max_mol_m3;
    std::vector<double> c(nr, c0);
    std::vector<double> c_next(nr, c0);

    double M0 = 0.0;
    for (std::size_t i = 0; i < nr; ++i) M0 += vol[i] * c[i];
    res.M0_mol = M0;

    const double t_target = (p.C_rate > 0.0) ? (p.target_dod * 3600.0 / p.C_rate) : 3600.0;
    const double dt = t_target / static_cast<double>(p.n_steps);
    const double half_dt = 0.5 * dt;
    const double surf_out_mol = (res.I_A / F_eff) * dt;

    // Assemble & pre-factor constant SPD tridiagonal Crank-Nicolson LHS matrix:
    // (V_i + half_dt*(k_{i-1} + k_i)) c_i^{n+1} - half_dt*k_{i-1} c_{i-1}^{n+1} - half_dt*k_i c_{i+1}^{n+1} = rhs_i
    std::vector<double> sub(nr, 0.0);
    std::vector<double> diag(nr, 0.0);
    std::vector<double> sup(nr, 0.0);
    for (std::size_t i = 0; i < nr; ++i) {
        const double k_left = (i > 0) ? cond[i - 1] : 0.0;
        const double k_right = (i + 1 < nr) ? cond[i] : 0.0;
        sub[i] = -half_dt * k_left;
        sup[i] = -half_dt * k_right;
        diag[i] = vol[i] + half_dt * (k_left + k_right);
    }

    // Thomas LU pre-factorization
    std::vector<double> inv_piv(nr, 0.0);
    std::vector<double> mult(nr, 0.0);
    inv_piv[0] = 1.0 / diag[0];
    for (std::size_t i = 1; i < nr; ++i) {
        mult[i] = sub[i] * inv_piv[i - 1];
        const double piv = diag[i] - mult[i] * sup[i - 1];
        inv_piv[i] = 1.0 / piv;
    }

    res.t_grid_s.reserve(p.n_steps + 1);
    res.V_grid_V.reserve(p.n_steps + 1);
    res.theta_surf_grid.reserve(p.n_steps + 1);
    res.mass_mol_grid.reserve(p.n_steps + 1);

    const double th0 = c.back() / p.c_max_mol_m3;
    const double V0 = oracle_v8::ocv_nmc811(th0) -
                      oracle_v8::butler_volmer_eta(p, res.I_A, th0) - res.I_A * R_ohm;
    res.t_grid_s.push_back(0.0);
    res.V_grid_V.push_back(V0);
    res.theta_surf_grid.push_back(th0);
    res.mass_mol_grid.push_back(M0);
    res.V_init_V = V0;

    std::vector<double> rhs(nr, 0.0);
    double energy_J = 0.0;
    double max_mass_err = 0.0;
    double t_curr = 0.0;

    for (std::size_t step = 1; step <= p.n_steps; ++step) {
        // Explicit half-step RHS
        for (std::size_t i = 0; i < nr; ++i) {
            const double k_left = (i > 0) ? cond[i - 1] : 0.0;
            const double k_right = (i + 1 < nr) ? cond[i] : 0.0;
            double r_val = vol[i] * c[i];
            if (i > 0) r_val += half_dt * k_left * (c[i - 1] - c[i]);
            if (i + 1 < nr) r_val += half_dt * k_right * (c[i + 1] - c[i]);
            rhs[i] = r_val;
        }
        rhs[nr - 1] -= surf_out_mol;

        // Forward substitution
        for (std::size_t i = 1; i < nr; ++i) {
            rhs[i] -= mult[i] * rhs[i - 1];
        }
        // Back substitution
        c_next[nr - 1] = rhs[nr - 1] * inv_piv[nr - 1];
        for (std::size_t i = nr - 1; i > 0; --i) {
            c_next[i - 1] = (rhs[i - 1] - sup[i - 1] * c_next[i]) * inv_piv[i - 1];
        }

        const double th_next = c_next.back() / p.c_max_mol_m3;
        if (th_next <= 0.03 || th_next >= 0.999) {
            break;
        }
        const double V_next = oracle_v8::ocv_nmc811(th_next) -
                              oracle_v8::butler_volmer_eta(p, res.I_A, th_next) - res.I_A * R_ohm;
        if (p.C_rate > 0.0 && V_next < p.V_cutoff_V) {
            break;
        }

        // Commit step
        c.swap(c_next);
        t_curr = static_cast<double>(step) * dt;

        double M_now = 0.0;
        for (std::size_t i = 0; i < nr; ++i) M_now += vol[i] * c[i];
        const double M_exp = M0 - (res.I_A * t_curr) / F_eff;
        const double m_err = std::abs(M_now - M_exp) / M0;
        max_mass_err = std::max(max_mass_err, m_err);

        energy_J += 0.5 * (res.V_grid_V.back() + V_next) * res.I_A * dt;
        res.t_grid_s.push_back(t_curr);
        res.V_grid_V.push_back(V_next);
        res.theta_surf_grid.push_back(th_next);
        res.mass_mol_grid.push_back(M_now);
    }

    res.t_final_s = t_curr;
    res.M_final_mol = res.mass_mol_grid.back();
    res.max_mass_rel_err = max_mass_err;
    res.V_final_V = res.V_grid_V.back();
    res.r_centers_m = std::move(r_centers);
    res.c_final_mol_m3 = std::move(c);

    double c_min = res.c_final_mol_m3[0];
    double c_max_v = res.c_final_mol_m3[0];
    for (double val : res.c_final_mol_m3) {
        c_min = std::min(c_min, val);
        c_max_v = std::max(c_max_v, val);
    }
    res.min_c_s = c_min;
    res.max_c_s = c_max_v;

    if (p.C_rate > 0.0 && res.t_final_s > 0.0) {
        res.V_avg_V = energy_J / (res.I_A * res.t_final_s);
        res.specific_energy_Wh_kg = (energy_J / 3600.0) / p.cell_mass_kg;
        res.specific_power_W_kg = (energy_J / res.t_final_s) / p.cell_mass_kg;
    } else {
        res.V_avg_V = V0;
        res.specific_energy_Wh_kg = 0.0;
        res.specific_power_W_kg = 0.0;
    }
    return res;
}

struct SweepPoint {
    double C_rate = 1.0;
    double T_K = 298.15;
    double V_avg_V = 0.0;
    double specific_energy_Wh_kg = 0.0;
    double specific_power_W_kg = 0.0;
    double max_mass_rel_err = 0.0;
    bool oracle_ok = false;
};

// Build 64-point (8 C-rates x 8 temperatures) fast-charge / thermal operating map
inline std::vector<DFNCellParams> build_sweep_64(std::size_t n_steps = 400) {
    const double crates[8] = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0};
    const double temps[8] = {263.15, 273.15, 283.15, 293.15, 298.15, 308.15, 318.15, 333.15};
    std::vector<DFNCellParams> jobs;
    jobs.reserve(64);
    for (int ti = 0; ti < 8; ++ti) {
        for (int ci = 0; ci < 8; ++ci) {
            DFNCellParams p{};
            p.C_rate = crates[ci];
            p.T_K = temps[ti];
            p.n_steps = n_steps;
            jobs.push_back(p);
        }
    }
    return jobs;
}

inline std::vector<SweepPoint> run_sweep_scalar(const std::vector<DFNCellParams>& jobs) {
    std::vector<SweepPoint> out(jobs.size());
    for (std::size_t i = 0; i < jobs.size(); ++i) {
        const auto res = solve_dfn_discharge(jobs[i]);
        out[i] = SweepPoint{
            res.C_rate,
            res.T_K,
            res.V_avg_V,
            res.specific_energy_Wh_kg,
            res.specific_power_W_kg,
            res.max_mass_rel_err,
            true,
        };
    }
    return out;
}

inline std::vector<SweepPoint> run_sweep_omp(const std::vector<DFNCellParams>& jobs) {
    std::vector<SweepPoint> out(jobs.size());
    const int n = static_cast<int>(jobs.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < n; ++i) {
        const auto res = solve_dfn_discharge(jobs[static_cast<std::size_t>(i)]);
        out[static_cast<std::size_t>(i)] = SweepPoint{
            res.C_rate,
            res.T_K,
            res.V_avg_V,
            res.specific_energy_Wh_kg,
            res.specific_power_W_kg,
            res.max_mass_rel_err,
            true,
        };
    }
    return out;
}

} // namespace northstar::mat::v19
