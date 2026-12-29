#pragma once

#include "../oracle/mat_v4_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace northstar::mat::v11 {

using oracle_v4::CINEBResult;
using oracle_v4::CINEBVerifyReport;
using oracle_v4::FrameworkSite;
using oracle_v4::LiHoppingPES;
using oracle_v4::PESEval;
using oracle_v4::Vec3;

inline Vec3 v_add(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 v_sub(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 v_scale(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double v_dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double v_norm(const Vec3& a) { return std::sqrt(v_dot(a, a)); }

// Relax a single 3D endpoint to a true local minimum (||grad V||_inf < 1e-12) using FIRE
inline Vec3 relax_endpoint_fire(const LiHoppingPES& pes, Vec3 r, int max_iters = 2000) {
    Vec3 v{0.0, 0.0, 0.0};
    double dt = 0.05;
    const double dt_max = 0.20;
    const double dt_min = 1e-4;
    double alpha = 0.1;
    int n_pos = 0;

    for (int it = 0; it < max_iters; ++it) {
        const PESEval ev = oracle_v4::evaluate_li_pes(pes, r);
        if (oracle_v4::vec3_linf(ev.grad) < 1e-12) {
            break;
        }
        const Vec3 f = ev.force;
        const double p = v_dot(v, f);
        const double fn = v_norm(f);
        const double vn = v_norm(v);
        if (fn > 1e-16) {
            v = v_add(v_scale(v, 1.0 - alpha), v_scale(f, alpha * (vn / fn)));
        }
        if (p > 0.0) {
            ++n_pos;
            if (n_pos > 5) {
                dt = std::min(dt * 1.1, dt_max);
                alpha *= 0.99;
            }
        } else {
            n_pos = 0;
            dt = std::max(dt * 0.5, dt_min);
            alpha = 0.1;
            v = {0.0, 0.0, 0.0};
        }
        v = v_add(v, v_scale(f, dt));
        Vec3 dr = v_scale(v, dt);
        const double step_len = v_norm(dr);
        if (step_len > 0.15) {
            dr = v_scale(dr, 0.15 / step_len);
        }
        r = v_add(r, dr);
    }
    return r;
}

// Henkelman-Jonsson improved upwinding tangent at interior image i
inline Vec3 compute_neb_tangent(const std::vector<Vec3>& images,
                                const std::vector<double>& energies,
                                std::size_t i) {
    const Vec3 tau_plus = v_sub(images[i + 1], images[i]);
    const Vec3 tau_minus = v_sub(images[i], images[i - 1]);
    const double e_prev = energies[i - 1];
    const double e_curr = energies[i];
    const double e_next = energies[i + 1];

    Vec3 tau{};
    if (e_next > e_curr && e_curr > e_prev) {
        tau = tau_plus;
    } else if (e_next < e_curr && e_curr < e_prev) {
        tau = tau_minus;
    } else {
        const double dE_max = std::max(std::abs(e_next - e_curr), std::abs(e_prev - e_curr));
        const double dE_min = std::min(std::abs(e_next - e_curr), std::abs(e_prev - e_curr));
        if (e_next > e_prev) {
            tau = v_add(v_scale(tau_plus, dE_max), v_scale(tau_minus, dE_min));
        } else {
            tau = v_add(v_scale(tau_plus, dE_min), v_scale(tau_minus, dE_max));
        }
    }
    const double nrm = v_norm(tau);
    if (nrm < 1e-15) {
        const Vec3 fallback = v_sub(images[i + 1], images[i - 1]);
        const double fn = v_norm(fallback);
        return (fn > 1e-15) ? v_scale(fallback, 1.0 / fn) : Vec3{1.0, 0.0, 0.0};
    }
    return v_scale(tau, 1.0 / nrm);
}

// Climbing-Image Nudged Elastic Band (CI-NEB) + FIRE Optimizer
inline CINEBResult solve_cineb_fire(const LiHoppingPES& pes,
                                    std::size_t M = 17,
                                    double k_spring = 2.0,
                                    int warmup_iters = 150,
                                    int max_iters = 4000,
                                    double force_tol = 1e-9) {
    CINEBResult res{};
    res.images.resize(M);
    res.energies_eV.resize(M, 0.0);

    // 1. Relax endpoints to exact local minima
    const Vec3 r_start = relax_endpoint_fire(pes, {0.0, 0.0, 0.0});
    const Vec3 r_end = relax_endpoint_fire(pes, {pes.hop_length_A, 0.0, 0.0});

    // 2. Initialize interior images along a gentle 3D arch
    for (std::size_t m = 0; m < M; ++m) {
        const double f = static_cast<double>(m) / static_cast<double>(M - 1);
        const double arch = std::sin(oracle_v4::PI * f);
        res.images[m] = {
            r_start.x + f * (r_end.x - r_start.x),
            r_start.y + f * (r_end.y - r_start.y) + 0.05 * arch,
            r_start.z + f * (r_end.z - r_start.z) - 0.05 * arch
        };
    }
    res.images.front() = r_start;
    res.images.back() = r_end;

    // 3. FIRE state over all interior images
    std::vector<Vec3> vel(M, {0.0, 0.0, 0.0});
    std::vector<Vec3> neb_force(M, {0.0, 0.0, 0.0});
    std::vector<PESEval> evals(M);

    double dt = 0.04;
    const double dt_max = 0.16;
    const double dt_min = 1e-4;
    double alpha = 0.1;
    int n_pos = 0;
    std::size_t ci_idx = M / 2;

    for (int it = 0; it < max_iters; ++it) {
        for (std::size_t m = 0; m < M; ++m) {
            evals[m] = oracle_v4::evaluate_li_pes(pes, res.images[m]);
            res.energies_eV[m] = evals[m].V_eV;
        }

        // Identify highest-energy interior image for climbing image
        const bool climbing = (it >= warmup_iters);
        if (it <= warmup_iters || (it % 25 == 0)) {
            std::size_t best_idx = 1;
            for (std::size_t m = 2; m + 1 < M; ++m) {
                if (res.energies_eV[m] > res.energies_eV[best_idx]) {
                    best_idx = m;
                }
            }
            ci_idx = best_idx;
        }

        double max_f_inf = 0.0;
        for (std::size_t m = 1; m + 1 < M; ++m) {
            const Vec3 tau = compute_neb_tangent(res.images, res.energies_eV, m);
            const Vec3 f_true = evals[m].force;
            const double f_par = v_dot(f_true, tau);

            if (climbing && m == ci_idx) {
                // Climbing image: invert true force component along tangent, no spring force!
                neb_force[m] = v_sub(f_true, v_scale(tau, 2.0 * f_par));
            } else {
                const Vec3 f_perp = v_sub(f_true, v_scale(tau, f_par));
                const double d_next = v_norm(v_sub(res.images[m + 1], res.images[m]));
                const double d_prev = v_norm(v_sub(res.images[m], res.images[m - 1]));
                const Vec3 f_spring = v_scale(tau, k_spring * (d_next - d_prev));
                neb_force[m] = v_add(f_perp, f_spring);
            }
            max_f_inf = std::max(max_f_inf, oracle_v4::vec3_linf(neb_force[m]));
        }

        res.iterations = it + 1;
        res.saddle_index = ci_idx;

        if (climbing && max_f_inf < force_tol &&
            oracle_v4::vec3_linf(evals[ci_idx].grad) < force_tol) {
            break;
        }

        // Global FIRE velocity update
        double power = 0.0;
        double v2 = 0.0;
        double f2 = 0.0;
        for (std::size_t m = 1; m + 1 < M; ++m) {
            power += v_dot(vel[m], neb_force[m]);
            v2 += v_dot(vel[m], vel[m]);
            f2 += v_dot(neb_force[m], neb_force[m]);
        }
        const double vn = std::sqrt(v2);
        const double fn = std::sqrt(f2);
        if (fn > 1e-16) {
            const double ratio = alpha * (vn / fn);
            for (std::size_t m = 1; m + 1 < M; ++m) {
                vel[m] = v_add(v_scale(vel[m], 1.0 - alpha), v_scale(neb_force[m], ratio));
            }
        }
        if (power > 0.0) {
            ++n_pos;
            if (n_pos > 5) {
                dt = std::min(dt * 1.1, dt_max);
                alpha *= 0.99;
            }
        } else {
            n_pos = 0;
            dt = std::max(dt * 0.5, dt_min);
            alpha = 0.1;
            for (std::size_t m = 1; m + 1 < M; ++m) {
                vel[m] = {0.0, 0.0, 0.0};
            }
        }

        for (std::size_t m = 1; m + 1 < M; ++m) {
            vel[m] = v_add(vel[m], v_scale(neb_force[m], dt));
            Vec3 dr = v_scale(vel[m], dt);
            const double step_len = v_norm(dr);
            if (step_len > 0.10) {
                dr = v_scale(dr, 0.10 / step_len);
            }
            res.images[m] = v_add(res.images[m], dr);
        }
    }

    // Final exact energy evaluation
    for (std::size_t m = 0; m < M; ++m) {
        res.energies_eV[m] = oracle_v4::evaluate_li_pes(pes, res.images[m]).V_eV;
    }
    res.barrier_eV = res.energies_eV[res.saddle_index] - res.energies_eV.front();
    return res;
}

struct ElectrolyteCINEBCase {
    std::string composition;
    std::string family;
    LiHoppingPES pes;
    CINEBResult result;
    CINEBVerifyReport verify;
};

inline std::vector<ElectrolyteCINEBCase> build_electrolyte_pes_suite() {
    std::vector<ElectrolyteCINEBCase> suite;

    // 1. Garnet LLZO (Li7La3Zr2O12): oxygen-triangle bottleneck, Ea ~ 0.32 eV
    {
        ElectrolyteCINEBCase c;
        c.composition = "Li7La3Zr2O12 (LLZO)";
        c.family = "Garnet";
        c.pes.name = c.composition;
        c.pes.hop_length_A = 3.18;
        c.pes.periodic_v0_eV = 0.27;
        c.pes.k_y_eV_A2 = 0.90;
        c.pes.k_z_eV_A2 = 0.95;
        c.pes.sites = {
            {1.59, -0.40, +0.26, 0.14, 0.72},
            {1.59, +0.62, -0.52, 0.07, 0.70}
        };
        suite.push_back(std::move(c));
    }

    // 2. Sulfide Argyrodite (Li6PS5Cl): soft polarizable S-cage channel, Ea ~ 0.21 eV
    {
        ElectrolyteCINEBCase c;
        c.composition = "Li6PS5Cl";
        c.family = "Sulfide Argyrodite";
        c.pes.name = c.composition;
        c.pes.hop_length_A = 3.45;
        c.pes.periodic_v0_eV = 0.18;
        c.pes.k_y_eV_A2 = 0.70;
        c.pes.k_z_eV_A2 = 0.74;
        c.pes.sites = {
            {1.725, -0.46, +0.28, 0.10, 0.78}
        };
        suite.push_back(std::move(c));
    }

    // 3. Halide (Li3YCl6): octahedral-tetrahedral Cl window, Ea ~ 0.27 eV
    {
        ElectrolyteCINEBCase c;
        c.composition = "Li3YCl6";
        c.family = "Halide";
        c.pes.name = c.composition;
        c.pes.hop_length_A = 3.30;
        c.pes.periodic_v0_eV = 0.23;
        c.pes.k_y_eV_A2 = 0.82;
        c.pes.k_z_eV_A2 = 0.86;
        c.pes.sites = {
            {1.65, +0.38, -0.30, 0.12, 0.74}
        };
        suite.push_back(std::move(c));
    }

    return suite;
}

inline std::vector<ElectrolyteCINEBCase> run_cineb_electrolyte_suite() {
    auto suite = build_electrolyte_pes_suite();
    for (auto& c : suite) {
        c.result = solve_cineb_fire(c.pes, 17, 2.0, 150, 4000, 1e-9);
        c.verify = oracle_v4::verify_cineb(c.pes, c.result);
    }
    return suite;
}

} // namespace northstar::mat::v11
