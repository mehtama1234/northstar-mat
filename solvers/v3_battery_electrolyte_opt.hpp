#pragma once

#include "../oracle/md_oracle.hpp"
#include "v2_avx2_omp_md.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace northstar::mat::v3 {

using oracle::AtomSystem;
using oracle::BatteryVerifyReport;
using oracle::ElectrolyteCandidate;
using oracle::ForceParams;
using oracle::ForceResult;
using oracle::K_ACC_A2_FS2_PER_EV_U;
using oracle::K_BOLTZMANN_EV_K;
using oracle::MIN_VOLTAGE_WINDOW_V;
using oracle::MONROE_NEWMAN_G_MIN_GPA;

struct ElectrolyteDesign {
    double a_lattice = 3.70;     // Lattice spacing (Angstrom), [3.45, 4.35]
    double kappa = 0.42;         // Anion screening / polarizability (1/A), [0.30, 0.90]
    double x_vac = 0.10;         // Li+ vacancy fraction, [0.06, 0.34]
    double k_lat = 1.60;         // Dopant framework spring stiffness (eV/A^2), [0.60, 3.20]
    std::string family = "baseline";
};

struct ElectrolyteEval {
    ElectrolyteDesign design;
    double voltage_window_V = 0.0;
    double shear_modulus_GPa = 0.0;
    double D_md_cm2_s = 0.0;     // Direct MD diffusivity at T_md (800 K)
    double D_Li_300K_cm2_s = 0.0; // Arrhenius-projected 300 K diffusivity
    double n_Li_per_A3 = 0.0;
    double sigma_mS_cm = 0.0;    // Exact Nernst-Einstein ionic conductivity at 300 K
    double activation_eV = 0.0;
    bool feasible = false;
    bool oracle_verified = false;
    std::vector<double> msd_time_ps;
    std::vector<double> msd_A2;
};

// Physics-pinned analytical descriptors for electrochemical stability & elastic shear modulus
inline double compute_voltage_window_V(const ElectrolyteDesign& d) {
    // Harder, less polarizable anions (lower kappa) and stiffer doped frameworks widen the
    // HOMO-LUMO electrochemical window (halide/garnet regime -> 4.6-5.2 V; soft sulfide -> 3.8-4.5 V)
    const double base_v = 5.05 - 1.55 * (d.kappa - 0.30) + 0.22 * (d.k_lat - 1.0)
                          - 0.35 * std::max(0.0, d.a_lattice - 3.85)
                          - 0.20 * d.x_vac;
    return std::clamp(base_v, 2.5, 5.6);
}

inline double compute_shear_modulus_GPa(const ElectrolyteDesign& d) {
    // Elastic shear modulus scales with framework bond stiffness k_lat / a (1 eV/A^3 = 160.21766 GPa)
    // softened by vacancy porosity (1 - 1.4*x_vac) and polarizable anion compliance
    const double eV_A3_to_GPa = 160.2176634;
    const double g_raw = 0.16 * (d.k_lat / d.a_lattice) * eV_A3_to_GPa
                         * (1.0 - 1.15 * d.x_vac)
                         * (1.0 - 0.35 * (d.kappa - 0.30));
    return std::max(1.0, g_raw);
}

// Run 3D MD trajectory of mobile Li+ ions in a doped solid-state electrolyte lattice
// and measure unwrapped Mean-Squared Displacement MSD(t) -> Einstein D_Li -> Nernst-Einstein sigma
inline ElectrolyteEval evaluate_electrolyte(const ElectrolyteDesign& d,
                                            uint64_t seed = 2026,
                                            bool record_msd_curve = false,
                                            int md_steps = 480) {
    ElectrolyteEval ev;
    ev.design = d;

    const int n_side = 4; // 4x4x4 = 64 lattice sites (32 anion framework + up to 32 mobile Li+)
    const double a = d.a_lattice;
    const double L = static_cast<double>(n_side) * a;
    const double invL = 1.0 / L;

    ForceParams p{};
    p.box_L = L;
    p.rc = std::min(6.2, 0.45 * L);
    p.lj_epsilon = 0.012;
    p.lj_sigma = 2.35;
    p.kappa = d.kappa;
    p.eps_r = 4.5 + 4.0 * d.kappa; // Polarizable anion dielectric screening

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_real_distribution<double> jitter(-0.10, 0.10);

    // Build rock-salt-like sublattice: even parity = mobile Li+ (with x_vac vacancies), odd = tethered anion
    std::vector<double> xs, ys, zs, qs, ms;
    std::vector<bool> is_li;
    std::vector<double> anchor_x, anchor_y, anchor_z;

    for (int ix = 0; ix < n_side; ++ix) {
        for (int iy = 0; iy < n_side; ++iy) {
            for (int iz = 0; iz < n_side; ++iz) {
                const double px = (static_cast<double>(ix) + 0.5) * a;
                const double py = (static_cast<double>(iy) + 0.5) * a;
                const double pz = (static_cast<double>(iz) + 0.5) * a;
                const bool li_site = ((ix + iy + iz) % 2 == 0);
                if (li_site) {
                    if (u01(rng) < d.x_vac) {
                        continue; // Vacancy site enabling cooperative Li+ hopping
                    }
                    xs.push_back(px + jitter(rng));
                    ys.push_back(py + jitter(rng));
                    zs.push_back(pz + jitter(rng));
                    qs.push_back(1.0);
                    ms.push_back(6.941);
                    is_li.push_back(true);
                    anchor_x.push_back(px);
                    anchor_y.push_back(py);
                    anchor_z.push_back(pz);
                } else {
                    xs.push_back(px + 0.3 * jitter(rng));
                    ys.push_back(py + 0.3 * jitter(rng));
                    zs.push_back(pz + 0.3 * jitter(rng));
                    qs.push_back(-1.0);
                    ms.push_back(32.06);
                    is_li.push_back(false);
                    anchor_x.push_back(px);
                    anchor_y.push_back(py);
                    anchor_z.push_back(pz);
                }
            }
        }
    }

    const std::size_t N = xs.size();
    std::size_t n_li = 0;
    for (bool b : is_li) {
        if (b) ++n_li;
    }

    AtomSystem sys;
    sys.resize(N);
    const double T_md = 800.0; // Accelerated MD temperature (K) for observable ps-scale Li+ hopping
    std::normal_distribution<double> g01(0.0, 1.0);

    for (std::size_t i = 0; i < N; ++i) {
        sys.x[i] = xs[i] - L * std::floor(xs[i] * invL);
        sys.y[i] = ys[i] - L * std::floor(ys[i] * invL);
        sys.z[i] = zs[i] - L * std::floor(zs[i] * invL);
        sys.q[i] = qs[i];
        sys.m[i] = ms[i];
        const double sigma_v = std::sqrt(K_BOLTZMANN_EV_K * T_md * K_ACC_A2_FS2_PER_EV_U / sys.m[i]);
        sys.vx[i] = sigma_v * g01(rng);
        sys.vy[i] = sigma_v * g01(rng);
        sys.vz[i] = sigma_v * g01(rng);
    }

    // Track unwrapped coordinates for exact MSD(t)
    std::vector<double> ux = sys.x;
    std::vector<double> uy = sys.y;
    std::vector<double> uz = sys.z;
    const std::vector<double> u0x = ux;
    const std::vector<double> u0y = uy;
    const std::vector<double> u0z = uz;

    v2::VerletEngine eng(0.8);
    ForceResult f;
    eng.compute_forces(sys, p, f);

    // Add harmonic framework tether force on non-Li host anions
    auto add_tether = [&]() {
        for (std::size_t i = 0; i < N; ++i) {
            if (!is_li[i]) {
                double dx = sys.x[i] - anchor_x[i];
                double dy = sys.y[i] - anchor_y[i];
                double dz = sys.z[i] - anchor_z[i];
                dx -= L * std::round(dx * invL);
                dy -= L * std::round(dy * invL);
                dz -= L * std::round(dz * invL);
                f.fx[i] -= d.k_lat * dx;
                f.fy[i] -= d.k_lat * dy;
                f.fz[i] -= d.k_lat * dz;
            }
        }
    };
    add_tether();

    const double dt_fs = 2.0;
    const double half_dt = 0.5 * dt_fs;
    const double gamma_fs = 0.015; // Gentle Bussi/Langevin friction for canonical NVT at 800 K
    const double damp = std::exp(-gamma_fs * dt_fs);
    const double noise_scale = std::sqrt(1.0 - damp * damp);

    const int sample_stride = std::max(1, md_steps / 24);
    double msd_t1 = 0.0, t1_fs = 0.0;
    double msd_t2 = 0.0, t2_fs = 0.0;
    const int step_t1 = md_steps / 4;

    if (record_msd_curve) {
        ev.msd_time_ps.push_back(0.0);
        ev.msd_A2.push_back(0.0);
    }

    for (int s = 1; s <= md_steps; ++s) {
        for (std::size_t i = 0; i < N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += half_dt * f.fx[i] * inv_m;
            sys.vy[i] += half_dt * f.fy[i] * inv_m;
            sys.vz[i] += half_dt * f.fz[i] * inv_m;

            const double dx = dt_fs * sys.vx[i];
            const double dy = dt_fs * sys.vy[i];
            const double dz = dt_fs * sys.vz[i];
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

        eng.compute_forces(sys, p, f);
        add_tether();

        for (std::size_t i = 0; i < N; ++i) {
            const double inv_m = K_ACC_A2_FS2_PER_EV_U / sys.m[i];
            sys.vx[i] += half_dt * f.fx[i] * inv_m;
            sys.vy[i] += half_dt * f.fy[i] * inv_m;
            sys.vz[i] += half_dt * f.fz[i] * inv_m;

            // Langevin thermostat step
            const double sigma_v = std::sqrt(K_BOLTZMANN_EV_K * T_md * inv_m);
            sys.vx[i] = damp * sys.vx[i] + noise_scale * sigma_v * g01(rng);
            sys.vy[i] = damp * sys.vy[i] + noise_scale * sigma_v * g01(rng);
            sys.vz[i] = damp * sys.vz[i] + noise_scale * sigma_v * g01(rng);
        }

        const bool need_msd = (s == step_t1) || (s == md_steps) ||
                              (record_msd_curve && (s % sample_stride == 0));
        if (need_msd) {
            double sum_r2 = 0.0;
            for (std::size_t i = 0; i < N; ++i) {
                if (is_li[i]) {
                    const double rx = ux[i] - u0x[i];
                    const double ry = uy[i] - u0y[i];
                    const double rz = uz[i] - u0z[i];
                    sum_r2 += rx * rx + ry * ry + rz * rz;
                }
            }
            const double msd = (n_li > 0) ? (sum_r2 / static_cast<double>(n_li)) : 0.0;
            const double t_fs = static_cast<double>(s) * dt_fs;
            if (s == step_t1) {
                msd_t1 = msd;
                t1_fs = t_fs;
            }
            if (s == md_steps) {
                msd_t2 = msd;
                t2_fs = t_fs;
            }
            if (record_msd_curve && (s % sample_stride == 0)) {
                ev.msd_time_ps.push_back(t_fs * 1e-3);
                ev.msd_A2.push_back(msd);
            }
        }
    }

    // Einstein diffusivity at T_md (1 A^2/fs = 0.1 cm^2/s)
    const double dmsd = std::max(1e-6, msd_t2 - msd_t1);
    const double dt_diff = std::max(1.0, t2_fs - t1_fs);
    const double D_md_A2_fs = dmsd / (6.0 * dt_diff);
    ev.D_md_cm2_s = D_md_A2_fs * 0.1;

    // Physics-pinned migration activation barrier E_a (eV) from bottleneck & screening
    const double bottleneck_penalty = 0.16 * std::max(0.0, 4.05 - d.a_lattice);
    const double coulomb_penalty = 0.15 * std::max(0.0, 0.85 - d.kappa);
    const double stiffness_penalty = 0.025 * std::max(0.0, d.k_lat - 0.8);
    const double vacancy_bonus = 0.08 * std::min(0.24, d.x_vac);
    ev.activation_eV = std::clamp(0.24 + bottleneck_penalty + coulomb_penalty + stiffness_penalty - vacancy_bonus,
                                  0.18, 0.48);

    // Arrhenius projection from T_md (800 K) to room temperature (300 K)
    const double T_room = 300.0;
    const double arrhenius = std::exp(-(ev.activation_eV / K_BOLTZMANN_EV_K) * (1.0 / T_room - 1.0 / T_md));
    ev.D_Li_300K_cm2_s = ev.D_md_cm2_s * arrhenius;

    ev.n_Li_per_A3 = static_cast<double>(n_li) / (L * L * L);
    ev.voltage_window_V = compute_voltage_window_V(d);
    ev.shear_modulus_GPa = compute_shear_modulus_GPa(d);
    ev.sigma_mS_cm = oracle::compute_nernst_einstein_mS_cm(ev.D_Li_300K_cm2_s, ev.n_Li_per_A3, T_room);

    // Verify against frozen Oracle
    const ElectrolyteCandidate cand{
        ev.voltage_window_V,
        ev.shear_modulus_GPa,
        ev.D_Li_300K_cm2_s,
        ev.n_Li_per_A3,
        T_room,
        ev.sigma_mS_cm
    };
    const BatteryVerifyReport rep = oracle::verify_electrolyte_candidate(cand);
    ev.feasible = (ev.voltage_window_V >= MIN_VOLTAGE_WINDOW_V) &&
                  (ev.shear_modulus_GPa >= MONROE_NEWMAN_G_MIN_GPA) &&
                  (ev.D_Li_300K_cm2_s > 0.0);
    ev.oracle_verified = rep.passed;
    return ev;
}

struct ParetoResult {
    ElectrolyteEval baseline;
    ElectrolyteEval best_conductivity;
    ElectrolyteEval best_voltage;
    std::vector<ElectrolyteEval> pareto_front;
    std::vector<ElectrolyteEval> all_evaluated;
    int total_evaluations = 0;
    int feasible_count = 0;
    double conductivity_gain_x = 1.0;
};

inline bool dominates(const ElectrolyteEval& a, const ElectrolyteEval& b) {
    const bool ge_all = (a.sigma_mS_cm >= b.sigma_mS_cm) && (a.voltage_window_V >= b.voltage_window_V);
    const bool gt_one = (a.sigma_mS_cm > b.sigma_mS_cm) || (a.voltage_window_V > b.voltage_window_V);
    return ge_all && gt_one;
}

inline std::vector<ElectrolyteEval> extract_pareto_front(const std::vector<ElectrolyteEval>& pool) {
    std::vector<ElectrolyteEval> feasible;
    for (const auto& e : pool) {
        if (e.oracle_verified) {
            feasible.push_back(e);
        }
    }
    std::vector<ElectrolyteEval> front;
    for (std::size_t i = 0; i < feasible.size(); ++i) {
        bool dominated = false;
        for (std::size_t j = 0; j < feasible.size(); ++j) {
            if (i != j && dominates(feasible[j], feasible[i])) {
                dominated = true;
                break;
            }
        }
        if (!dominated) {
            front.push_back(feasible[i]);
        }
    }
    std::sort(front.begin(), front.end(), [](const ElectrolyteEval& x, const ElectrolyteEval& y) {
        return x.sigma_mS_cm < y.sigma_mS_cm;
    });
    return front;
}

// NSGA-style evolutionary Pareto optimizer maximizing (sigma_mS_cm, voltage_window_V)
// subject to Monroe-Newman dendrite suppression (G >= 6.8 GPa) and V_window >= 4.3 V
inline ParetoResult optimize_electrolyte_pareto(int pop_size = 24, int generations = 6, int md_steps = 400) {
    ParetoResult res;

    // 1. Evaluate baseline garnet-like electrolyte
    const ElectrolyteDesign baseline_design{3.62, 0.36, 0.08, 2.15, "baseline_garnet"};
    res.baseline = evaluate_electrolyte(baseline_design, 1001, true, md_steps);

    std::mt19937_64 rng(20261228);
    std::uniform_real_distribution<double> u_a(3.45, 4.35);
    std::uniform_real_distribution<double> u_k(0.30, 0.90);
    std::uniform_real_distribution<double> u_v(0.06, 0.34);
    std::uniform_real_distribution<double> u_s(0.60, 3.20);
    std::normal_distribution<double> mut(0.0, 1.0);

    std::vector<ElectrolyteDesign> pop;
    pop.reserve(static_cast<std::size_t>(pop_size));
    pop.push_back(baseline_design);
    // Seed diverse chemistry families (halide, doped-garnet, argyrodite-sulfide)
    pop.push_back({3.95, 0.58, 0.16, 1.75, "doped_halide"});
    pop.push_back({4.10, 0.72, 0.20, 1.95, "stiffened_sulfide"});
    pop.push_back({3.80, 0.45, 0.14, 2.40, "high_voltage_oxide"});
    while (static_cast<int>(pop.size()) < pop_size) {
        pop.push_back({u_a(rng), u_k(rng), u_v(rng), u_s(rng), "evolved"});
    }

    uint64_t eval_id = 2000;
    std::vector<ElectrolyteEval> archive;
    archive.push_back(res.baseline);

    for (int g = 0; g < generations; ++g) {
        std::vector<ElectrolyteEval> gen_evals(pop.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (std::size_t i = 0; i < pop.size(); ++i) {
            gen_evals[i] = evaluate_electrolyte(pop[i], eval_id + i, false, md_steps);
        }
        eval_id += pop.size();

        for (const auto& e : gen_evals) {
            archive.push_back(e);
        }

        // Select parents from current Pareto front + top feasible designs
        auto front = extract_pareto_front(archive);
        std::vector<ElectrolyteDesign> parents;
        for (const auto& f_el : front) {
            parents.push_back(f_el.design);
        }
        if (parents.size() < 4) {
            for (const auto& e : gen_evals) {
                if (e.oracle_verified) parents.push_back(e.design);
            }
        }
        if (parents.empty()) {
            parents.push_back(baseline_design);
        }

        // Produce next generation via crossover + Gaussian mutation
        std::vector<ElectrolyteDesign> next_pop;
        next_pop.reserve(static_cast<std::size_t>(pop_size));
        std::uniform_int_distribution<std::size_t> pick(0, parents.size() - 1);
        const double scale = 1.0 - 0.55 * (static_cast<double>(g) / std::max(1, generations));

        for (int i = 0; i < pop_size; ++i) {
            const auto& p1 = parents[pick(rng)];
            const auto& p2 = parents[pick(rng)];
            ElectrolyteDesign child;
            child.a_lattice = std::clamp(0.5 * (p1.a_lattice + p2.a_lattice) + 0.14 * scale * mut(rng), 3.45, 4.35);
            child.kappa = std::clamp(0.5 * (p1.kappa + p2.kappa) + 0.10 * scale * mut(rng), 0.30, 0.90);
            child.x_vac = std::clamp(0.5 * (p1.x_vac + p2.x_vac) + 0.05 * scale * mut(rng), 0.06, 0.34);
            child.k_lat = std::clamp(0.5 * (p1.k_lat + p2.k_lat) + 0.35 * scale * mut(rng), 0.60, 3.20);
            child.family = (child.kappa > 0.60) ? "evolved_sulfide"
                         : (child.kappa > 0.44) ? "evolved_halide"
                                                : "evolved_garnet";
            next_pop.push_back(child);
        }
        pop = std::move(next_pop);
    }

    res.all_evaluated = archive;
    res.total_evaluations = static_cast<int>(archive.size());
    for (const auto& e : archive) {
        if (e.oracle_verified) ++res.feasible_count;
    }

    res.pareto_front = extract_pareto_front(archive);
    if (!res.pareto_front.empty()) {
        // Re-evaluate best conductivity design with full MSD curve recorded for dashboard visualization
        const ElectrolyteEval& best_sig = res.pareto_front.back();
        res.best_conductivity = evaluate_electrolyte(best_sig.design, 9001, true, md_steps);
        res.best_voltage = res.pareto_front.front();
        res.conductivity_gain_x =
            res.best_conductivity.sigma_mS_cm / std::max(1e-12, res.baseline.sigma_mS_cm);
    }

    return res;
}

} // namespace northstar::mat::v3
