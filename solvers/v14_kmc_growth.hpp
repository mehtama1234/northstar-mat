#pragma once

#include "../oracle/mat_v5_oracle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace northstar::mat::v14 {

using oracle_v5::KMCParams;
using oracle_v5::KMCResult;

// Build a deterministic rough adatom-deposited 2D crystal surface (target_coverage in (0,1))
inline std::vector<std::uint8_t> build_rough_surface(std::size_t L,
                                                     double coverage = 0.25,
                                                     std::uint64_t seed = 51401ULL) {
    const std::size_t M = L * L;
    const std::size_t target_atoms = std::max<std::size_t>(1, std::min<std::size_t>(M - 1, static_cast<std::size_t>(std::round(coverage * static_cast<double>(M)))));
    std::vector<std::size_t> indices(M);
    for (std::size_t i = 0; i < M; ++i) {
        indices[i] = i;
    }
    std::mt19937_64 rng(seed);
    for (std::size_t i = M - 1; i > 0; --i) {
        const std::size_t j = rng() % (i + 1);
        std::swap(indices[i], indices[j]);
    }
    std::vector<std::uint8_t> lattice(M, 0);
    for (std::size_t k = 0; k < target_atoms; ++k) {
        lattice[indices[k]] = 1;
    }
    return lattice;
}

// Rejection-Free Bortz-Kalos-Lebowitz (BKL / n-fold way) KMC Surface Diffusion Simulator
inline KMCResult run_bkl_kmc(const KMCParams& p,
                             const std::vector<std::uint8_t>& initial_lattice,
                             std::size_t num_events = 50000,
                             std::uint64_t seed = 51409ULL) {
    const std::size_t L = p.L;
    const std::size_t M = L * L;

    KMCResult res{};
    res.initial_lattice = initial_lattice;
    res.final_lattice = initial_lattice;
    res.num_events = num_events;
    res.initial_roughness = oracle_v5::compute_kmc_roughness(L, initial_lattice);

    std::array<double, 5> rate_table{};
    for (int n = 0; n <= 4; ++n) {
        rate_table[static_cast<std::size_t>(n)] = oracle_v5::compute_kmc_hop_rate(p, n);
    }

    auto& lat = res.final_lattice;
    std::vector<double> site_rate(M, 0.0);
    std::vector<double> row_rate(L, 0.0);

    auto wrap_p = [L](std::size_t v) -> std::size_t { return (v + 1 < L) ? (v + 1) : 0; };
    auto wrap_m = [L](std::size_t v) -> std::size_t { return (v > 0) ? (v - 1) : (L - 1); };

    auto eval_site_rate = [&](std::size_t y, std::size_t x) -> double {
        const std::size_t idx = y * L + x;
        if (lat[idx] == 0) {
            return 0.0;
        }
        const int n_nn = static_cast<int>(lat[y * L + wrap_p(x)]) +
                         static_cast<int>(lat[y * L + wrap_m(x)]) +
                         static_cast<int>(lat[wrap_p(y) * L + x]) +
                         static_cast<int>(lat[wrap_m(y) * L + x]);
        const int n_empty = 4 - n_nn;
        return (n_empty > 0) ? (static_cast<double>(n_empty) * rate_table[static_cast<std::size_t>(n_nn)]) : 0.0;
    };

    auto recompute_all_rates = [&]() -> double {
        double R = 0.0;
        for (std::size_t y = 0; y < L; ++y) {
            double rr = 0.0;
            for (std::size_t x = 0; x < L; ++x) {
                const double sr = eval_site_rate(y, x);
                site_rate[y * L + x] = sr;
                rr += sr;
            }
            row_rate[y] = rr;
            R += rr;
        }
        return R;
    };

    auto update_site = [&](std::size_t y, std::size_t x, double& R_total) {
        const std::size_t idx = y * L + x;
        const double old_r = site_rate[idx];
        const double new_r = eval_site_rate(y, x);
        const double diff = new_r - old_r;
        site_rate[idx] = new_r;
        row_rate[y] += diff;
        R_total += diff;
    };

    double R_total = recompute_all_rates();
    double t_kmc = 0.0;

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (std::size_t ev = 0; ev < num_events; ++ev) {
        if ((ev & 2047ULL) == 0 && ev > 0) {
            // Periodic exact resync eliminates floating-point cancellation drift
            R_total = recompute_all_rates();
        }
        if (R_total <= 0.0) {
            break;
        }

        // 1. Stochastic time advancement: dt = -ln(u1) / R_total
        double u1 = u01(rng);
        while (u1 <= 1e-16) {
            u1 = u01(rng);
        }
        t_kmc += -std::log(u1) / R_total;

        // 2. Hierarchical row -> column BKL event selection
        double target = u01(rng) * R_total;
        std::size_t sel_y = L - 1;
        for (std::size_t y = 0; y < L; ++y) {
            if (target < row_rate[y] && row_rate[y] > 0.0) {
                sel_y = y;
                break;
            }
            target -= row_rate[y];
        }
        // Guard against floating-point edge case at end of row sum
        if (row_rate[sel_y] <= 0.0) {
            for (std::size_t y = 0; y < L; ++y) {
                if (row_rate[y] > 0.0) { sel_y = y; break; }
            }
            target = 0.0;
        }

        std::size_t sel_x = L - 1;
        const std::size_t row_off = sel_y * L;
        for (std::size_t x = 0; x < L; ++x) {
            const double sr = site_rate[row_off + x];
            if (target < sr && sr > 0.0) {
                sel_x = x;
                break;
            }
            target -= sr;
        }
        if (site_rate[row_off + sel_x] <= 0.0) {
            for (std::size_t x = 0; x < L; ++x) {
                if (site_rate[row_off + x] > 0.0) { sel_x = x; break; }
            }
        }

        // 3. Pick one of the empty nearest neighbors uniformly
        const std::size_t nb_y[4] = {sel_y, sel_y, wrap_p(sel_y), wrap_m(sel_y)};
        const std::size_t nb_x[4] = {wrap_p(sel_x), wrap_m(sel_x), sel_x, sel_x};
        std::size_t empty_dirs[4];
        std::size_t n_empty = 0;
        for (std::size_t d = 0; d < 4; ++d) {
            if (lat[nb_y[d] * L + nb_x[d]] == 0) {
                empty_dirs[n_empty++] = d;
            }
        }
        if (n_empty == 0) {
            // Re-sync if an edge case occurred
            R_total = recompute_all_rates();
            continue;
        }
        const std::size_t chosen = empty_dirs[rng() % n_empty];
        const std::size_t dst_y = nb_y[chosen];
        const std::size_t dst_x = nb_x[chosen];

        // 4. Execute atom hop (strictly conserving N_atoms)
        lat[sel_y * L + sel_x] = 0;
        lat[dst_y * L + dst_x] = 1;

        // 5. Local propensity update for src, dst, and their 4-neighbors
        update_site(sel_y, sel_x, R_total);
        update_site(sel_y, wrap_p(sel_x), R_total);
        update_site(sel_y, wrap_m(sel_x), R_total);
        update_site(wrap_p(sel_y), sel_x, R_total);
        update_site(wrap_m(sel_y), sel_x, R_total);

        update_site(dst_y, dst_x, R_total);
        update_site(dst_y, wrap_p(dst_x), R_total);
        update_site(dst_y, wrap_m(dst_x), R_total);
        update_site(wrap_p(dst_y), dst_x, R_total);
        update_site(wrap_m(dst_y), dst_x, R_total);
    }

    res.total_time_s = t_kmc;
    res.reported_final_total_rate = recompute_all_rates();
    res.final_roughness = oracle_v5::compute_kmc_roughness(L, lat);
    return res;
}

} // namespace northstar::mat::v14
