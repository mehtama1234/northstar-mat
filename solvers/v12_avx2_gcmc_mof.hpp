#pragma once

#include "../oracle/mat_v4_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v12 {

using oracle_v4::GCMCIsothermPoint;
using oracle_v4::GCMCIsothermVerifyReport;
using oracle_v4::MOFSystem;

// Build a 3x3x3 periodic nanoporous cubic MOF lattice (IRMOF-1 / UiO-66 topology)
// Box L = 36.0 A (3 cells of 12.0 A), 27 open ~9 A pores, 1,134 host framework atoms.
inline MOFSystem build_nanoporous_mof_lattice() {
    MOFSystem mof;
    const int reps = 3;
    const double cell_a = 12.0;
    mof.box_L = reps * cell_a; // 36.0 A
    mof.r_cut = 10.0;
    mof.framework_mass_g_per_mol_cell = 14850.0; // 27 * 550 g/mol per unit cell
    mof.guest_eps_eV = 0.0155;                   // CO2 effective single-site LJ epsilon (eV)
    mof.guest_sigma_A = 3.72;                    // CO2 effective kinetic diameter (A)
    mof.overlap_factor = 0.65;

    auto add_host = [&](double x, double y, double z, double eps, double sig) {
        x -= mof.box_L * std::floor(x / mof.box_L);
        y -= mof.box_L * std::floor(y / mof.box_L);
        z -= mof.box_L * std::floor(z / mof.box_L);
        mof.hx.push_back(x);
        mof.hy.push_back(y);
        mof.hz.push_back(z);
        mof.h_eps_eV.push_back(eps);
        mof.h_sigma_A.push_back(sig);
    };

    // Metal-oxide corner cluster offsets (6 atoms around each cell vertex)
    static constexpr double NODE_OFF[6][3] = {
        { 0.0,  0.0,  0.0},
        { 1.2,  0.0,  0.0},
        {-1.2,  0.0,  0.0},
        { 0.0,  1.2,  0.0},
        { 0.0, -1.2,  0.0},
        { 0.0,  0.0,  1.2}
    };

    // Organic linker strut atom fractional positions along each 12 A edge (12 atoms/edge)
    // Placed along the edge between 2.4 A and 9.6 A with alternating phenyl-ring transverse offsets
    static constexpr double LINKER_T[6] = {2.6, 3.8, 5.2, 6.8, 8.2, 9.4};

    for (int ix = 0; ix < reps; ++ix) {
        for (int iy = 0; iy < reps; ++iy) {
            for (int iz = 0; iz < reps; ++iz) {
                const double bx = ix * cell_a;
                const double by = iy * cell_a;
                const double bz = iz * cell_a;

                // 6 metal-oxide node atoms (stronger open-metal-site affinity for CO2)
                for (int n = 0; n < 6; ++n) {
                    const double eps = (n == 0) ? 0.0240 : 0.0145;
                    const double sig = (n == 0) ? 3.10 : 3.25;
                    add_host(bx + NODE_OFF[n][0], by + NODE_OFF[n][1], bz + NODE_OFF[n][2], eps, sig);
                }

                // 3 edge linkers per cell (along x, y, z), 12 C/O linker atoms each
                for (int k = 0; k < 6; ++k) {
                    const double t = LINKER_T[k];
                    const double off = 0.72;
                    // x-edge phenyl pair
                    add_host(bx + t, by + off, bz, 0.0115, 3.40);
                    add_host(bx + t, by - off, bz, 0.0115, 3.40);
                    // y-edge phenyl pair
                    add_host(bx, by + t, bz + off, 0.0115, 3.40);
                    add_host(bx, by + t, bz - off, 0.0115, 3.40);
                    // z-edge phenyl pair
                    add_host(bx + off, by, bz + t, 0.0115, 3.40);
                    add_host(bx - off, by, bz + t, 0.0115, 3.40);
                }
            }
        }
    }
    return mof;
}

class AVX2GCMCEngine {
public:
    explicit AVX2GCMCEngine(const MOFSystem& mof) : mof_(mof) {
        Nh_ = mof.hx.size();
        Nh_pad_ = ((Nh_ + 3) / 4) * 4;
        L_ = mof.box_L;
        invL_ = 1.0 / L_;
        rc2_ = mof.r_cut * mof.r_cut;
        guest_sig2_ = mof.guest_sigma_A * mof.guest_sigma_A;
        guest_4eps_ = 4.0 * mof.guest_eps_eV;
        guest_rmin2_ = (mof.overlap_factor * mof.guest_sigma_A) * (mof.overlap_factor * mof.guest_sigma_A);
        const double g_src2 = guest_sig2_ / rc2_;
        const double g_src6 = g_src2 * g_src2 * g_src2;
        guest_shift_ = g_src6 * g_src6 - g_src6;

        hx_.assign(Nh_pad_, 0.0);
        hy_.assign(Nh_pad_, 0.0);
        hz_.assign(Nh_pad_, 0.0);
        hg_4eps_.assign(Nh_pad_, 0.0);
        hg_sig2_.assign(Nh_pad_, 0.0);
        hg_rmin2_.assign(Nh_pad_, 0.0);
        hg_shift_.assign(Nh_pad_, 0.0);

        for (std::size_t h = 0; h < Nh_; ++h) {
            hx_[h] = mof.hx[h];
            hy_[h] = mof.hy[h];
            hz_[h] = mof.hz[h];
            const double sig_hg = 0.5 * (mof.h_sigma_A[h] + mof.guest_sigma_A);
            const double eps_hg = std::sqrt(mof.h_eps_eV[h] * mof.guest_eps_eV);
            const double s2 = sig_hg * sig_hg;
            const double src2 = s2 / rc2_;
            const double src6 = src2 * src2 * src2;
            hg_4eps_[h] = 4.0 * eps_hg;
            hg_sig2_[h] = s2;
            hg_rmin2_[h] = (mof.overlap_factor * sig_hg) * (mof.overlap_factor * sig_hg);
            hg_shift_[h] = src6 * src6 - src6;
        }
        // Padding lanes have 4eps = 0 and rmin2 = -1 so they never contribute or overlap
        for (std::size_t h = Nh_; h < Nh_pad_; ++h) {
            hg_4eps_[h] = 0.0;
            hg_sig2_[h] = 1.0;
            hg_rmin2_[h] = -1.0;
            hg_shift_[h] = 0.0;
        }
    }

    // AVX2+FMA single-guest vs all-host interaction energy + steric overlap check
    inline double guest_host_energy(double x, double y, double z, bool& overlap) const {
        overlap = false;
        double u_sum = 0.0;
        std::size_t h = 0;

#ifdef __AVX2__
        const __m256d vx = _mm256_set1_pd(x);
        const __m256d vy = _mm256_set1_pd(y);
        const __m256d vz = _mm256_set1_pd(z);
        const __m256d vL = _mm256_set1_pd(L_);
        const __m256d vinvL = _mm256_set1_pd(invL_);
        const __m256d vrc2 = _mm256_set1_pd(rc2_);
        const __m256d vzero = _mm256_setzero_pd();
        const __m256d vtiny = _mm256_set1_pd(1e-30);
        __m256d vu = _mm256_setzero_pd();

        for (; h + 4 <= Nh_pad_; h += 4) {
            __m256d dx = _mm256_sub_pd(vx, _mm256_loadu_pd(&hx_[h]));
            __m256d dy = _mm256_sub_pd(vy, _mm256_loadu_pd(&hy_[h]));
            __m256d dz = _mm256_sub_pd(vz, _mm256_loadu_pd(&hz_[h]));

            dx = _mm256_fnmadd_pd(vL, _mm256_round_pd(_mm256_mul_pd(dx, vinvL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dx);
            dy = _mm256_fnmadd_pd(vL, _mm256_round_pd(_mm256_mul_pd(dy, vinvL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dy);
            dz = _mm256_fnmadd_pd(vL, _mm256_round_pd(_mm256_mul_pd(dz, vinvL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dz);

            const __m256d r2 = _mm256_fmadd_pd(dx, dx, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dz, dz)));
            const __m256d in_cut = _mm256_cmp_pd(r2, vrc2, _CMP_LT_OQ);
            if (_mm256_movemask_pd(in_cut) == 0) {
                continue;
            }
            const __m256d vrmin2 = _mm256_loadu_pd(&hg_rmin2_[h]);
            const __m256d clash = _mm256_cmp_pd(r2, vrmin2, _CMP_LT_OQ);
            if (_mm256_movemask_pd(clash) != 0) {
                overlap = true;
                return 0.0;
            }
            const __m256d safe_r2 = _mm256_max_pd(r2, vtiny);
            const __m256d vs2 = _mm256_loadu_pd(&hg_sig2_[h]);
            const __m256d sr2 = _mm256_div_pd(vs2, safe_r2);
            const __m256d sr4 = _mm256_mul_pd(sr2, sr2);
            const __m256d sr6 = _mm256_mul_pd(sr4, sr2);
            const __m256d sr12 = _mm256_mul_pd(sr6, sr6);
            const __m256d vshift = _mm256_loadu_pd(&hg_shift_[h]);
            const __m256d v4eps = _mm256_loadu_pd(&hg_4eps_[h]);
            const __m256d u_pair = _mm256_mul_pd(v4eps, _mm256_sub_pd(_mm256_sub_pd(sr12, sr6), vshift));
            vu = _mm256_add_pd(vu, _mm256_and_pd(in_cut, u_pair));
        }
        (void)vzero;
        alignas(32) double tmp[4];
        _mm256_store_pd(tmp, vu);
        u_sum = (tmp[0] + tmp[1]) + (tmp[2] + tmp[3]);
#else
        for (; h < Nh_; ++h) {
            const double dx = oracle::minimum_image(x - hx_[h], L_, invL_);
            const double dy = oracle::minimum_image(y - hy_[h], L_, invL_);
            const double dz = oracle::minimum_image(z - hz_[h], L_, invL_);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2_) {
                if (r2 < hg_rmin2_[h]) {
                    overlap = true;
                    return 0.0;
                }
                const double sr2 = hg_sig2_[h] / r2;
                const double sr6 = sr2 * sr2 * sr2;
                u_sum += hg_4eps_[h] * ((sr6 * sr6 - sr6) - hg_shift_[h]);
            }
        }
#endif
        return u_sum;
    }

    // Single-guest vs existing guests interaction energy (skipping skip_idx if >= 0)
    inline double guest_guest_energy(double x, double y, double z,
                                     const std::vector<double>& gx,
                                     const std::vector<double>& gy,
                                     const std::vector<double>& gz,
                                     int skip_idx,
                                     bool& overlap) const {
        overlap = false;
        double u_sum = 0.0;
        const std::size_t Ng = gx.size();
        for (std::size_t j = 0; j < Ng; ++j) {
            if (static_cast<int>(j) == skip_idx) {
                continue;
            }
            const double dx = oracle::minimum_image(x - gx[j], L_, invL_);
            const double dy = oracle::minimum_image(y - gy[j], L_, invL_);
            const double dz = oracle::minimum_image(z - gz[j], L_, invL_);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < rc2_) {
                if (r2 < guest_rmin2_) {
                    overlap = true;
                    return 0.0;
                }
                const double sr2 = guest_sig2_ / r2;
                const double sr6 = sr2 * sr2 * sr2;
                u_sum += guest_4eps_ * ((sr6 * sr6 - sr6) - guest_shift_);
            }
        }
        return u_sum;
    }

    // Full-configuration AVX2+FMA+OpenMP energy evaluation (fused host-guest + guest-guest)
    inline double compute_total_energy_avx2_omp(const std::vector<double>& gx,
                                                const std::vector<double>& gy,
                                                const std::vector<double>& gz,
                                                bool& any_overlap) const {
        const std::size_t Ng = gx.size();
        double u_total = 0.0;
        int ov_flag = 0;

        #pragma omp parallel reduction(+:u_total) reduction(|:ov_flag) if(Ng >= 8)
        {
            #pragma omp for schedule(static)
            for (std::size_t g = 0; g < Ng; ++g) {
                bool ov = false;
                const double u = guest_host_energy(gx[g], gy[g], gz[g], ov);
                if (ov) {
                    ov_flag = 1;
                } else {
                    u_total += u;
                }
            }

            #pragma omp for schedule(static)
            for (std::size_t i = 0; i < Ng; ++i) {
                const double xi = gx[i];
                const double yi = gy[i];
                const double zi = gz[i];
                std::size_t j = i + 1;
#ifdef __AVX2__
                const __m256d vxi = _mm256_set1_pd(xi);
                const __m256d vyi = _mm256_set1_pd(yi);
                const __m256d vzi = _mm256_set1_pd(zi);
                const __m256d vL = _mm256_set1_pd(L_);
                const __m256d vinvL = _mm256_set1_pd(invL_);
                const __m256d vrc2 = _mm256_set1_pd(rc2_);
                const __m256d vrmin2 = _mm256_set1_pd(guest_rmin2_);
                const __m256d vs2 = _mm256_set1_pd(guest_sig2_);
                const __m256d v4eps = _mm256_set1_pd(guest_4eps_);
                const __m256d vshift = _mm256_set1_pd(guest_shift_);
                const __m256d vtiny = _mm256_set1_pd(1e-30);
                __m256d vu = _mm256_setzero_pd();

                for (; j + 4 <= Ng; j += 4) {
                    __m256d dx = _mm256_sub_pd(vxi, _mm256_loadu_pd(&gx[j]));
                    __m256d dy = _mm256_sub_pd(vyi, _mm256_loadu_pd(&gy[j]));
                    __m256d dz = _mm256_sub_pd(vzi, _mm256_loadu_pd(&gz[j]));

                    dx = _mm256_fnmadd_pd(vL, _mm256_round_pd(_mm256_mul_pd(dx, vinvL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dx);
                    dy = _mm256_fnmadd_pd(vL, _mm256_round_pd(_mm256_mul_pd(dy, vinvL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dy);
                    dz = _mm256_fnmadd_pd(vL, _mm256_round_pd(_mm256_mul_pd(dz, vinvL), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC), dz);

                    const __m256d r2 = _mm256_fmadd_pd(dx, dx, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dz, dz)));
                    const __m256d in_cut = _mm256_cmp_pd(r2, vrc2, _CMP_LT_OQ);
                    if (_mm256_movemask_pd(in_cut) == 0) {
                        continue;
                    }
                    if (_mm256_movemask_pd(_mm256_cmp_pd(r2, vrmin2, _CMP_LT_OQ)) != 0) {
                        ov_flag = 1;
                        continue;
                    }
                    const __m256d sr2 = _mm256_div_pd(vs2, _mm256_max_pd(r2, vtiny));
                    const __m256d sr4 = _mm256_mul_pd(sr2, sr2);
                    const __m256d sr6 = _mm256_mul_pd(sr4, sr2);
                    const __m256d sr12 = _mm256_mul_pd(sr6, sr6);
                    const __m256d u_pair = _mm256_mul_pd(v4eps, _mm256_sub_pd(_mm256_sub_pd(sr12, sr6), vshift));
                    vu = _mm256_add_pd(vu, _mm256_and_pd(in_cut, u_pair));
                }
                alignas(32) double tmp[4];
                _mm256_store_pd(tmp, vu);
                u_total += (tmp[0] + tmp[1]) + (tmp[2] + tmp[3]);
#endif
                for (; j < Ng; ++j) {
                    const double dx = oracle::minimum_image(xi - gx[j], L_, invL_);
                    const double dy = oracle::minimum_image(yi - gy[j], L_, invL_);
                    const double dz = oracle::minimum_image(zi - gz[j], L_, invL_);
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc2_) {
                        if (r2 < guest_rmin2_) {
                            ov_flag = 1;
                        } else {
                            const double sr2 = guest_sig2_ / r2;
                            const double sr6 = sr2 * sr2 * sr2;
                            u_total += guest_4eps_ * ((sr6 * sr6 - sr6) - guest_shift_);
                        }
                    }
                }
            }
        }

        any_overlap = (ov_flag != 0);
        return u_total;
    }

    // Run GCMC simulation at a single pressure P (bar) and temperature T (K)
    inline GCMCIsothermPoint run_isotherm_point(double pressure_bar,
                                                double T_K,
                                                int equil_moves,
                                                int prod_moves,
                                                std::uint64_t seed) const {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::uniform_real_distribution<double> u_box(0.0, L_);
        std::uniform_real_distribution<double> u_disp(-1.2, 1.2);
        const double beta_eV = 1.0 / (oracle_v4::KB_EV_PER_K * T_K);

        std::vector<double> gx, gy, gz;
        gx.reserve(160);
        gy.reserve(160);
        gz.reserve(160);

        double sum_N = 0.0;
        const int total_moves = equil_moves + prod_moves;

        for (int mv = 0; mv < total_moves; ++mv) {
            const double r_choice = u01(rng);
            if (r_choice < 0.34 && !gx.empty()) {
                // Translation move
                const std::size_t idx = static_cast<std::size_t>(rng() % gx.size());
                const double ox = gx[idx], oy = gy[idx], oz = gz[idx];
                double nx = ox + u_disp(rng);
                double ny = oy + u_disp(rng);
                double nz = oz + u_disp(rng);
                nx -= L_ * std::floor(nx * invL_);
                ny -= L_ * std::floor(ny * invL_);
                nz -= L_ * std::floor(nz * invL_);

                bool ov_new_h = false, ov_new_g = false;
                const double u_new_h = guest_host_energy(nx, ny, nz, ov_new_h);
                if (!ov_new_h) {
                    const double u_new_g = guest_guest_energy(nx, ny, nz, gx, gy, gz, static_cast<int>(idx), ov_new_g);
                    if (!ov_new_g) {
                        bool ov_old_h = false, ov_old_g = false;
                        const double u_old = guest_host_energy(ox, oy, oz, ov_old_h)
                                           + guest_guest_energy(ox, oy, oz, gx, gy, gz, static_cast<int>(idx), ov_old_g);
                        const double dU = (u_new_h + u_new_g) - u_old;
                        if (dU <= 0.0 || u01(rng) < std::exp(-beta_eV * dU)) {
                            gx[idx] = nx;
                            gy[idx] = ny;
                            gz[idx] = nz;
                        }
                    }
                }
            } else if (r_choice < 0.67) {
                // Insertion move (N -> N + 1)
                const double nx = u_box(rng);
                const double ny = u_box(rng);
                const double nz = u_box(rng);
                bool ov_h = false, ov_g = false;
                const double u_h = guest_host_energy(nx, ny, nz, ov_h);
                if (!ov_h) {
                    const double u_g = guest_guest_energy(nx, ny, nz, gx, gy, gz, -1, ov_g);
                    if (!ov_g) {
                        const double dU = u_h + u_g;
                        const double acc = oracle_v4::gcmc_insertion_acceptance(
                            pressure_bar, T_K, L_, gx.size(), dU);
                        if (acc >= 1.0 || u01(rng) < acc) {
                            gx.push_back(nx);
                            gy.push_back(ny);
                            gz.push_back(nz);
                        }
                    }
                }
            } else if (!gx.empty()) {
                // Deletion move (N -> N - 1)
                const std::size_t idx = static_cast<std::size_t>(rng() % gx.size());
                bool ov_h = false, ov_g = false;
                const double u_old = guest_host_energy(gx[idx], gy[idx], gz[idx], ov_h)
                                   + guest_guest_energy(gx[idx], gy[idx], gz[idx], gx, gy, gz, static_cast<int>(idx), ov_g);
                const double dU = -u_old;
                const double acc = oracle_v4::gcmc_deletion_acceptance(
                    pressure_bar, T_K, L_, gx.size(), dU);
                if (acc >= 1.0 || u01(rng) < acc) {
                    gx[idx] = gx.back();
                    gy[idx] = gy.back();
                    gz[idx] = gz.back();
                    gx.pop_back();
                    gy.pop_back();
                    gz.pop_back();
                }
            }

            if (mv >= equil_moves) {
                sum_N += static_cast<double>(gx.size());
            }
        }

        GCMCIsothermPoint pt{};
        pt.pressure_bar = pressure_bar;
        pt.avg_loading_N = sum_N / static_cast<double>(prod_moves);
        pt.uptake_mmol_g = 1000.0 * pt.avg_loading_N / mof_.framework_mass_g_per_mol_cell;
        pt.final_gx = std::move(gx);
        pt.final_gy = std::move(gy);
        pt.final_gz = std::move(gz);
        bool ov = false;
        pt.final_energy_eV = compute_total_energy_avx2_omp(pt.final_gx, pt.final_gy, pt.final_gz, ov);

        // Boltzmann / Henry's-law acceptance consistency witness
        pt.acc_check_N_before = std::max<std::size_t>(1, pt.final_gx.size());
        pt.acc_check_dU_insert_eV = -0.15;
        pt.reported_acc_insert = oracle_v4::gcmc_insertion_acceptance(
            pressure_bar, T_K, L_, pt.acc_check_N_before, pt.acc_check_dU_insert_eV);
        pt.acc_check_dU_delete_eV = +0.15;
        pt.reported_acc_delete = oracle_v4::gcmc_deletion_acceptance(
            pressure_bar, T_K, L_, pt.acc_check_N_before, pt.acc_check_dU_delete_eV);
        return pt;
    }

private:
    MOFSystem mof_;
    std::size_t Nh_ = 0;
    std::size_t Nh_pad_ = 0;
    double L_ = 0.0;
    double invL_ = 0.0;
    double rc2_ = 0.0;
    double guest_sig2_ = 0.0;
    double guest_4eps_ = 0.0;
    double guest_rmin2_ = 0.0;
    double guest_shift_ = 0.0;

    std::vector<double> hx_, hy_, hz_;
    std::vector<double> hg_4eps_, hg_sig2_, hg_rmin2_, hg_shift_;
};

} // namespace northstar::mat::v12
