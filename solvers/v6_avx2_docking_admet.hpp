#pragma once

#include "../oracle/mlip_dock_oracle.hpp"
#include "v2_avx2_omp_md.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <vector>

#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace northstar::mat::v6 {

using oracle_v2::ADMETProps;
using oracle_v2::DockAtoms;
using oracle_v2::DockingParams;
using oracle_v2::DockingVerifyReport;
using oracle_v2::DockScore;

struct ReceptorPrepared {
    std::size_t N = 0;
    std::vector<double> x, y, z, q, sigma, sqrt_eps;
    // Compact polar-only SoA lists for branchless H-bond scoring (avoids exp on nonpolar atoms)
    std::vector<double> don_x, don_y, don_z;
    std::vector<double> acc_x, acc_y, acc_z;

    static ReceptorPrepared from_atoms(const DockAtoms& r) {
        ReceptorPrepared p;
        p.N = r.N;
        p.x = r.x;
        p.y = r.y;
        p.z = r.z;
        p.q = r.q;
        p.sigma = r.sigma;
        p.sqrt_eps.resize(r.N);
        for (std::size_t i = 0; i < r.N; ++i) {
            p.sqrt_eps[i] = std::sqrt(r.epsilon[i]);
            if (r.hb_type[i] == 1) {
                p.don_x.push_back(r.x[i]);
                p.don_y.push_back(r.y[i]);
                p.don_z.push_back(r.z[i]);
            } else if (r.hb_type[i] == 2) {
                p.acc_x.push_back(r.x[i]);
                p.acc_y.push_back(r.y[i]);
                p.acc_z.push_back(r.z[i]);
            }
        }
        return p;
    }
};

inline DockScore score_ligand_avx2(const ReceptorPrepared& rec,
                                   const DockAtoms& lig,
                                   int lig_rotb,
                                   const DockingParams& p) {
    DockScore out{};
    const std::size_t M = rec.N;
    const std::size_t L = lig.N;
    const double rc2 = p.rc_A * p.rc_A;
    const double coul_pref = oracle_v2::K_COULOMB_KCAL_A / p.eps_r;
    const double inv_2hb_sig2 = 0.5 / (p.hb_sigma_A * p.hb_sigma_A);

    const double* __restrict__ rx = rec.x.data();
    const double* __restrict__ ry = rec.y.data();
    const double* __restrict__ rz = rec.z.data();
    const double* __restrict__ rq = rec.q.data();
    const double* __restrict__ rsig = rec.sigma.data();
    const double* __restrict__ rseps = rec.sqrt_eps.data();

    double e_lj = 0.0;
    double e_elec = 0.0;
    double e_hb = 0.0;
    int clashes = 0;

    for (std::size_t b = 0; b < L; ++b) {
        const double lx = lig.x[b];
        const double ly = lig.y[b];
        const double lz = lig.z[b];
        const double lcq = coul_pref * lig.q[b];
        const double lsig = lig.sigma[b];
        const double lseps = std::sqrt(lig.epsilon[b]);
        const int lhb = lig.hb_type[b];

        std::size_t a = 0;

#if defined(__AVX2__) && defined(__FMA__)
        const __m256d v_lx = _mm256_set1_pd(lx);
        const __m256d v_ly = _mm256_set1_pd(ly);
        const __m256d v_lz = _mm256_set1_pd(lz);
        const __m256d v_lcq = _mm256_set1_pd(lcq);
        const __m256d v_lsig = _mm256_set1_pd(lsig);
        const __m256d v_lseps4 = _mm256_set1_pd(4.0 * lseps);
        const __m256d v_rc2 = _mm256_set1_pd(rc2);
        const __m256d v_half = _mm256_set1_pd(0.5);
        const __m256d v_one = _mm256_set1_pd(1.0);
        const __m256d v_clash = _mm256_set1_pd(p.clash_scale);
        const __m256d v_neg_kappa = _mm256_set1_pd(-p.kappa_invA);

        __m256d v_elj = _mm256_setzero_pd();
        __m256d v_eelec = _mm256_setzero_pd();
        __m256d v_elj2 = _mm256_setzero_pd();
        __m256d v_eelec2 = _mm256_setzero_pd();

        for (; a + 7 < M; a += 8) {
            // Stream 0 (a .. a+3)
            const __m256d dx0 = _mm256_sub_pd(v_lx, _mm256_loadu_pd(rx + a));
            const __m256d dy0 = _mm256_sub_pd(v_ly, _mm256_loadu_pd(ry + a));
            const __m256d dz0 = _mm256_sub_pd(v_lz, _mm256_loadu_pd(rz + a));
            const __m256d r2_0 = _mm256_fmadd_pd(dz0, dz0, _mm256_fmadd_pd(dy0, dy0, _mm256_mul_pd(dx0, dx0)));
            const __m256d mask0 = _mm256_cmp_pd(r2_0, v_rc2, _CMP_LT_OQ);

            // Stream 1 (a+4 .. a+7)
            const __m256d dx1 = _mm256_sub_pd(v_lx, _mm256_loadu_pd(rx + a + 4));
            const __m256d dy1 = _mm256_sub_pd(v_ly, _mm256_loadu_pd(ry + a + 4));
            const __m256d dz1 = _mm256_sub_pd(v_lz, _mm256_loadu_pd(rz + a + 4));
            const __m256d r2_1 = _mm256_fmadd_pd(dz1, dz1, _mm256_fmadd_pd(dy1, dy1, _mm256_mul_pd(dx1, dx1)));
            const __m256d mask1 = _mm256_cmp_pd(r2_1, v_rc2, _CMP_LT_OQ);

            const int m0 = _mm256_movemask_pd(mask0);
            const int m1 = _mm256_movemask_pd(mask1);
            if ((m0 | m1) == 0) {
                continue;
            }

            const __m256d r0 = _mm256_sqrt_pd(_mm256_blendv_pd(v_rc2, r2_0, mask0));
            const __m256d r1 = _mm256_sqrt_pd(_mm256_blendv_pd(v_rc2, r2_1, mask1));
            const __m256d r_eff0 = _mm256_max_pd(r0, v_half);
            const __m256d r_eff1 = _mm256_max_pd(r1, v_half);
            const __m256d inv_r0 = _mm256_div_pd(v_one, r_eff0);
            const __m256d inv_r1 = _mm256_div_pd(v_one, r_eff1);

            const __m256d sig0 = _mm256_mul_pd(v_half, _mm256_add_pd(v_lsig, _mm256_loadu_pd(rsig + a)));
            const __m256d sig1 = _mm256_mul_pd(v_half, _mm256_add_pd(v_lsig, _mm256_loadu_pd(rsig + a + 4)));

            const int cl0 = _mm256_movemask_pd(_mm256_and_pd(mask0, _mm256_cmp_pd(r0, _mm256_mul_pd(v_clash, sig0), _CMP_LT_OQ)));
            const int cl1 = _mm256_movemask_pd(_mm256_and_pd(mask1, _mm256_cmp_pd(r1, _mm256_mul_pd(v_clash, sig1), _CMP_LT_OQ)));
            if ((cl0 | cl1) != 0) {
                clashes += __builtin_popcount(static_cast<unsigned int>((cl1 << 4) | cl0));
            }

            const __m256d sr0 = _mm256_mul_pd(sig0, inv_r0);
            const __m256d sr1 = _mm256_mul_pd(sig1, inv_r1);
            const __m256d sr2_0 = _mm256_mul_pd(sr0, sr0);
            const __m256d sr2_1 = _mm256_mul_pd(sr1, sr1);
            const __m256d sr6_0 = _mm256_mul_pd(_mm256_mul_pd(sr2_0, sr2_0), sr2_0);
            const __m256d sr6_1 = _mm256_mul_pd(_mm256_mul_pd(sr2_1, sr2_1), sr2_1);
            const __m256d sr12_0 = _mm256_mul_pd(sr6_0, sr6_0);
            const __m256d sr12_1 = _mm256_mul_pd(sr6_1, sr6_1);

            const __m256d eps4_0 = _mm256_mul_pd(v_lseps4, _mm256_loadu_pd(rseps + a));
            const __m256d eps4_1 = _mm256_mul_pd(v_lseps4, _mm256_loadu_pd(rseps + a + 4));
            v_elj = _mm256_add_pd(v_elj, _mm256_and_pd(_mm256_mul_pd(eps4_0, _mm256_sub_pd(sr12_0, sr6_0)), mask0));
            v_elj2 = _mm256_add_pd(v_elj2, _mm256_and_pd(_mm256_mul_pd(eps4_1, _mm256_sub_pd(sr12_1, sr6_1)), mask1));

            if (lcq != 0.0) {
                const __m256d qq0 = _mm256_mul_pd(v_lcq, _mm256_loadu_pd(rq + a));
                const __m256d qq1 = _mm256_mul_pd(v_lcq, _mm256_loadu_pd(rq + a + 4));
                const __m256d exp0 = v2::exp_pd_avx2(_mm256_mul_pd(v_neg_kappa, r_eff0));
                const __m256d exp1 = v2::exp_pd_avx2(_mm256_mul_pd(v_neg_kappa, r_eff1));
                v_eelec = _mm256_add_pd(v_eelec, _mm256_and_pd(_mm256_mul_pd(qq0, _mm256_mul_pd(exp0, inv_r0)), mask0));
                v_eelec2 = _mm256_add_pd(v_eelec2, _mm256_and_pd(_mm256_mul_pd(qq1, _mm256_mul_pd(exp1, inv_r1)), mask1));
            }
        }

        for (; a + 3 < M; a += 4) {
            const __m256d dx = _mm256_sub_pd(v_lx, _mm256_loadu_pd(rx + a));
            const __m256d dy = _mm256_sub_pd(v_ly, _mm256_loadu_pd(ry + a));
            const __m256d dz = _mm256_sub_pd(v_lz, _mm256_loadu_pd(rz + a));
            const __m256d r2 = _mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx)));
            const __m256d mask_rc = _mm256_cmp_pd(r2, v_rc2, _CMP_LT_OQ);
            if (_mm256_movemask_pd(mask_rc) == 0) {
                continue;
            }

            const __m256d r = _mm256_sqrt_pd(_mm256_blendv_pd(v_rc2, r2, mask_rc));
            const __m256d sig_ab = _mm256_mul_pd(v_half, _mm256_add_pd(v_lsig, _mm256_loadu_pd(rsig + a)));
            const __m256d mask_cl = _mm256_and_pd(mask_rc, _mm256_cmp_pd(r, _mm256_mul_pd(v_clash, sig_ab), _CMP_LT_OQ));
            const int cl_bits = _mm256_movemask_pd(mask_cl);
            if (cl_bits != 0) {
                clashes += __builtin_popcount(static_cast<unsigned int>(cl_bits));
            }

            const __m256d r_eff = _mm256_max_pd(r, v_half);
            const __m256d inv_r = _mm256_div_pd(v_one, r_eff);
            const __m256d sr = _mm256_mul_pd(sig_ab, inv_r);
            const __m256d sr2 = _mm256_mul_pd(sr, sr);
            const __m256d sr6 = _mm256_mul_pd(_mm256_mul_pd(sr2, sr2), sr2);
            const __m256d sr12 = _mm256_mul_pd(sr6, sr6);
            const __m256d eps4 = _mm256_mul_pd(v_lseps4, _mm256_loadu_pd(rseps + a));
            const __m256d lj = _mm256_and_pd(_mm256_mul_pd(eps4, _mm256_sub_pd(sr12, sr6)), mask_rc);
            v_elj = _mm256_add_pd(v_elj, lj);

            if (lcq != 0.0) {
                const __m256d qq = _mm256_mul_pd(v_lcq, _mm256_loadu_pd(rq + a));
                const __m256d exp_kr = v2::exp_pd_avx2(_mm256_mul_pd(v_neg_kappa, r_eff));
                const __m256d elec = _mm256_and_pd(_mm256_mul_pd(qq, _mm256_mul_pd(exp_kr, inv_r)), mask_rc);
                v_eelec = _mm256_add_pd(v_eelec, elec);
            }
        }

        e_lj += v2::hsum256_pd(_mm256_add_pd(v_elj, v_elj2));
        e_elec += v2::hsum256_pd(_mm256_add_pd(v_eelec, v_eelec2));
#endif

        for (; a < M; ++a) {
            const double dx = lx - rx[a];
            const double dy = ly - ry[a];
            const double dz = lz - rz[a];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 >= rc2) continue;
            const double r = std::sqrt(r2);
            const double sig_ab = 0.5 * (lsig + rsig[a]);
            if (r < p.clash_scale * sig_ab) ++clashes;
            const double r_eff = std::max(r, 0.5);
            const double inv_r = 1.0 / r_eff;
            const double sr = sig_ab * inv_r;
            const double sr2 = sr * sr;
            const double sr6 = sr2 * sr2 * sr2;
            const double sr12 = sr6 * sr6;
            e_lj += 4.0 * (lseps * rseps[a]) * (sr12 - sr6);
            if (lcq != 0.0 && rq[a] != 0.0) {
                e_elec += (lcq * rq[a]) * std::exp(-p.kappa_invA * r_eff) * inv_r;
            }
        }

        // Compact H-bond loop only over complementary polar receptor atoms (~24-37 atoms)
        if (lhb == 1 || lhb == 2) {
            const auto& hx_vec = (lhb == 1) ? rec.acc_x : rec.don_x;
            const auto& hy_vec = (lhb == 1) ? rec.acc_y : rec.don_y;
            const auto& hz_vec = (lhb == 1) ? rec.acc_z : rec.don_z;
            const std::size_t nhb = hx_vec.size();
            const double* __restrict__ hx = hx_vec.data();
            const double* __restrict__ hy = hy_vec.data();
            const double* __restrict__ hz = hz_vec.data();

            std::size_t h = 0;
#if defined(__AVX2__) && defined(__FMA__)
            const __m256d v_hb_r0 = _mm256_set1_pd(p.hb_r0_A);
            const __m256d v_neg_inv2s2 = _mm256_set1_pd(-inv_2hb_sig2);
            const __m256d v_neg_hb_depth = _mm256_set1_pd(-p.hb_depth_kcal);
            __m256d v_ehb = _mm256_setzero_pd();

            for (; h + 3 < nhb; h += 4) {
                const __m256d dx = _mm256_sub_pd(v_lx, _mm256_loadu_pd(hx + h));
                const __m256d dy = _mm256_sub_pd(v_ly, _mm256_loadu_pd(hy + h));
                const __m256d dz = _mm256_sub_pd(v_lz, _mm256_loadu_pd(hz + h));
                const __m256d r2 = _mm256_fmadd_pd(dz, dz, _mm256_fmadd_pd(dy, dy, _mm256_mul_pd(dx, dx)));
                const __m256d mask_rc = _mm256_cmp_pd(r2, v_rc2, _CMP_LT_OQ);
                if (_mm256_movemask_pd(mask_rc) == 0) continue;
                const __m256d r = _mm256_sqrt_pd(_mm256_blendv_pd(v_rc2, r2, mask_rc));
                const __m256d r_eff = _mm256_max_pd(r, v_half);
                const __m256d dr = _mm256_sub_pd(r_eff, v_hb_r0);
                const __m256d g_hb = v2::exp_pd_avx2(_mm256_mul_pd(v_neg_inv2s2, _mm256_mul_pd(dr, dr)));
                v_ehb = _mm256_add_pd(v_ehb, _mm256_and_pd(_mm256_mul_pd(v_neg_hb_depth, g_hb), mask_rc));
            }
            e_hb += v2::hsum256_pd(v_ehb);
#endif
            for (; h < nhb; ++h) {
                const double dx = lx - hx[h];
                const double dy = ly - hy[h];
                const double dz = lz - hz[h];
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 >= rc2) continue;
                const double r_eff = std::max(std::sqrt(r2), 0.5);
                const double dr = r_eff - p.hb_r0_A;
                e_hb -= p.hb_depth_kcal * std::exp(-dr * dr * inv_2hb_sig2);
            }
        }
    }

    out.e_lj_kcal = e_lj;
    out.e_elec_kcal = e_elec;
    out.e_hbond_kcal = e_hb;
    out.clash_count = clashes;
    out.delta_G_kcal = e_lj + e_elec + e_hb + p.tors_kcal_per_rot * static_cast<double>(lig_rotb);
    return out;
}

inline DockAtoms build_protein_pocket_256(uint64_t seed = 9001) {
    DockAtoms rec;
    rec.resize(256);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> jit(-0.30, 0.30);

    constexpr double golden_angle = 2.39996322972865332;
    for (std::size_t i = 0; i < 256; ++i) {
        const double t = (static_cast<double>(i) + 0.5) / 256.0;
        const double z_unit = 1.0 - 2.0 * t;
        const double r_xy = std::sqrt(std::max(0.0, 1.0 - z_unit * z_unit));
        const double theta = golden_angle * static_cast<double>(i);

        const double rad = (i % 2 == 0) ? 6.60 : 9.30;
        rec.x[i] = rad * r_xy * std::cos(theta) + jit(rng);
        rec.y[i] = rad * r_xy * std::sin(theta) + jit(rng);
        rec.z[i] = (rad * 0.90) * z_unit + jit(rng);

        if (i % 7 == 0) {
            rec.q[i] = -0.38;
            rec.sigma[i] = 3.15;
            rec.epsilon[i] = 0.16;
            rec.hb_type[i] = 2;
        } else if (i % 11 == 0) {
            rec.q[i] = 0.32;
            rec.sigma[i] = 3.25;
            rec.epsilon[i] = 0.14;
            rec.hb_type[i] = 1;
        } else {
            rec.q[i] = (i % 3 == 0) ? 0.08 : -0.06;
            rec.sigma[i] = 3.55;
            rec.epsilon[i] = 0.12;
            rec.hb_type[i] = 0;
        }
    }
    return rec;
}

struct LigandCandidate {
    int id = 0;
    std::string scaffold;
    DockAtoms atoms;
    ADMETProps admet;
    DockScore score;
    double qed = 0.0;
    bool feasible = false;
    bool oracle_verified = false;
};

struct DockingCampaignResult {
    std::size_t receptor_atoms = 256;
    std::size_t num_candidates = 0;
    std::size_t feasible_count = 0;
    double scalar_ms = 0.0;
    double avx2_omp_ms = 0.0;
    double speedup_x = 0.0;
    double max_deltaG_err_kcal = 0.0;
    LigandCandidate best_affinity;
    LigandCandidate best_qed;
    std::vector<LigandCandidate> pareto_frontier;
    std::vector<LigandCandidate> all_candidates;
    bool all_pareto_verified = false;
};

inline std::vector<LigandCandidate> generate_ligand_library(std::size_t num_candidates, uint64_t seed = 202602) {
    static const char* SCAFFOLDS[4] = {
        "aminopyrimidine", "spiro_indoline", "fluoro_quinazoline", "macrocycle_lactam"
    };
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_real_distribution<double> u_ang(0.0, 2.0 * 3.14159265358979323846);
    std::uniform_real_distribution<double> u_trans(-0.70, 0.70);

    std::vector<LigandCandidate> lib(num_candidates);
    for (std::size_t c = 0; c < num_candidates; ++c) {
        LigandCandidate& cand = lib[c];
        cand.id = static_cast<int>(c);
        cand.scaffold = SCAFFOLDS[c % 4];

        const double size_factor = u01(rng);
        const std::size_t n_atoms = 16 + static_cast<std::size_t>(std::round(size_factor * 12.0));
        cand.atoms.resize(n_atoms);

        cand.admet.MW = 240.0 + size_factor * 290.0 + (u01(rng) - 0.5) * 35.0;
        cand.admet.LogP = 1.2 + size_factor * 4.2 + (u01(rng) - 0.5) * 0.9;
        cand.admet.HBD = 1 + static_cast<int>(std::floor(u01(rng) * (2.5 + 3.2 * size_factor)));
        cand.admet.HBA = 2 + static_cast<int>(std::floor(u01(rng) * (4.0 + 5.5 * size_factor)));
        cand.admet.TPSA = 42.0 + 14.0 * cand.admet.HBD + 9.0 * cand.admet.HBA + (u01(rng) - 0.5) * 14.0;
        cand.admet.RotB = 1 + static_cast<int>(std::floor(u01(rng) * (3.0 + 5.0 * size_factor)));
        cand.qed = oracle_v2::compute_qed_score(cand.admet);

        const double a1 = u_ang(rng), a2 = u_ang(rng), a3 = u_ang(rng);
        const double c1 = std::cos(a1), s1 = std::sin(a1);
        const double c2 = std::cos(a2), s2 = std::sin(a2);
        const double c3 = std::cos(a3), s3 = std::sin(a3);
        const double tx = u_trans(rng), ty = u_trans(rng), tz = u_trans(rng);

        const double lig_rad = 1.90 + 1.15 * size_factor;
        int donors_left = cand.admet.HBD;
        int acc_left = cand.admet.HBA;

        for (std::size_t k = 0; k < n_atoms; ++k) {
            const double fk = (static_cast<double>(k) + 0.5) / static_cast<double>(n_atoms);
            const double phi = 2.39996322972865332 * static_cast<double>(k);
            const double zz = 1.0 - 2.0 * fk;
            const double rr = std::sqrt(std::max(0.0, 1.0 - zz * zz));
            const double shell = lig_rad * (0.55 + 0.45 * std::sqrt(fk));
            const double lx0 = shell * rr * std::cos(phi);
            const double ly0 = shell * rr * std::sin(phi);
            const double lz0 = shell * zz * 0.85;

            const double x1 = c1 * lx0 - s1 * ly0;
            const double y1 = s1 * lx0 + c1 * ly0;
            const double z1 = lz0;
            const double x2 = c2 * x1 + s2 * z1;
            const double y2 = y1;
            const double z2 = -s2 * x1 + c2 * z1;
            cand.atoms.x[k] = c3 * x2 - s3 * y2 + tx;
            cand.atoms.y[k] = s3 * x2 + c3 * y2 + ty;
            cand.atoms.z[k] = z2 + tz;

            if (donors_left > 0 && k % 3 == 0) {
                cand.atoms.q[k] = 0.30;
                cand.atoms.sigma[k] = 3.15;
                cand.atoms.epsilon[k] = 0.14;
                cand.atoms.hb_type[k] = 1;
                --donors_left;
            } else if (acc_left > 0 && k % 3 == 1) {
                cand.atoms.q[k] = -0.34;
                cand.atoms.sigma[k] = 3.10;
                cand.atoms.epsilon[k] = 0.15;
                cand.atoms.hb_type[k] = 2;
                --acc_left;
            } else {
                cand.atoms.q[k] = (k % 2 == 0) ? 0.06 : -0.05;
                cand.atoms.sigma[k] = 3.45;
                cand.atoms.epsilon[k] = 0.13;
                cand.atoms.hb_type[k] = 0;
            }
        }
    }
    return lib;
}

inline DockingCampaignResult run_docking_admet_campaign(std::size_t num_candidates = 2048) {
    using Clock = std::chrono::steady_clock;
    DockingCampaignResult res{};
    res.num_candidates = num_candidates;

    const DockingParams dp{};
    const DockAtoms receptor = build_protein_pocket_256(9001);
    const ReceptorPrepared rec_prep = ReceptorPrepared::from_atoms(receptor);
    auto lib = generate_ligand_library(num_candidates, 202602);

    // 1. Scalar FP64 baseline screening (exact oracle reference)
    std::vector<DockScore> scalar_scores(num_candidates);
    const auto ts0 = Clock::now();
    for (std::size_t i = 0; i < num_candidates; ++i) {
        scalar_scores[i] = oracle_v2::compute_docking_reference(receptor, lib[i].atoms, lib[i].admet.RotB, dp);
    }
    const auto ts1 = Clock::now();
    res.scalar_ms = std::chrono::duration<double, std::milli>(ts1 - ts0).count();

    // 2. AVX2+FMA+OpenMP screening across all candidates (single parallel region)
    const int reps = (num_candidates >= 512) ? 4 : 1;
    // Warmup
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t i = 0; i < num_candidates; ++i) {
        lib[i].score = score_ligand_avx2(rec_prep, lib[i].atoms, lib[i].admet.RotB, dp);
    }
    const auto tv0 = Clock::now();
#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        for (int r = 0; r < reps; ++r) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (std::size_t i = 0; i < num_candidates; ++i) {
                lib[i].score = score_ligand_avx2(rec_prep, lib[i].atoms, lib[i].admet.RotB, dp);
            }
        }
    }
    const auto tv1 = Clock::now();
    res.avx2_omp_ms = std::chrono::duration<double, std::milli>(tv1 - tv0).count() / static_cast<double>(reps);
    res.speedup_x = res.scalar_ms / std::max(1e-9, res.avx2_omp_ms);

    // 3. Verify exact FP64 binding-energy match vs scalar oracle & check ADMET feasibility
    double max_dg_err = 0.0;
    std::vector<std::size_t> feasible_idx;
    for (std::size_t i = 0; i < num_candidates; ++i) {
        max_dg_err = std::max(max_dg_err, std::abs(lib[i].score.delta_G_kcal - scalar_scores[i].delta_G_kcal));
        const bool admet_ok = (lib[i].admet.MW <= 500.0) &&
                              (lib[i].admet.LogP <= 5.0) &&
                              (lib[i].admet.HBD <= 5) &&
                              (lib[i].admet.HBA <= 10) &&
                              (lib[i].admet.TPSA <= 140.0) &&
                              (lib[i].score.clash_count == 0) &&
                              (lib[i].score.delta_G_kcal < 0.0);
        lib[i].feasible = admet_ok;
        if (admet_ok) {
            feasible_idx.push_back(i);
        }
    }
    res.max_deltaG_err_kcal = max_dg_err;
    res.feasible_count = feasible_idx.size();

    // 4. Extract Pareto frontier: minimize Delta G (stronger binding) & maximize QED
    std::vector<LigandCandidate> front;
    for (std::size_t idx_a : feasible_idx) {
        const auto& a = lib[idx_a];
        bool dominated = false;
        for (std::size_t idx_b : feasible_idx) {
            if (idx_a == idx_b) continue;
            const auto& b = lib[idx_b];
            const bool better_or_eq = (b.score.delta_G_kcal <= a.score.delta_G_kcal) && (b.qed >= a.qed);
            const bool strictly_better = (b.score.delta_G_kcal < a.score.delta_G_kcal) || (b.qed > a.qed);
            if (better_or_eq && strictly_better) {
                dominated = true;
                break;
            }
        }
        if (!dominated) {
            front.push_back(a);
        }
    }

    std::sort(front.begin(), front.end(), [](const LigandCandidate& a, const LigandCandidate& b) {
        return a.score.delta_G_kcal < b.score.delta_G_kcal;
    });

    // 5. Independently verify every Pareto frontier hit with the frozen v2 oracle
    bool all_ok = !front.empty();
    for (auto& pt : front) {
        const DockingVerifyReport rep = oracle_v2::verify_docking_candidate(
            receptor, pt.atoms, pt.admet, pt.score.delta_G_kcal, pt.qed, dp);
        pt.oracle_verified = rep.passed;
        if (!rep.passed) {
            all_ok = false;
        }
    }

    res.pareto_frontier = front;
    res.all_pareto_verified = all_ok;
    if (!front.empty()) {
        res.best_affinity = front.front();
        res.best_qed = front.back();
    }
    res.all_candidates = std::move(lib);
    return res;
}

} // namespace northstar::mat::v6
