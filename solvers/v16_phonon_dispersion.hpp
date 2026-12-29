#pragma once

#include "../oracle/mat_v6_oracle.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace northstar::mat::v16 {

using oracle_v6::PhononCrystalParams;
using oracle_v6::PhononDispersionResult;
using oracle_v6::PhononQPoint;

// Standard crystal suite:
//   0: 1D Monatomic Ar
//   1: 1D Diatomic NaCl (m_Na = 22.98977 amu, m_Cl = 35.453 amu)
//   2: 1D Diatomic LiCl (m_Li = 6.941 amu, m_Cl = 35.453 amu)
inline std::vector<PhononCrystalParams> build_phonon_crystal_suite() {
    std::vector<PhononCrystalParams> suite;

    PhononCrystalParams ar{};
    ar.name = "Monatomic-Ar";
    ar.is_diatomic = false;
    ar.m1_amu = 39.948;
    ar.m2_amu = 39.948;
    ar.spring_K_N_m = 1.15;
    ar.lattice_a_A = 3.76;
    suite.push_back(ar);

    PhononCrystalParams nacl{};
    nacl.name = "Diatomic-NaCl";
    nacl.is_diatomic = true;
    nacl.m1_amu = 22.98977;
    nacl.m2_amu = 35.453;
    nacl.spring_K_N_m = 18.0;
    nacl.lattice_a_A = 5.64;
    suite.push_back(nacl);

    PhononCrystalParams licl{};
    licl.name = "Diatomic-LiCl";
    licl.is_diatomic = true;
    licl.m1_amu = 6.941;
    licl.m2_amu = 35.453;
    licl.spring_K_N_m = 16.0;
    licl.lattice_a_A = 5.14;
    suite.push_back(licl);

    return suite;
}

// Cancellation-free exact 2x2 Hermitian eigensolver
inline void solve_hermitian_2x2(double a,
                                std::complex<double> b,
                                double d,
                                double& lam0,
                                double& lam1,
                                std::vector<std::complex<double>>& e0,
                                std::vector<std::complex<double>>& e1) {
    const double half_tr = 0.5 * (a + d);
    const double half_diff = 0.5 * (a - d);
    const double abs_b = std::abs(b);
    const double r = std::hypot(half_diff, abs_b);

    lam0 = half_tr - r;
    lam1 = half_tr + r;
    if (std::abs(lam0) < 1e-13 * std::max(1.0, std::abs(lam1))) {
        lam0 = 0.0;
    }

    e0.resize(2);
    e1.resize(2);

    if (abs_b <= 1e-15 * std::max(1.0, r)) {
        if (a <= d) {
            e0[0] = std::complex<double>(1.0, 0.0);
            e0[1] = std::complex<double>(0.0, 0.0);
            e1[0] = std::complex<double>(0.0, 0.0);
            e1[1] = std::complex<double>(1.0, 0.0);
        } else {
            e0[0] = std::complex<double>(0.0, 0.0);
            e0[1] = std::complex<double>(1.0, 0.0);
            e1[0] = std::complex<double>(1.0, 0.0);
            e1[1] = std::complex<double>(0.0, 0.0);
        }
        return;
    }

    if (half_diff >= 0.0) {
        const double t = r + half_diff;
        const double inv_norm = 1.0 / std::hypot(t, abs_b);
        e1[0] = std::complex<double>(t * inv_norm, 0.0);
        e1[1] = std::conj(b) * inv_norm;
        e0[0] = -b * inv_norm;
        e0[1] = std::complex<double>(t * inv_norm, 0.0);
    } else {
        const double t = r - half_diff;
        const double inv_norm = 1.0 / std::hypot(t, abs_b);
        e1[0] = b * inv_norm;
        e1[1] = std::complex<double>(t * inv_norm, 0.0);
        e0[0] = std::complex<double>(t * inv_norm, 0.0);
        e0[1] = -std::conj(b) * inv_norm;
    }
}

inline PhononDispersionResult solve_phonon_dispersion(const PhononCrystalParams& p,
                                                      std::size_t n_qpts = 65) {
    PhononDispersionResult res{};
    if (n_qpts < 2) {
        n_qpts = 2;
    }
    const double q_max = oracle_v6::PI / p.lattice_a_A;
    res.points.reserve(n_qpts);

    for (std::size_t iq = 0; iq < n_qpts; ++iq) {
        const double frac = static_cast<double>(iq) / static_cast<double>(n_qpts - 1);
        const double q = frac * q_max;
        const auto D = oracle_v6::build_dynamical_matrix(p, q);

        PhononQPoint pt{};
        pt.q_inv_A = q;

        if (!p.is_diatomic) {
            double w2 = D[0][0].real();
            if (std::abs(w2) < 1e-14) {
                w2 = 0.0;
            }
            pt.omega2_rad_ps2 = {w2};
            pt.omega_rad_ps = {std::sqrt(std::max(0.0, w2))};
            pt.eigenvectors = {{std::complex<double>(1.0, 0.0)}};
        } else {
            double lam0 = 0.0;
            double lam1 = 0.0;
            std::vector<std::complex<double>> e0;
            std::vector<std::complex<double>> e1;
            solve_hermitian_2x2(D[0][0].real(), D[0][1], D[1][1].real(), lam0, lam1, e0, e1);

            pt.omega2_rad_ps2 = {lam0, lam1};
            pt.omega_rad_ps = {std::sqrt(std::max(0.0, lam0)), std::sqrt(std::max(0.0, lam1))};
            pt.eigenvectors = {std::move(e0), std::move(e1)};
        }

        res.points.push_back(std::move(pt));
    }

    // Zone-boundary acoustic max & optical min
    const auto& bz_edge = res.points.back();
    res.acoustic_max_rad_ps = bz_edge.omega_rad_ps[0];
    if (p.is_diatomic) {
        res.optical_min_rad_ps = bz_edge.omega_rad_ps[1];
        res.band_gap_rad_ps = res.optical_min_rad_ps - res.acoustic_max_rad_ps;
    } else {
        res.optical_min_rad_ps = res.acoustic_max_rad_ps;
        res.band_gap_rad_ps = 0.0;
    }

    // Exact Born-Huang long-wavelength acoustic sound velocity from q=0 dynamical-matrix derivatives:
    //   v_s^2 = (1/2) <e_ac | D''(0) | e_ac> - |<e_opt | D'(0) | e_ac>|^2 / omega_opt^2(0)
    // Units: sqrt((rad/ps)^2 * A^2) * 100 = m/s.
    if (!p.is_diatomic) {
        const double km = oracle_v6::force_over_mass_rad_ps2(p.spring_K_N_m, p.m1_amu);
        const double d2_00 = 2.0 * km * p.lattice_a_A * p.lattice_a_A; // D''(0)
        res.sound_velocity_m_s = std::sqrt(0.5 * d2_00) * 100.0;
    } else {
        const auto& gamma = res.points.front();
        const auto& e_ac = gamma.eigenvectors[0];
        const auto& e_opt = gamma.eigenvectors[1];
        const double w2_opt0 = gamma.omega2_rad_ps2[1];

        const double k_geo = oracle_v6::force_over_mass_rad_ps2(p.spring_K_N_m, std::sqrt(p.m1_amu * p.m2_amu));
        const double a = p.lattice_a_A;
        // D'(0) off-diagonal: d/dq[-k_geo*(1 + exp(-iqa))]|_{q=0} = +i * a * k_geo
        const std::complex<double> dp01(0.0, a * k_geo);
        const std::complex<double> dp10 = std::conj(dp01); // -i * a * k_geo
        // D''(0) off-diagonal: d^2/dq^2[-k_geo*(1 + exp(-iqa))]|_{q=0} = +a^2 * k_geo
        const std::complex<double> dpp01(a * a * k_geo, 0.0);
        const std::complex<double> dpp10 = dpp01;

        const std::complex<double> term_d2 =
            std::conj(e_ac[0]) * dpp01 * e_ac[1] + std::conj(e_ac[1]) * dpp10 * e_ac[0];
        const std::complex<double> term_d1 =
            std::conj(e_opt[0]) * dp01 * e_ac[1] + std::conj(e_opt[1]) * dp10 * e_ac[0];

        const double vs2_A2_ps2 = 0.5 * term_d2.real() - std::norm(term_d1) / w2_opt0;
        res.sound_velocity_m_s = std::sqrt(std::max(0.0, vs2_A2_ps2)) * 100.0;
    }

    // Characteristic Debye temperature from acoustic zone-boundary frequency: Theta_D = hbar * omega_ac_max / k_B
    res.debye_temp_K = (oracle_v6::HBAR_J_S * (res.acoustic_max_rad_ps * 1.0e12)) / oracle_v6::KB_J_PER_K;
    return res;
}

} // namespace northstar::mat::v16
