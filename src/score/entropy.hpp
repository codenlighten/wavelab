#pragma once
//
// Energy-distribution entropy + concentration scores (overview §23, §24, §25).
//
//   p_x      = E(x) / Σ E(x)
//   H_E      = -Σ p_x log p_x                    Shannon entropy of energy
//   S_focus  = 1 - H_E / log(M)                  normalized focus score
//   C_hotspot = E(Ω_hot) / E(Ω_full)             energy fraction in pocket region
//   O_ligand  = E_empty(Ω_L) / E_empty(Ω_full)   importance of ligand-occupied region
//
// All operate on energy-density fields (built from `energy_density_field_2d`
// etc. in energy.hpp). They are dim-generic in spirit; the implementations
// here are 2D-first to match the active engine path.
//

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"
#include "score/energy.hpp"

#include <algorithm>
#include <cmath>

namespace wavelab {

// ----------------------------------------------------------------------
// Shannon entropy of normalized energy distribution. Dim-generic: only
// uses linear .size()/.data() access, so the same code handles D=1/2/3.
// ----------------------------------------------------------------------
template <int D>
inline Real energy_entropy(Field<Real, D> const& e) noexcept {
    Index const n = e.size();
    Accum total = 0.0;
    Real const* p = e.data();

    #pragma omp parallel for reduction(+:total) schedule(static)
    for (Index k = 0; k < n; ++k) total += static_cast<Accum>(p[k]);
    if (total <= 0.0) return 0.0_r;

    Accum H = 0.0;
    Accum const inv_total = 1.0 / total;
    #pragma omp parallel for reduction(+:H) schedule(static)
    for (Index k = 0; k < n; ++k) {
        Accum const px = static_cast<Accum>(p[k]) * inv_total;
        if (px > 1e-30) {
            H -= px * std::log(px);
        }
    }
    return static_cast<Real>(H);
}

// Normalized "focus" score: 1 when all energy is in one cell (delta),
// 0 when uniformly distributed (entropy = log(M)).
template <int D>
inline Real focus_score(Field<Real, D> const& e) noexcept {
    Real const H = energy_entropy<D>(e);
    Real const log_M = std::log(static_cast<Real>(e.size()));
    if (log_M <= 0.0_r) return 0.0_r;
    return 1.0_r - H / log_M;
}

// ----------------------------------------------------------------------
// Hotspot concentration (§24): fraction of energy inside Ω_hot ⊂ Ω.
// `mask` is a binary 0/1 field over the same grid as `e`; cells where
// mask > 0 belong to Ω_hot. Dim-generic.
// ----------------------------------------------------------------------
template <int D>
inline Real hotspot_concentration(Field<Real, D> const& e,
                                  Field<Real, D> const& mask) noexcept {
    Index const n = e.size();
    Real const* pe = e.data();
    Real const* pm = mask.data();

    Accum sum_in  = 0.0;
    Accum sum_all = 0.0;
    #pragma omp parallel for reduction(+:sum_in,sum_all) schedule(static)
    for (Index k = 0; k < n; ++k) {
        sum_all += static_cast<Accum>(pe[k]);
        if (pm[k] > 0.0_r) sum_in += static_cast<Accum>(pe[k]);
    }
    if (sum_all <= 0.0) return 0.0_r;
    return static_cast<Real>(sum_in / sum_all);
}

// Rectangular region overload (Phase 2-style probe boxes).
inline Real hotspot_concentration_region(Field<Real, 2> const& e,
                                         IVec<2> lo, IVec<2> hi) noexcept {
    auto const& g = e.grid();
    Index const nx = g.shape[0];
    Index const ny = g.shape[1];
    Accum sum_in  = 0.0;
    Accum sum_all = 0.0;
    #pragma omp parallel for reduction(+:sum_in,sum_all) collapse(2) schedule(static)
    for (Index i = 0; i < nx; ++i) {
        for (Index j = 0; j < ny; ++j) {
            Accum const v = static_cast<Accum>(e(i, j));
            sum_all += v;
            if (i >= lo[0] && i <= hi[0] && j >= lo[1] && j <= hi[1]) sum_in += v;
        }
    }
    if (sum_all <= 0.0) return 0.0_r;
    return static_cast<Real>(sum_in / sum_all);
}

// ----------------------------------------------------------------------
// Ligand occlusion (§25): fraction of EMPTY-pocket energy that resides
// in the region the ligand would occupy. High value = ligand is
// blocking important wave pathways. Dim-generic.
// ----------------------------------------------------------------------
template <int D>
inline Real ligand_occlusion(Field<Real, D> const& e_empty,
                             Field<Real, D> const& ligand_mask) noexcept {
    return hotspot_concentration<D>(e_empty, ligand_mask);
}

} // namespace wavelab
