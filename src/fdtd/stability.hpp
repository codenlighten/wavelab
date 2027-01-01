#pragma once
//
// Courant–Friedrichs–Lewy stability helpers (overview §3).
//
//     Δt ≤ Δx / (c √D)
//
// For heterogeneous media (Phase 2+), the bound must be enforced against
// max(c(x)), since the wave speed varies cell-to-cell. Phase 1 assumes
// uniform c.
//

#include "core/grid.hpp"
#include "core/types.hpp"

#include <cmath>
#include <cstddef>
#include <limits>

namespace wavelab {

using namespace wavelab::literals;

template <int D>
constexpr Real cfl_dt_max(Grid<D> const& grid, Real c_max) noexcept {
    Real const h = grid.min_spacing();
    Real const root_d = std::sqrt(static_cast<Real>(D));
    return h / (c_max * root_d);
}

// λ = c·Δt / Δx (Courant number, the dimensionless quantity that appears
// in the discrete stencil). Should satisfy λ ≤ 1/√D for stability.
template <int D>
constexpr Real courant_number(Real c, Real dt, Real dx) noexcept {
    (void)c; (void)dt; (void)dx;
    return c * dt / dx;
}

// True if (c, dt, grid) satisfies the UNDAMPED CFL bound with a safety
// margin. Prefer damped_cfl_satisfied() whenever the medium has any
// damping: this bound is not sufficient there. See below.
template <int D>
constexpr bool cfl_satisfied(Grid<D> const& grid, Real c_max, Real dt,
                             Real safety = 0.999_r) noexcept {
    return dt <= safety * cfl_dt_max<D>(grid, c_max);
}

// ----------------------------------------------------------------------
// Damped stability bound.
//
// The solver advances the damped wave equation u_tt + alpha u_t = c^2 Lu
// with a first-order backward difference on the damping term:
//
//     u^{n+1} = (2 - B) u^n - (1 - B) u^{n-1} + c^2 dt^2 L u^n,  B = alpha*dt
//
// Von Neumann with u^n = g^n e^{ikx} and Lambda = c^2 dt^2 * |L eigenvalue|
// gives the amplification polynomial
//
//     g^2 - (2 - B - Lambda) g + (1 - B) = 0
//
// whose Jury conditions for both roots in the closed unit disk are
//
//     B < 2        and        Lambda < 4 - 2B
//
// So DAMPING TIGHTENS THE BOUND: at alpha = 0 this is the familiar
// Lambda < 4, i.e. dt <= h/(c sqrt(D)), but every unit of alpha*dt costs
// two units of the Laplacian budget. A CFL check that ignores alpha is
// therefore not sufficient, and the gap is reachable in practice -- with
// PmlSpec's default alpha_max_factor = 4, a 1D run diverges from about
// 0.45 * cfl_dt_max while the undamped check happily accepts up to
// 0.999. Verified against the solver in bench/RESULTS_PHASE9_DAMPING.md.
//
// Writing A = 4 c^2 sum_d (1/h_d^2) for the worst-case Laplacian
// eigenvalue, Lambda < 4 - 2 alpha dt becomes A dt^2 + 2 alpha dt - 4 < 0,
// whose positive root is the bound returned here:
//
//     dt_max = (sqrt(alpha^2 + 4A) - alpha) / A
//
// At alpha = 0 that reduces to 2/sqrt(A) = h/(c sqrt(D)) exactly, so this
// is a strict generalization of cfl_dt_max.
// ----------------------------------------------------------------------
template <int D>
inline Real damped_dt_max(Grid<D> const& grid, Real c_max,
                          Real alpha_max) noexcept {
    // Sum 1/h_d^2 over axes rather than using min_spacing()/sqrt(D): on an
    // anisotropic grid the per-axis sum is the correct eigenvalue bound.
    Real inv_h2_sum = Real{0};
    for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
        Real const h = grid.spacing[d];
        inv_h2_sum += Real{1} / (h * h);
    }
    Real const A = Real{4} * c_max * c_max * inv_h2_sum;
    if (A <= Real{0}) return std::numeric_limits<Real>::infinity();
    if (alpha_max <= Real{0}) return Real{2} / std::sqrt(A);
    return (std::sqrt(alpha_max * alpha_max + Real{4} * A) - alpha_max) / A;
}

// True if (c, alpha, dt, grid) satisfies the damped stability bound.
// Also enforces B = alpha*dt < 2, which the dt bound above does not imply
// on its own when A is tiny (a very coarse grid with strong damping).
template <int D>
inline bool damped_cfl_satisfied(Grid<D> const& grid, Real c_max,
                                 Real alpha_max, Real dt,
                                 Real safety = 0.999_r) noexcept {
    if (alpha_max > Real{0} && alpha_max * dt >= Real{2} * safety) {
        return false;
    }
    return dt <= safety * damped_dt_max<D>(grid, c_max, alpha_max);
}

} // namespace wavelab
