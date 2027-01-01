#include <doctest/doctest.h>

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"

#include <cmath>

using namespace wavelab;
using namespace wavelab::literals;

// Regression tests for the anisotropic-spacing bug.
//
// The 2D/3D stencils used grid.spacing[0] as the cell size for EVERY axis.
// On a cubic grid that is correct and the bug is invisible; on a grid with
// unequal spacing the Laplacian is wrong by (h_0/h_d)² per axis. Grid<D>
// has always accepted per-axis spacing, so the error was reachable through
// the public API.
//
// The analytic check: with u_prev == u_curr == u (steady state) and no
// damping, one step gives
//
//     u_next = 2u - u + (c dt)² ∇²u  =  u + (c dt)² ∇²u
//
// so u_next - u isolates (c dt)² ∇²u exactly.

TEST_CASE("FdtdCpuOmp<2>: Laplacian honors per-axis spacing") {
    // dy = 2 dx. A field varying only along y must see 1/dy², i.e. a
    // quarter of what the buggy code (which used dx for both axes) gave.
    Real const dx = 0.5_r;
    Real const dy = 1.0_r;
    Grid<2> g{IVec<2>{9, 9}, Vec<2>{dx, dy}, Vec<2>{0.0_r, 0.0_r}};

    Real const c = 1.0_r;
    Real const dt = 0.05_r;   // well inside CFL for both axes
    FdtdCpuOmp<2> sim(g, c, dt);

    // u = j² (varies along the y axis only) → ∂²u/∂y² = 2 exactly for the
    // 3-point stencil, so ∇²u = 2/dy².
    auto fill = [&](Field<Real, 2>& f) {
        for (Index i = 0; i < 9; ++i) {
            for (Index j = 0; j < 9; ++j) {
                f(IVec<2>{i, j}) = static_cast<Real>(j * j);
            }
        }
    };
    fill(sim.current_mut());
    fill(sim.previous_mut());

    sim.step();

    Index const i = 4, j = 4;
    Real const u0 = static_cast<Real>(j * j);
    Real const got = sim.current()(IVec<2>{i, j}) - u0;
    Real const expected = (c * dt) * (c * dt) * (Real{2} / (dy * dy));

    CHECK(static_cast<double>(got)
          == doctest::Approx(static_cast<double>(expected)).epsilon(1e-5));

    // Guard against the old behaviour specifically: using dx for the y
    // axis would have produced 4× this value (dy/dx == 2).
    Real const buggy = (c * dt) * (c * dt) * (Real{2} / (dx * dx));
    CHECK(static_cast<double>(std::fabs(got - buggy)) > 1e-6);
}

TEST_CASE("FdtdCpuOmp<3>: Laplacian honors per-axis spacing on every axis") {
    Real const hx = 0.5_r, hy = 1.0_r, hz = 2.0_r;
    Grid<3> g{IVec<3>{9, 9, 9}, Vec<3>{hx, hy, hz}, Vec<3>{0, 0, 0}};

    Real const c = 1.0_r;
    Real const dt = 0.02_r;
    FdtdCpuOmp<3> sim(g, c, dt);

    // u = i² + j² + k² → ∇²u = 2/hx² + 2/hy² + 2/hz².
    auto fill = [&](Field<Real, 3>& f) {
        for (Index i = 0; i < 9; ++i)
            for (Index j = 0; j < 9; ++j)
                for (Index k = 0; k < 9; ++k)
                    f(IVec<3>{i, j, k}) =
                        static_cast<Real>(i * i + j * j + k * k);
    };
    fill(sim.current_mut());
    fill(sim.previous_mut());

    sim.step();

    Index const i = 4, j = 4, k = 4;
    Real const u0 = static_cast<Real>(i * i + j * j + k * k);
    Real const got = sim.current()(IVec<3>{i, j, k}) - u0;
    Real const lap = Real{2} / (hx * hx) + Real{2} / (hy * hy)
                   + Real{2} / (hz * hz);
    Real const expected = (c * dt) * (c * dt) * lap;

    CHECK(static_cast<double>(got)
          == doctest::Approx(static_cast<double>(expected)).epsilon(1e-5));

    // The old code applied 1/hx² to all three axes.
    Real const buggy = (c * dt) * (c * dt) * (Real{6} / (hx * hx));
    CHECK(static_cast<double>(std::fabs(got - buggy)) > 1e-6);
}

TEST_CASE("FdtdCpuOmp<3>: cubic grid result is unchanged by the fix") {
    // Sanity: on an isotropic grid the corrected stencil must reproduce
    // the classic λ²·(Σ neighbours − 6u) form, so existing cubic-grid
    // results (every molecular run to date) are unaffected.
    Real const h = 0.7_r;
    Grid<3> g{IVec<3>{9, 9, 9}, Vec<3>{h, h, h}, Vec<3>{0, 0, 0}};
    Real const c = 1.0_r;
    Real const dt = 0.1_r;
    FdtdCpuOmp<3> sim(g, c, dt);

    auto fill = [&](Field<Real, 3>& f) {
        for (Index i = 0; i < 9; ++i)
            for (Index j = 0; j < 9; ++j)
                for (Index k = 0; k < 9; ++k)
                    f(IVec<3>{i, j, k}) =
                        static_cast<Real>(i * i + j * j + k * k);
    };
    fill(sim.current_mut());
    fill(sim.previous_mut());
    sim.step();

    Real const lam = c * dt / h;
    Real const u0 = static_cast<Real>(4 * 4 * 3);
    Real const got = sim.current()(IVec<3>{4, 4, 4}) - u0;
    // Σ neighbours − 6u for u = i²+j²+k² is exactly 6.
    Real const expected = lam * lam * Real{6};
    CHECK(static_cast<double>(got)
          == doctest::Approx(static_cast<double>(expected)).epsilon(1e-5));
}
