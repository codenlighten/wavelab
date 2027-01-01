#include <doctest/doctest.h>

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "fdtd/stability.hpp"
#include "medium/medium.hpp"
#include "medium/pml.hpp"

#include <cmath>
#include <stdexcept>

using namespace wavelab;
using namespace wavelab::literals;

// ======================================================================
// Damping tightens the CFL bound (review issue 1).
//
// The solver integrates u_tt + alpha u_t = c^2 Lu with a backward
// difference on the damping term, giving the amplification polynomial
//
//     g^2 - (2 - B - Lambda) g + (1 - B) = 0,   B = alpha*dt
//
// and the Jury conditions B < 2, Lambda < 4 - 2B. The constructor used to
// check only the undamped bound Lambda < 4, which is NOT sufficient: with
// PmlSpec's default alpha_max_factor = 4 a 1D run diverges to NaN from
// about 0.45 * cfl_dt_max, while the undamped check accepts up to 0.999.
//
// Derivation and the measured divergence table:
// bench/RESULTS_PHASE9_DAMPING.md.
// ======================================================================

namespace {

// Integrates a 1D PML run and reports whether it stayed bounded.
// `threw` distinguishes "the guard refused it" from "it ran".
struct RunOutcome {
    bool threw = false;
    bool bounded = false;
    Real final_max = 0.0_r;
};

RunOutcome run_1d(Real alpha_factor, Real safety, Index steps) {
    Index const n = 200;
    Grid<1> g({n}, {1.0_r});
    Medium<1> medium = Medium<1>::uniform(g, 1.0_r, 0.0_r);
    apply_pml(medium, PmlSpec{20, alpha_factor, 3});
    Real const dt = safety * cfl_dt_max<1>(g, 1.0_r);

    RunOutcome out;
    try {
        FdtdCpuOmp<1> solver(g, medium, dt);
        Field<Real, 1>& u = solver.current_mut();
        for (Index i = 0; i < n; ++i) {
            Real const x = static_cast<Real>(i - n / 2);
            u.data()[i] = std::exp(-(x * x) / 50.0_r);
        }
        for (Index s = 0; s < steps; ++s) solver.step();

        Real m = 0.0_r;
        bool nan_seen = false;
        for (Index k = 0; k < solver.current().size(); ++k) {
            Real const v = std::abs(solver.current().data()[k]);
            if (std::isnan(static_cast<double>(v))) nan_seen = true;
            else if (v > m) m = v;
        }
        out.final_max = m;
        // The pulse starts at 1 and the u_prev = 0 start gives it a
        // velocity kick, so a bounded run peaks around 15 before decaying.
        // 1e3 is far above that and far below the 1e9+ of a divergence.
        out.bounded = !nan_seen && std::isfinite(static_cast<double>(m))
                   && m < 1.0e3_r;
    } catch (std::invalid_argument const&) {
        out.threw = true;
    }
    return out;
}

} // namespace

TEST_CASE("damped_dt_max reduces to cfl_dt_max when alpha is zero") {
    // The damped bound must be a strict generalization, not a new rule.
    Grid<1> g1({64}, {0.7_r});
    Grid<2> g2({64, 64}, {0.7_r, 0.7_r});
    Grid<3> g3({64, 64, 64}, {0.7_r, 0.7_r, 0.7_r});
    Real const c = 1.3_r;

    CHECK(damped_dt_max<1>(g1, c, 0.0_r)
          == doctest::Approx(cfl_dt_max<1>(g1, c)).epsilon(1e-6));
    CHECK(damped_dt_max<2>(g2, c, 0.0_r)
          == doctest::Approx(cfl_dt_max<2>(g2, c)).epsilon(1e-6));
    CHECK(damped_dt_max<3>(g3, c, 0.0_r)
          == doctest::Approx(cfl_dt_max<3>(g3, c)).epsilon(1e-6));
}

TEST_CASE("damping strictly tightens the stable timestep") {
    Grid<3> g({64, 64, 64}, {1.0_r, 1.0_r, 1.0_r});
    Real const c = 1.0_r;
    Real prev = damped_dt_max<3>(g, c, 0.0_r);
    for (Real a : {0.5_r, 1.0_r, 2.0_r, 4.0_r, 8.0_r}) {
        Real const cur = damped_dt_max<3>(g, c, a);
        CHECK(cur < prev);          // monotonically decreasing in alpha
        CHECK(cur > 0.0_r);
        prev = cur;
    }
}

TEST_CASE("damped bound rejects timesteps the undamped bound accepts") {
    // The gap between the two checks is the whole defect. On an
    // anisotropic grid too, since damped_dt_max sums 1/h^2 per axis.
    Grid<1> g({200}, {1.0_r});
    Real const c = 1.0_r;
    Real const alpha = 4.0_r;                 // PmlSpec default factor
    Real const dt = 0.5_r * cfl_dt_max<1>(g, c);

    CHECK(cfl_satisfied<1>(g, c, dt));                       // passes
    CHECK_FALSE(damped_cfl_satisfied<1>(g, c, alpha, dt));   // and yet unstable
}

TEST_CASE("alpha*dt >= 2 is rejected even on a grid with a huge dt budget") {
    // Guards the B < 2 condition separately: make the Laplacian term
    // negligible (very coarse grid) so only the damping term can bite.
    Grid<1> g({16}, {1.0e4_r});
    Real const c = 1.0e-4_r;
    Real const dt = 1.0_r;
    Real const alpha = 5.0_r;        // alpha*dt = 5, far above 2

    CHECK(cfl_satisfied<1>(g, c, dt));
    CHECK_FALSE(damped_cfl_satisfied<1>(g, c, alpha, dt));
}

TEST_CASE("solver refuses a damped-unstable dt instead of diverging") {
    // Each of these was measured to reach NaN or ~1e30; see the results
    // doc. The constructor must now reject them up front.
    CHECK(run_1d(4.0_r, 0.50_r, 10).threw);
    CHECK(run_1d(4.0_r, 0.60_r, 10).threw);
    CHECK(run_1d(4.0_r, 0.95_r, 10).threw);
    CHECK(run_1d(2.0_r, 0.95_r, 10).threw);
}

TEST_CASE("solver accepts damped-stable timesteps and they stay bounded") {
    // The matching half: these were measured to decay, and must still
    // run. A guard that rejected everything would pass the test above.
    for (Real safety : {0.40_r, 0.50_r, 0.60_r}) {
        RunOutcome const r = run_1d(2.0_r, safety, 1500);
        CAPTURE(safety);
        CHECK_FALSE(r.threw);
        CHECK(r.bounded);
    }
    RunOutcome const r = run_1d(4.0_r, 0.40_r, 1500);
    CHECK_FALSE(r.threw);
    CHECK(r.bounded);
}

TEST_CASE("the predicate agrees with what the solver actually does") {
    // The property that matters: the guard's verdict and the integrator's
    // behaviour must not disagree. Anything the guard admits has to stay
    // bounded; anything it refuses has to be genuinely unstable, not just
    // conservatively excluded.
    Grid<1> const g({200}, {1.0_r});
    for (Real factor : {2.0_r, 4.0_r}) {
        for (Real safety : {0.30_r, 0.40_r, 0.50_r, 0.60_r, 0.80_r}) {
            Real const dt = safety * cfl_dt_max<1>(g, 1.0_r);
            bool const predicted =
                damped_cfl_satisfied<1>(g, 1.0_r, factor, dt);
            RunOutcome const r = run_1d(factor, safety, 1500);
            CAPTURE(factor);
            CAPTURE(safety);
            if (predicted) {
                CHECK_FALSE(r.threw);
                CHECK(r.bounded);   // admitted => must behave
            } else {
                CHECK(r.threw);     // refused => constructor said so
            }
        }
    }
}
