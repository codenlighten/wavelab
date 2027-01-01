// WL-OP-001G -- second-order structural factorization.
//
// 001C-001F certified reachable dimensions in the STACKED state
// x_t = [u^t ; u^{t-1}], of size 2N. The proposal under test is that for this
// undamped, additively driven second-order system the stacked reachable space
// is a direct sum of two copies of a SPATIAL Krylov space:
//
//     u_{t+1} = (2I + K) u_t - u_{t-1},    A = [[2I+K, -I], [I, 0]],
//     B = [b ; 0]
//
//     R(A, B) = K(K, b) (+) K(K, b),    so    dim R(A,B) = 2 dim K(K,b).
//
// If that holds, every exact certification in this programme has been done in
// twice the necessary dimension -- which matters because 001E measured the
// cost of a rational certificate rising 20-40x between dimension 46 and 84.
//
// WHAT IS MEASURED AND WHAT IS DEFINITIONAL. K is obtained by probing the real
// stepper with the previous field set to zero, so the top-left block of A
// AGREES WITH 2I + K BY CONSTRUCTION and that agreement is not evidence of
// anything. What is measured, and could fail, is the rest of the temporal
// structure: that the dependence on the previous field is exactly -I on every
// interior row, that the lower blocks are exactly [I, 0], and that the pinned
// rows are exactly zero. The identity itself is in no way definitional.
//
// PREDICTIONS, frozen before running.
//
//   P1  The temporal structure is exact: A's previous-field block is -I on
//       interior rows to the last bit, the lower blocks are I and 0, and the
//       pinned rows vanish. Anything else and the factorization does not
//       apply to this stepper at all.
//   P2  dim R(A,[b;0]) = 2 dim K(K,b) on every system certified in 001C-001E:
//       the five 001C offsets (24, 32, 36, 40, 46), the 001E shared-spectrum
//       composition (46) and its separated-spectrum counterpart (92).
//   P3  On the leaking barrier of 001E2/001F the SPATIAL computation returns
//       42, so the identity gives 84 -- the dimension certified over Q in
//       001E -- where the temporal floating-point computation returned 94.
//       Halving the dimension should also halve the round-off that produced
//       that over-statement.
//   P4  THE EXPLANATION OF THE 84. The five inaccessible spatial directions
//       are the modes with a node at BOTH the barrier (cell 24) and the
//       MIDPOINT of the two driven cells (cell 18). Writing the overlap of
//       mode m with b = e_7 + e_29 as
//           sin(7 m pi/48) + sin(29 m pi/48) = 2 sin(18 m pi/48) cos(11 m pi/48),
//       it vanishes when 48 | 18m, that is when 8 | m: m in {8,16,24,32,40}.
//       Exactly five, out of 47. A node at the barrier makes each one an exact
//       eigenvector of the perturbed operator as well, so the perturbation
//       cannot couple them back in. This is the review's "cancellation between
//       shared excitation directions", made specific.
//   P5  Uniform damping does NOT break the identity: A becomes
//       [[(2-a dt)I + K, -(1-a dt)I], [I, 0]] and the direct sum is still
//       invariant, because a scalar multiple of the identity maps K(K,b) into
//       itself.
//   P6  SPATIALLY VARYING damping DOES break it: the previous-field block
//       becomes a non-scalar diagonal, which does not preserve K(K,b), so the
//       stacked dimension exceeds twice the spatial one. This is the negative
//       control, and without it P5 would only show that damping is harmless
//       rather than that the mechanism is the one claimed.
//
// Cost is left to bench/; this file establishes the identity, not the saving.
//
// MEASURED OUTCOME, recorded after the run. The predictions above are left
// exactly as they were frozen.
//
//   P1 HELD, exactly. Every block comparison returned 0.0: the previous-field
//      block is -I to the last bit, the lower blocks are I and 0, the pinned
//      rows vanish, and K is tridiagonal with nothing beyond the first
//      off-diagonal.
//   P2 HELD at every point: 24/12, 32/16, 36/18, 40/20, 46/23 for the 001C
//      offsets, 46/23 for the shared-spectrum composition and 92/46 for the
//      separated one. The identity reproduces every certified dimension.
//   P3 HELD IN ITS CLAIM AND FAILED IN ITS HOPE. temporal = 2 * spatial at
//      every leak. But halving the dimension did NOT halve the round-off: at
//      leaks 1e-4 and 1e-2 the SPATIAL computation reads 47, so the identity
//      gives 94 -- the same over-statement the temporal computation made,
//      against an exact certificate of 84. Only at leak 1e-1 do both read 42
//      and 84. The factorization is a dimension saving, not a conditioning
//      fix, and the exact certificate remains the only arbiter.
//   P4 HELD, and explains the 84. The unexcited modes are exactly 8, 16, 24,
//      32 and 40 -- the multiples of eight, five of 47 -- with worst dead
//      overlap 6.66e-16 against a smallest live overlap of 0.0501, so the
//      split is clean rather than marginal. Each has a node at the barrier and
//      remains an eigenvector of the PERTURBED operator to 1.85e-14 relative,
//      so the leak cannot couple it back in. 47 - 5 = 42.
//   P5 HELD, but its first version was VACUOUS and is recorded as such below.
//   P6 REFUTED as first written, for the same reason: with source offset 5 the
//      spatial Krylov space is the whole 23-cell interior, so every operator
//      preserves it and the control could not fail. At offset 12, where the
//      space is a proper 12-dimensional subspace, the control does its job.
//
//   That vacuity is the second instance in this programme of a reachable space
//   which happened to be the entire available space making a test unable to
//   fail; WL-OP-001F section 6 records the first. Both cases now carry an
//   explicit guard asserting the space is a PROPER subspace.

#include <doctest/doctest.h>

#include "operator_probe.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

using namespace wavelab;
using wlop::apply_once;
using wlop::extract_A;
using wlop::krylov_basis;
using wlop::krylov_dim;
using wlop::make_grid;
using wlop::matvec;
using wlop::norm2;
using wlop::pick_dt;

namespace {

constexpr double PI = 3.14159265358979323846;

// The spatial operator, probed from the real stepper with the previous field
// zero: one step then gives (2 - a*dt) u + K u on every interior row. The
// pinned rows are forced to zero by the stepper, so they are zeroed here too;
// they carry no dynamics and a Krylov iterate started in the interior never
// acquires an entry there, which the tests below check rather than assume.
std::vector<std::vector<double>> extract_K(Medium<1> const& med,
                                           Grid<1> const& g, Real dt,
                                           double alpha0 = 0.0) {
    auto const n = static_cast<std::size_t>(g.shape[0]);
    double const diag = 2.0 - alpha0 * static_cast<double>(dt);
    std::vector<std::vector<double>> K(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> x(2 * n, 0.0);
        x[j] = 1.0;                                   // u = e_j, u_prev = 0
        auto const y = apply_once(med, g, dt, x);
        for (std::size_t i = 1; i + 1 < n; ++i)
            K[i][j] = y[i] - (i == j ? diag : 0.0);
    }
    return K;
}

// Stacked input [b ; 0] from a spatial input b.
std::vector<double> stack(std::vector<double> const& b) {
    std::vector<double> x(2 * b.size(), 0.0);
    for (std::size_t i = 0; i < b.size(); ++i) x[i] = b[i];
    return x;
}

Medium<1> uniform_med(Grid<1> const& g, double c) {
    return Medium<1>::uniform(g, static_cast<Real>(c));
}

// Two regions separated by a barrier, as in 001E.
Medium<1> two_region(Grid<1> const& g, Index ncell, Index barrier,
                     double c_right, double c_barrier) {
    auto med = Medium<1>::uniform(g, Real{1});
    for (Index i = barrier + 1; i < ncell; ++i)
        med.c.data()[static_cast<std::size_t>(i)] = static_cast<Real>(c_right);
    med.c.data()[static_cast<std::size_t>(barrier)] =
        static_cast<Real>(c_barrier);
    return med;
}

// Check the identity on one system, reporting both dimensions.
struct Pair { std::size_t temporal, spatial; };

Pair identity_on(Medium<1> const& med, Grid<1> const& g, Real dt,
                 std::vector<std::size_t> const& srcs, double alpha0 = 0.0) {
    auto const n = static_cast<std::size_t>(g.shape[0]);
    auto const A = extract_A(med, g, dt);
    auto const K = extract_K(med, g, dt, alpha0);
    std::vector<double> b(n, 0.0);
    for (std::size_t s : srcs) b.at(s) = 1.0;
    return Pair{krylov_dim(A, stack(b)), krylov_dim(K, b)};
}

} // namespace

TEST_CASE("WL-OP-001G: the temporal block structure is exact") {
    constexpr Index N = 25;
    auto const g = make_grid(N);
    auto const med = uniform_med(g, 1.0);
    Real const dt = pick_dt(g, med.max_c());
    auto const A = extract_A(med, g, dt);
    auto const K = extract_K(med, g, dt);
    auto const n = static_cast<std::size_t>(N);

    // P1. Every entry below is compared to an exact integer, not a tolerance.
    double worst_prev = 0.0, worst_lower = 0.0, worst_zero = 0.0,
           worst_pinned = 0.0, worst_topleft = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            double const want_prev = (i == j && i > 0 && i + 1 < n) ? -1.0 : 0.0;
            if (i > 0 && i + 1 < n)
                worst_prev = std::max(worst_prev,
                                      std::abs(A[i][n + j] - want_prev));
            worst_lower = std::max(worst_lower,
                std::abs(A[n + i][j] - (i == j ? 1.0 : 0.0)));
            worst_zero = std::max(worst_zero, std::abs(A[n + i][n + j]));
            // Definitional, reported so the reader can see it is definitional.
            if (i > 0 && i + 1 < n)
                worst_topleft = std::max(worst_topleft,
                    std::abs(A[i][j] - (2.0 * (i == j ? 1.0 : 0.0) + K[i][j])));
        }
    }
    for (std::size_t j = 0; j < 2 * n; ++j) {
        worst_pinned = std::max(worst_pinned, std::abs(A[0][j]));
        worst_pinned = std::max(worst_pinned, std::abs(A[n - 1][j]));
    }
    MESSAGE("previous-field block vs -I: " << worst_prev
            << "   lower blocks vs [I,0]: " << worst_lower << ", " << worst_zero
            << "   pinned rows: " << worst_pinned
            << "   top-left vs 2I+K (definitional): " << worst_topleft);
    CHECK(worst_prev == 0.0);
    CHECK(worst_lower == 0.0);
    CHECK(worst_zero == 0.0);
    CHECK(worst_pinned == 0.0);
    CHECK(worst_topleft == 0.0);

    // K must actually be a spatial operator -- tridiagonal on the interior --
    // or "spatial Krylov space" is a misnomer for whatever it generates.
    double worst_far = 0.0;
    std::size_t nonzero_offdiag = 0;
    for (std::size_t i = 1; i + 1 < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            std::size_t const d = (i > j) ? i - j : j - i;
            if (d > 1) worst_far = std::max(worst_far, std::abs(K[i][j]));
            else if (d == 1 && K[i][j] != 0.0) ++nonzero_offdiag;
        }
    MESSAGE("K beyond the first off-diagonal: " << worst_far
            << "   nonzero off-diagonals: " << nonzero_offdiag);
    CHECK(worst_far == 0.0);
    CHECK(nonzero_offdiag > 0);
}

TEST_CASE("WL-OP-001G: the identity reproduces every 001C dimension") {
    constexpr Index N = 25;
    auto const g = make_grid(N);
    auto const med = uniform_med(g, 1.0);
    Real const dt = pick_dt(g, med.max_c());

    struct Row { std::size_t src, temporal; };
    std::vector<Row> const rows{{12, 24}, {8, 32}, {6, 36}, {4, 40}, {5, 46}};
    for (auto const& r : rows) {
        auto const p = identity_on(med, g, dt, {r.src});
        MESSAGE("offset " << r.src << ": temporal " << p.temporal
                << "  spatial " << p.spatial << "  (001C certified "
                << r.temporal << ")");
        CHECK(p.temporal == r.temporal);        // the certified value
        CHECK(p.temporal == 2 * p.spatial);     // P2
    }
}

TEST_CASE("WL-OP-001G: the identity reproduces the 001E compositions") {
    constexpr Index N = 49, BARRIER = 24;
    auto const g = make_grid(N);
    std::vector<std::size_t> const srcs{7, 29};

    auto const med_same = two_region(g, N, BARRIER, 1.0, 0.0);
    Real const dt = pick_dt(g, med_same.max_c());
    auto const shared = identity_on(med_same, g, dt, srcs);
    MESSAGE("shared spectrum: temporal " << shared.temporal << "  spatial "
            << shared.spatial << "  (001E certified 46 over Q)");
    CHECK(shared.temporal == 46);
    CHECK(shared.temporal == 2 * shared.spatial);

    auto const med_split = two_region(g, N, BARRIER, 0.5, 0.0);
    auto const split = identity_on(med_split, g, dt, srcs);
    MESSAGE("separated spectra: temporal " << split.temporal << "  spatial "
            << split.spatial << "  (001E measured 92, not certified)");
    CHECK(split.temporal == 92);
    CHECK(split.temporal == 2 * split.spatial);
}

TEST_CASE("WL-OP-001G: the spatial route recovers the certified 84") {
    constexpr Index N = 49, BARRIER = 24;
    auto const g = make_grid(N);
    std::vector<std::size_t> const srcs{7, 29};
    auto const med0 = two_region(g, N, BARRIER, 1.0, 0.0);
    Real const dt = pick_dt(g, med0.max_c());

    // P3 SPLIT IN TWO BY THE MEASUREMENT. The identity held at every leak --
    // temporal is exactly twice spatial throughout -- but the hope attached to
    // it did not: halving the dimension did NOT halve the round-off, and at the
    // two smaller leaks both routes report 94 where the exact certificate says
    // 84. The factorization is a dimension saving, not a conditioning fix.
    for (double leak : {1e-4, 1e-2, 1e-1}) {
        auto const med = two_region(g, N, BARRIER, 1.0, leak);
        auto const p = identity_on(med, g, dt, srcs);
        MESSAGE("leak " << leak << ": temporal " << p.temporal << "  spatial "
                << p.spatial << "  2*spatial " << (2 * p.spatial)
                << "  (001E certified 84 over Q)");
        // The identity: this is the claim under test, and it holds.
        CHECK(p.temporal == 2 * p.spatial);
    }

    // Pinned separately, so the over-statement cannot be mistaken for a
    // property of the operator. At leak 1e-4 the exact dimension is 84,
    // certified over Q in 001E, and BOTH floating-point routes say 94.
    {
        auto const med = two_region(g, N, BARRIER, 1.0, 1e-4);
        auto const p = identity_on(med, g, dt, srcs);
        MESSAGE("leak 1e-4 against the certificate: spatial " << p.spatial
                << " (exact 42), temporal " << p.temporal << " (exact 84)");
        CHECK(p.spatial == 47);          // over-states by exactly the five
        CHECK(2 * p.spatial != 84);
    }
    // At the largest leak both routes agree with the certificate.
    {
        auto const med = two_region(g, N, BARRIER, 1.0, 1e-1);
        auto const p = identity_on(med, g, dt, srcs);
        CHECK(p.spatial == 42);
        CHECK(2 * p.spatial == 84);
    }
}

TEST_CASE("WL-OP-001G: why 84 -- a node at the barrier and at the midpoint") {
    constexpr Index N = 49, BARRIER = 24;
    constexpr std::size_t S1 = 7, S2 = 29;      // midpoint 18
    auto const g = make_grid(N);
    auto const med0 = two_region(g, N, BARRIER, 1.0, 0.0);
    Real const dt = pick_dt(g, med0.max_c());
    auto const n = static_cast<std::size_t>(N);
    auto const period = 2.0 * static_cast<double>(BARRIER);   // 48

    // P4. The modes of the unperturbed chain are sines; the overlap with
    // b = e_7 + e_29 factorises through the MIDPOINT of the two driven cells.
    std::vector<std::size_t> dead;
    double worst_dead = 0.0, smallest_live = 1e300;
    for (std::size_t m = 1; m + 1 < n; ++m) {
        double const dm = static_cast<double>(m);
        double const ov = std::sin(PI * dm * static_cast<double>(S1) / period)
                        + std::sin(PI * dm * static_cast<double>(S2) / period);
        double const mid = 2.0
            * std::sin(PI * dm * 18.0 / period)
            * std::cos(PI * dm * 11.0 / period);
        // The factorisation itself, checked rather than asserted in prose.
        CHECK(std::abs(ov - mid) < 1e-12);
        if (std::abs(ov) < 1e-12) {
            dead.push_back(m);
            worst_dead = std::max(worst_dead, std::abs(ov));
        } else {
            smallest_live = std::min(smallest_live, std::abs(ov));
        }
    }
    std::string list;
    for (std::size_t m : dead) list += std::to_string(m) + " ";
    MESSAGE("unexcited modes: " << list << " (" << dead.size() << " of "
            << (n - 2) << ")   worst dead overlap " << worst_dead
            << "   smallest live overlap " << smallest_live);

    // Exactly five, and exactly the multiples of eight.
    CHECK(dead.size() == 5);
    for (std::size_t m : dead) CHECK(m % 8 == 0);
    CHECK(smallest_live > 1e-3);         // the split is clean, not marginal

    // And 47 - 5 = 42, which is the spatial dimension measured above.
    CHECK((n - 2) - dead.size() == 42);

    // Each dead mode has a node at the barrier, so the leak cannot couple it
    // back in: it stays an eigenvector of the PERTURBED spatial operator.
    auto const med = two_region(g, N, BARRIER, 1.0, 1e-1);
    auto const K = extract_K(med, g, dt);
    double worst_resid = 0.0;
    for (std::size_t m : dead) {
        std::vector<double> v(n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            v[i] = std::sin(PI * static_cast<double>(m)
                            * static_cast<double>(i) / period);
        CHECK(std::abs(v.at(static_cast<std::size_t>(BARRIER))) < 1e-12);
        auto const Kv = matvec(K, v);
        double num = 0.0, den = 0.0;
        for (std::size_t i = 0; i < n; ++i) { num += v[i] * Kv[i]; den += v[i] * v[i]; }
        double const lam = num / den;
        double resid = 0.0;
        for (std::size_t i = 1; i + 1 < n; ++i)
            resid = std::max(resid, std::abs(Kv[i] - lam * v[i]));
        worst_resid = std::max(worst_resid, resid / std::abs(lam));
    }
    MESSAGE("worst relative eigen-residual of the dead modes under the "
            "PERTURBED operator: " << worst_resid);
    CHECK(worst_resid < 1e-6);
}

TEST_CASE("WL-OP-001G: uniform damping preserves the identity") {
    constexpr Index N = 25;
    // Offset 12, NOT 5. With gcd(24,5) = 1 the spatial Krylov space is the
    // whole 23-cell interior, and an operator that preserves everything
    // preserves it too -- so neither this test nor the negative control below
    // could fail. gcd(24,12) = 12 gives a 12-dimensional proper subspace.
    // This is the second time in this programme that a reachable space which
    // happened to be the whole available space made a test vacuous; the other
    // is recorded in WL-OP-001F section 6.
    constexpr std::size_t SRC = 12;
    auto const g = make_grid(N);
    auto const n = static_cast<std::size_t>(N);

    // dt must satisfy the DAMPED bound, which is tighter; take it from the
    // library rather than guessing.
    double const alpha = 0.02;
    auto med = Medium<1>::uniform(g, Real{1}, static_cast<Real>(alpha));
    Real const dt = static_cast<Real>(0.4)
        * cfl_dt_max<1>(g, med.max_c());
    REQUIRE(damped_cfl_satisfied<1>(g, med.max_c(), med.max_alpha(), dt));

    auto const A = extract_A(med, g, dt);
    auto const K = extract_K(med, g, dt, alpha);

    // P5: the previous-field block is now -(1 - alpha*dt) I, still a scalar.
    double const want = -(1.0 - alpha * static_cast<double>(dt));
    double worst = 0.0;
    for (std::size_t i = 1; i + 1 < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            worst = std::max(worst,
                std::abs(A[i][n + j] - (i == j ? want : 0.0)));
    MESSAGE("damped previous-field block vs -(1-a dt) I: " << worst
            << "   (coefficient " << want << ")");
    CHECK(worst < 1e-7);
    CHECK(want != -1.0);                 // damping really is switched on

    std::vector<double> b(n, 0.0);
    b.at(SRC) = 1.0;
    std::size_t const temporal = krylov_dim(A, stack(b));
    std::size_t const spatial  = krylov_dim(K, b);
    MESSAGE("uniform damping: temporal " << temporal << "  spatial " << spatial
            << "  of an interior of " << (n - 2));
    // The guard that was missing the first time: the spatial space must be a
    // PROPER subspace, or preserving it is no achievement.
    CHECK(spatial < n - 2);
    CHECK(temporal == 2 * spatial);
}

TEST_CASE("WL-OP-001G: spatially varying damping breaks the identity") {
    constexpr Index N = 25;
    constexpr std::size_t SRC = 12;      // see the note in the case above

    auto const g = make_grid(N);
    auto const n = static_cast<std::size_t>(N);

    // Damping on one half only: the previous-field block becomes a non-scalar
    // diagonal, which does not map K(K,b) into itself.
    auto med = Medium<1>::uniform(g, Real{1}, Real{0});
    for (std::size_t i = n / 2; i < n; ++i)
        med.alpha.data()[i] = static_cast<Real>(0.02);
    Real const dt = static_cast<Real>(0.4) * cfl_dt_max<1>(g, med.max_c());
    REQUIRE(damped_cfl_satisfied<1>(g, med.max_c(), med.max_alpha(), dt));

    auto const A = extract_A(med, g, dt);
    // K from the UNDAMPED medium of the same wave speed: the spatial operator
    // is the same, and this is the K the identity would be applied with.
    auto const med_c = uniform_med(g, 1.0);
    auto const K = extract_K(med_c, g, dt);

    // The block is not a scalar multiple of the identity any more.
    double lo = 1e300, hi = -1e300;
    for (std::size_t i = 1; i + 1 < n; ++i) { lo = std::min(lo, A[i][n + i]); hi = std::max(hi, A[i][n + i]); }
    MESSAGE("previous-field diagonal ranges " << lo << " .. " << hi);
    CHECK(hi - lo > 1e-6);

    std::vector<double> b(n, 0.0);
    b.at(SRC) = 1.0;
    std::size_t const temporal = krylov_dim(A, stack(b));
    std::size_t const spatial  = krylov_dim(K, b);
    MESSAGE("varying damping: temporal " << temporal << "  spatial " << spatial
            << "  2*spatial " << (2 * spatial) << "  of an interior of "
            << (n - 2));
    CHECK(spatial < n - 2);              // the vacuity guard, as above
    // P6: the identity fails. Stated as an inequality so it pins the failure
    // rather than a particular wrong number.
    CHECK(temporal != 2 * spatial);
    CHECK(temporal > 2 * spatial);
}

TEST_CASE("WL-OP-001G: export spatial operators for exact certification") {
    constexpr Index N = 49, BARRIER = 24;
    auto const g = make_grid(N);
    auto const med0 = two_region(g, N, BARRIER, 1.0, 0.0);
    Real const dt = pick_dt(g, med0.max_c());

    struct Case { double leak; double c_right; char const* tag; };
    std::vector<Case> const cases{{0.0, 1.0, "barrier"}, {1e-2, 1.0, "leak"},
                                  {0.0, 0.5, "split"}};
    for (auto const& c : cases) {
        auto const med = two_region(g, N, BARRIER, c.c_right, c.leak);
        auto const K = extract_K(med, g, dt);
        std::string const name = std::string("wl_op_K_") + c.tag + ".hex";
        std::FILE* f = std::fopen(name.c_str(), "w");
        if (f == nullptr) { FAIL("cannot write the spatial operator"); return; }
        std::fprintf(f, "%zu 2\n7 29\n", K.size());
        for (std::size_t i = 0; i < K.size(); ++i)
            for (std::size_t j = 0; j < K.size(); ++j)
                std::fprintf(f, "%a%c", K[i][j], j + 1 == K.size() ? '\n' : ' ');
        std::fclose(f);
    }
    CHECK(true);
}
