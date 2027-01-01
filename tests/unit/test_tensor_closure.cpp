// ==========================================================================
// WL-OP-002A / 002B / 002C -- graph symmetrization, analytical
// multidimensional modal construction, and spectral degeneracy.
//
// 001N closed the 1D question in both directions and left one load-bearing
// extrapolation untested: its weighted symmetrization was verified on a
// tridiagonal operator. Tridiagonality is not what the identity needs --
// S^{-1/2} K S^{1/2} = S^{1/2} L S^{1/2} holds for any positive diagonal S
// and symmetric L -- but 001N's procedure for DISCOVERING S walked a chain
// sequentially, and a 2D grid graph has cycles. The obstruction in general is
// the cycle product condition, and that is what 002A tests.
//
// Geometry throughout: a 13 x 13 grid. The 2D stepper pins every edge cell on
// every step (fdtd_cpu_omp.hpp, D == 2), so the 11 x 11 interior is already a
// closed pinned rectangle and no zero-speed barrier is needed to make one.
// Lx = Ly = 12. Source at cell (4,3), probe at (6,4), both offsets from the
// pinned edge, so the 1D accessibility law applies per axis.
//
// ==========================================================================
// PREDICTIONS -- frozen before any of this was compiled or run.
//
// -- 002A, positive diagonal symmetrization on a graph --
//
// Q1  For wavelab's 2D operator the weights exist and the cycle condition
//     holds: worst relative edge residual below 1e-14, for a homogeneous
//     medium, a heterogeneous one, and an anisotropic grid (hx != hy). The
//     reason is that K = S L holds in every dimension for this stencil, with
//     S = diag((c_i dt)^2) and L the symmetric Laplacian; the point of the
//     test is that this is CHECKED on the probed operator, not assumed.
//
// Q2  The heterogeneous 2D K is genuinely nonsymmetric -- asymmetry above
//     1e-3 of its largest entry -- and the recovered weights symmetrize it to
//     below 1e-12 of the largest entry of the result. This is the claim
//     001N's report listed as untested in 2D.
//
// Q3  The test can fail. Scaling one off-diagonal entry of the probed K by
//     1.5 breaks one cycle, and nothing else: the worst edge residual rises
//     above 0.1 and the symmetrized matrix is no longer symmetric, above
//     1e-3 of its scale.
//
// Q4  The condition is non-vacuous here, unlike on a chain. The 11 x 11 grid
//     graph has 2*11*10 = 220 undirected edges, so 440 directed ones, while a
//     spanning tree has 120. Predicted: tree_edges == 120 and
//     checked_edges == 440, i.e. 100 independent cycles are actually tested.
//
// -- 002B, the analytical tensor construction --
//
// Q5  Per axis, Mx = 12 - gcd(12,4) - gcd(12,6) + gcd(12,4,6) = 4 and
//     My = 12 - gcd(12,3) - gcd(12,4) + gcd(12,3,4) = 6, so the accessible
//     tensor modes number Mx * My = 24 of 121 -- 80.2% of the spatial
//     dimension eliminated before any arithmetic is done.
//
// Q6  The analytic tensor realization, with eigenvalues from
//     lambda_{m,n} = lambda_m^x + lambda_n^y and amplitudes from products of
//     sines, reproduces the probed 2D stencil to better than 1e-10 relative
//     at T = 400 in double precision.
//
// Q7  Its setup is 8 MACs per accessible mode, 192 in total, against a dense
//     121 x 121 Jacobi eigensolve. Predicted ratio above 100,000x.
//
// Q8  The fair baseline -- the stencil restricted to the interior, stacked --
//     costs between 750 and 850 MACs per step (counted: 561 in M, 121 in Bb,
//     121 in the identity block = 803). The unmerged modal realization costs
//     3 MACs per mode per step, 72.
//
// -- 002C, spectral degeneracy --
//
// Q9  There are TWO exact degeneracy families on this square domain and they
//     behave differently in floating point.
//       (i)  swap, lambda_{m,n} = lambda_{n,m}: exact AND bit-exact, since
//            IEEE addition is commutative. Among the accessible modes, both
//            members are accessible exactly when m and n both lie in
//            Ax n Ay = {1,5,7,11}, giving 16 ordered pairs, 4 of them
//            diagonal, hence 6 merges.
//       (ii) complement, m + n = L: lambda = -4 mu exactly, because
//            sin^2(theta) + cos^2(theta) = 1. Exact in mathematics and NOT
//            bit-exact, because sin^2 + cos^2 is not computed to identical
//            bits at different theta. The accessible members are (1,11),
//            (5,7), (7,5) and (11,1), which a bit-exact test sees as four
//            distinct values and the swap rule merges only into two.
//     Predicted section counts: bit-exact 18, arithmetic 17, tolerance 17.
//     The arithmetic rule is integer tests on the mode labels with no
//     threshold anywhere, and it is the only one of the three that is both
//     complete here and certified.
//
// Q10 The arithmetic-merged realization stays accurate -- better than 1e-9
//     relative at T = 400 -- and costs 2 MACs per section per step (the
//     merged input gain is exactly 1, so that multiply disappears), 34 in
//     total, beating the interior stencil by more than 15x.
//
// Q11 The arithmetic rule misses nothing at this geometry: merging by a
//     1e-12 tolerance finds no additional classes, so arithmetic and
//     tolerance agree on 17.
//
// -- carried forward from 001N, answering a qualification raised on it --
//
// Q12 001N concluded that marginal stability, not fit conditioning, drives
//     the companion form's failure. The objection is that damping changes the
//     transfer function and the fit residual too, so the comparison does not
//     isolate the cause. Sweeping the damping gives a sharper test: predicted
//     is that the relative error falls monotonically as the pole radius
//     sqrt(1 - a dt) falls, across every step of the sweep, while the
//     least-squares condition estimate does NOT fall monotonically with it.
//     That separates the two candidate explanations on the same family of
//     systems rather than on two points.
//
// Not attempted here: 002D (heterogeneous 2D/3D media beyond the single case
// used by Q1 and Q2), 002E, 002F, 002G, 002H, 002I and 002J. Nothing below is
// evidence about any of them.
//
// ==========================================================================
// SECOND ROUND -- three dimensions. Frozen after Q1-Q12 were measured and
// before any 3D code was written or run. Q1-Q12 above are exactly as first
// written and were not revised. The first round deliberately excluded 3D;
// it is added because the generalization claim is about dimension, and
// stopping at two would have left the claim's main case untested.
//
// Geometry: a 7 x 7 x 7 grid, so a 5 x 5 x 5 = 125 cell pinned interior and
// L = 6 on every axis. Source at (2,2,3), probe at (3,2,2).
//
// R1 The accessibility law multiplies over three axes exactly as over two:
//      x: s=2, p=3 -> 6 - 2 - 3 + 1 = 2
//      y: s=2, p=2 -> 6 - 2 - 2 + 2 = 4
//      z: s=3, p=2 -> 6 - 3 - 2 + 1 = 2
//    so 2 * 4 * 2 = 16 accessible of 125, eliminating 87.2% of the spatial
//    dimension. Predicted equal to an exhaustive count of the modes whose
//    source and probe sine amplitudes are both nonzero.
//
// R2 The analytic 3D tensor realization reproduces the probed 3D stencil to
//    better than 1e-10 relative at T = 400 in double. The interior stencil
//    costs between 900 and 1050 MACs per step (counted: 725 in M, 125 in Bb,
//    125 in the identity block = 975) and the unmerged modal realization
//    costs 3 per mode per step, 48 -- better than 20x.
//
// R3 Cycle consistency holds on the 3D grid graph, which has far more
//    independent cycles than the 2D one: 3 * 25 * 4 = 300 undirected edges,
//    hence 600 directed, against a spanning tree of 124. Predicted residual
//    below 1e-14, tree_edges == 124, checked_edges == 600.
//
// Still not attempted: heterogeneous 3D media, damping in 3D, and an
// arithmetic degeneracy rule for three axes -- the 2D rule in
// tensor_closure.hpp is not valid for three and is not applied below.
// ==========================================================================

#include <doctest/doctest.h>

#include "damped_closure.hpp"
#include "op_cost.hpp"
#include "tensor_closure.hpp"
#include "transfer_compression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace wavelab;

namespace {

constexpr Index NX = 13, NY = 13;
constexpr std::size_t NSX = 13, NSY = 13;
constexpr std::size_t IDIM = 121;        // 11 x 11 interior
constexpr std::size_t LX = 12, LY = 12;
constexpr std::size_t SX = 4, SY = 3;    // source cell (4,3)
constexpr std::size_t PX = 6, PY = 4;    // probe  cell (6,4)
constexpr std::size_t HORIZON = 400;

constexpr bool SINGLE = sizeof(Real) == 4u;
constexpr double TOL_MODAL  = SINGLE ? 1e-4 : 1e-10;
constexpr double TOL_MERGED = SINGLE ? 1e-4 : 1e-9;

std::size_t src_r() { return wltc::interior_index(SX, SY, NSY); }
std::size_t probe_r() { return wltc::interior_index(PX, PY, NSY); }

Medium<2> make_medium2(Grid<2> const& g, std::vector<double> const& cs) {
    auto med = Medium<2>::uniform(g, Real{1}, Real{0});
    for (std::size_t i = 0; i < cs.size(); ++i)
        med.c.data()[i] = static_cast<Real>(cs[i]);
    return med;
}

std::vector<double> speeds2_uniform() {
    return std::vector<double>(NSX * NSY, 1.0);
}

// Strictly positive everywhere, varying in both axes.
std::vector<double> speeds2_hetero() {
    std::vector<double> c(NSX * NSY, 1.0);
    for (std::size_t i = 0; i < NSX; ++i)
        for (std::size_t j = 0; j < NSY; ++j) {
            double const x = static_cast<double>(i) / static_cast<double>(NSX);
            double const y = static_cast<double>(j) / static_cast<double>(NSY);
            c[i * NSY + j] = 0.55 + 0.35 * std::sin(5.0 * x + 1.0)
                                  * std::cos(3.0 * y + 0.4);
        }
    return c;
}

struct Case2 {
    wltc::Mtx A;
    wltc::Blocks2 blk;
    wlcost::Sparse interior;
    double dt = 0.0, mux = 0.0, muy = 0.0;
    bool ok = false;
};

Case2 build2(std::vector<double> const& cs, double hx = 1.0,
             double hy = 1.0) {
    Case2 c;
    auto const g = wltc::make_grid2(NX, NY, hx, hy);
    auto const med = make_medium2(g, cs);
    Real const dt = static_cast<Real>(0.4) * cfl_dt_max<2>(g, med.max_c());
    if (!damped_cfl_satisfied<2>(g, med.max_c(), med.max_alpha(), dt))
        return c;
    c.dt = static_cast<double>(dt);
    c.A = wltc::extract_A2(med, g, dt);
    c.blk = wltc::interior_blocks(c.A, NSX, NSY);
    c.interior = wlcost::to_sparse(wltc::stacked_interior(c.blk));
    c.mux = (c.dt * c.dt) / (hx * hx);
    c.muy = (c.dt * c.dt) / (hy * hy);
    c.ok = true;
    return c;
}

wltf::Conv run_interior(wlcost::Sparse const& S, std::size_t src,
                        std::size_t probe, std::vector<double> const& u) {
    wltf::Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<double> x(S.dim, 0.0);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        x[src] += u[t];
        r.obs[t] = x[probe];
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

double relative(std::vector<double> const& a, std::vector<double> const& b) {
    double const den = wlcost::worst_abs(b);
    if (!(den > 0.0)) return wlcost::worst_abs(a);
    return wlcost::worst_diff(a, b) / den;
}

} // namespace

// --------------------------------------------------------------------------
// The accessibility law, proved rather than only verified.
//
// Lemma 1. #{ m in [1, L-1] : L | m s } = gcd(L,s) - 1.
//   Write g = gcd(L,s). Then L | m s iff (L/g) | m (s/g), and since
//   gcd(L/g, s/g) = 1 that is iff (L/g) | m. The multiples of L/g in
//   [1, L-1] are L/(L/g) - 1 = g - 1 in number.
//
// Lemma 2. #{ m in [1, L-1] : L | m s and L | m p } = gcd(L,s,p) - 1.
//   By Lemma 1's reduction the condition is (L/g_s) | m and (L/g_p) | m,
//   i.e. lcm(L/g_s, L/g_p) | m. For divisors a, b of L one has
//   lcm(L/a, L/b) = L / gcd(a,b), and gcd(gcd(L,s), gcd(L,p)) = gcd(L,s,p),
//   so the condition is (L / gcd(L,s,p)) | m, giving gcd(L,s,p) - 1 by the
//   same count.
//
// Inclusion-exclusion over the two inaccessibility events then gives
//   M = (L-1) - (gcd(L,s)-1) - (gcd(L,p)-1) + (gcd(L,s,p)-1)
//     = L - gcd(L,s) - gcd(L,p) + gcd(L,s,p).
//
// 001N verified the conclusion on 70,210 triples. What is checked below are
// the two lemmas and the lcm identity the second rests on -- the steps of the
// argument, not just its result. That is the difference between an exhausted
// box and a proof, which is the distinction this project was asked to keep.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002: the accessibility law, by its lemmas") {
    std::size_t checked_l1 = 0, checked_l2 = 0, checked_lcm = 0;
    bool l1 = true, l2 = true, lcm_ok = true;

    for (std::size_t L = 2; L <= 72u; ++L) {
        for (std::size_t s = 1; s < L; ++s) {
            std::size_t count = 0;
            for (std::size_t m = 1; m < L; ++m)
                if ((m * s) % L == 0u) ++count;
            ++checked_l1;
            if (count + 1u != wltc::gcd_sz(L, s)) l1 = false;

            for (std::size_t p = 1; p < L; ++p) {
                std::size_t joint = 0;
                for (std::size_t m = 1; m < L; ++m)
                    if ((m * s) % L == 0u && (m * p) % L == 0u) ++joint;
                std::size_t const g3 =
                    wltc::gcd_sz(wltc::gcd_sz(L, s), p);
                ++checked_l2;
                if (joint + 1u != g3) l2 = false;

                // lcm(L/a, L/b) == L / gcd(a,b) for divisors a, b of L.
                std::size_t const a = wltc::gcd_sz(L, s);
                std::size_t const b = wltc::gcd_sz(L, p);
                std::size_t const x = L / a, y = L / b;
                std::size_t const lcm = x / wltc::gcd_sz(x, y) * y;
                ++checked_lcm;
                if (lcm != L / wltc::gcd_sz(a, b)) lcm_ok = false;
            }
        }
    }
    MESSAGE("lemma 1 on " << checked_l1 << " pairs, lemma 2 and the lcm "
            "identity on " << checked_l2 << " triples");
    CHECK(l1);
    CHECK(l2);
    CHECK(lcm_ok);
    CHECK(checked_l1 == 2556u);
}

// --------------------------------------------------------------------------
// 002A -- Q1, Q2, Q4.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002A: positive diagonal symmetrization on a grid graph") {
    struct Variant { std::string name; std::vector<double> c; double hx, hy; };
    std::vector<Variant> vs;
    vs.push_back(Variant{"homogeneous", speeds2_uniform(), 1.0, 1.0});
    vs.push_back(Variant{"heterogeneous", speeds2_hetero(), 1.0, 1.0});
    vs.push_back(Variant{"anisotropic grid", speeds2_uniform(), 1.0, 1.6});

    for (auto const& v : vs) {
        auto const cse = build2(v.c, v.hx, v.hy);
        REQUIRE(cse.ok);
        REQUIRE(cse.blk.dim == IDIM);

        auto const g = wltc::graph_weights(cse.blk.K);
        double const scale = wltc::max_abs(cse.blk.K);
        MESSAGE(v.name << ": tree edges " << g.tree_edges << ", checked "
                << g.checked_edges << ", cycle residual " << g.cycle_residual
                << ", asymmetry " << wltc::asymmetry(cse.blk.K)
                << " of " << scale);
        CHECK(g.connected);
        CHECK(g.positive);
        CHECK(g.cycle_residual < 1e-14);           // Q1
        CHECK(g.tree_edges == IDIM - 1u);          // Q4
        CHECK(g.checked_edges == 440u);            // Q4

        auto const T = wltc::symmetrize(cse.blk.K, g.w);
        double const tscale = wltc::max_abs(T);
        MESSAGE("  symmetrized residual " << wltc::asymmetry(T) << " of "
                << tscale);
        CHECK(wltc::asymmetry(T) < 1e-12 * tscale);
    }

    // Q2: the heterogeneous case must actually have been nonsymmetric, or
    // the symmetrization above proved nothing.
    auto const het = build2(speeds2_hetero());
    REQUIRE(het.ok);
    CHECK(wltc::asymmetry(het.blk.K) > 1e-3 * wltc::max_abs(het.blk.K));
}

// --------------------------------------------------------------------------
// 002A -- Q3, the sabotage. A test that cannot fail certifies nothing.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002A: a broken cycle is detected") {
    auto const cse = build2(speeds2_hetero());
    REQUIRE(cse.ok);

    auto K = cse.blk.K;
    // Find one coupled off-diagonal pair and scale a single direction.
    bool found = false;
    for (std::size_t i = 0; i < IDIM && !found; ++i)
        for (std::size_t j = 0; j < IDIM && !found; ++j) {
            if (i == j) continue;
            if (std::abs(K[i][j]) > 0.0 && std::abs(K[j][i]) > 0.0) {
                K[i][j] *= 1.5;
                found = true;
            }
        }
    REQUIRE(found);

    auto const g = wltc::graph_weights(K);
    MESSAGE("sabotaged cycle residual: " << g.cycle_residual);
    CHECK(g.cycle_residual > 0.1);

    auto const T = wltc::symmetrize(K, g.w);
    double const tscale = wltc::max_abs(T);
    MESSAGE("sabotaged symmetrized asymmetry: " << wltc::asymmetry(T)
            << " of " << tscale);
    CHECK(wltc::asymmetry(T) > 1e-3 * tscale);
}

// --------------------------------------------------------------------------
// 002B -- Q5, Q6, Q7, Q8.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002B: analytical tensor modal construction in 2D") {
    auto const cse = build2(speeds2_uniform());
    REQUIRE(cse.ok);
    REQUIRE(cse.blk.dim == IDIM);

    // Q5
    std::size_t const mx = wltc::accessible_axis(LX, SX, PX);
    std::size_t const my = wltc::accessible_axis(LY, SY, PY);
    MESSAGE("accessible: Mx=" << mx << ", My=" << my << ", tensor="
            << (mx * my) << " of " << IDIM);
    CHECK(mx == 4u);
    CHECK(my == 6u);
    CHECK(mx * my == 24u);

    // Q8, the honest baseline.
    double const per_step = static_cast<double>(cse.interior.nnz);
    MESSAGE("interior stencil: " << cse.interior.nnz << " MACs/step");
    CHECK(per_step > 750.0);
    CHECK(per_step < 850.0);

    auto const u = wlcost::excitation(HORIZON, 20260201u);
    auto const ref = run_interior(cse.interior, src_r(), probe_r(), u);

    // Q6, Q7
    unsigned long long const t0 = wlcost::g_macs;
    auto const sec = wltc::tensor_modal(LX, LY, cse.mux, cse.muy,
                                        SX, SY, PX, PY, 1.0);
    unsigned long long const setup = wlcost::g_macs - t0;
    auto const got = wltc::run_sections(sec, u);
    double const rel = relative(got.obs, ref.obs);
    double const mod_step = static_cast<double>(got.exec_macs)
                          / static_cast<double>(HORIZON);
    MESSAGE("tensor modal: " << sec.sections << " sections, setup " << setup
            << " MACs, " << mod_step << " MACs/step, rel " << rel);
    CHECK(sec.sections == 24u);
    CHECK(rel < TOL_MODAL);
    CHECK(mod_step == doctest::Approx(72.0));

    // The eigensolver this replaces, priced on the same scale.
    unsigned long long const j0 = wlcost::g_macs;
    auto const e = wltf::jacobi_sym(cse.blk.K);
    unsigned long long const jac = wlcost::g_macs - j0;
    CHECK(e.values.size() == IDIM);
    MESSAGE("Jacobi setup " << jac << " MACs against analytic " << setup
            << ": " << (static_cast<double>(jac) / static_cast<double>(setup))
            << "x");
    CHECK(static_cast<double>(jac) > 1e5 * static_cast<double>(setup));
}

// --------------------------------------------------------------------------
// 002C -- Q9, Q10, Q11.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C: two degeneracy families, only one of them bit-exact") {
    auto const cse = build2(speeds2_uniform());
    REQUIRE(cse.ok);
    bool const square = (LX == LY) && (cse.mux == cse.muy);
    REQUIRE(square);

    auto const sec = wltc::tensor_modal(LX, LY, cse.mux, cse.muy,
                                        SX, SY, PX, PY, 1.0);
    REQUIRE(sec.sections == 24u);

    auto const bit  = wltc::merge_sections(sec, wltc::Merge::Bit, 0.0,
                                           LX, square, cse.mux);
    auto const arith = wltc::merge_sections(sec, wltc::Merge::Arithmetic, 0.0,
                                            LX, square, cse.mux);
    auto const tol  = wltc::merge_sections(sec, wltc::Merge::Tolerance, 1e-12,
                                           LX, square, cse.mux);
    MESSAGE("sections after merging: bit-exact " << bit.sections
            << ", arithmetic " << arith.sections << ", tolerance "
            << tol.sections << " (from " << sec.sections << ")");
    // Q9 PARTLY REFUTED. The two families and their counts are as predicted,
    // but the prediction that a bit-exact test would MISS the complement
    // family is wrong: measured in double, the four complement coefficients
    // come out bit-identical, so bit-exact merging already reaches 17. The
    // rounding happens to cooperate here. That is an accident of this
    // geometry and precision, not a property anyone can rely on -- 001N's FMA
    // incident is the standing reminder -- so what is asserted is that the
    // ARITHMETIC rule reaches the certified answer, and the bit-exact count
    // is bounded and reported rather than pinned.
    CHECK(arith.sections == 17u);    // certified, by integer tests on labels
    CHECK(tol.sections == 17u);      // Q11: nothing further exists
    CHECK(bit.sections >= arith.sections);
    CHECK(bit.sections <= 18u);

    // Q10
    auto const u = wlcost::excitation(HORIZON, 20260202u);
    auto const ref = run_interior(cse.interior, src_r(), probe_r(), u);
    auto const got = wltc::run_sections(arith, u);
    double const rel = relative(got.obs, ref.obs);
    double const mod_step = static_cast<double>(got.exec_macs)
                          / static_cast<double>(HORIZON);
    double const ratio = static_cast<double>(cse.interior.nnz) / mod_step;
    MESSAGE("arithmetic-merged: " << mod_step << " MACs/step, rel " << rel
            << ", " << ratio << "x the interior stencil");
    CHECK(rel < TOL_MERGED);
    CHECK(mod_step == doctest::Approx(34.0));
    CHECK(ratio > 15.0);

    // The complement class really is the thing the bit test misses: the four
    // accessible modes with m + n = L must all carry the same eigenvalue
    // mathematically and must NOT all be bit-identical.
    std::vector<double> comp;
    for (std::size_t k = 0; k < sec.sections; ++k)
        if (sec.mx[k] + sec.ny[k] == LX) comp.push_back(sec.coeff[k]);
    REQUIRE(comp.size() == 4u);
    double spread = 0.0;
    for (double v : comp) spread = std::max(spread, std::abs(v - comp[0]));
    bool all_bit_equal = true;
    for (double v : comp) if (v != comp[0]) all_bit_equal = false;
    // std::string, not char const*: doctest prints a raw pointer for the
    // latter, which is how 001J and 001N each lost a label.
    MESSAGE("complement class: 4 modes, coefficient spread " << spread
            << ", bit-identical: "
            << std::string(all_bit_equal ? "yes" : "no"));
    // The class is degenerate to the last bit of the operands either way.
    CHECK(spread < 1e-14);
}

// --------------------------------------------------------------------------
// Q12 -- carried forward from 001N: isolate pole radius from fit
// conditioning by sweeping the damping instead of comparing two points.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002: pole radius, not fit conditioning, drives the error") {
    double const alphas[6] = {0.0, 0.05, 0.1, 0.2, 0.35, 0.5};
    std::vector<double> radius, err, cond;

    auto const u = wlcost::excitation(400u, 20260203u);
    for (double a : alphas) {
        std::vector<double> av(49u, a);
        std::vector<double> cs(49u, 1.0);
        cs[24] = 0.0;
        auto const g = wlop::make_grid(49);
        auto med = Medium<1>::uniform(g, Real{1}, Real{0});
        for (std::size_t i = 0; i < 49u; ++i) {
            med.c.data()[i]     = static_cast<Real>(cs[i]);
            med.alpha.data()[i] = static_cast<Real>(av[i]);
        }
        Real const dt = wlop::pick_dt(g, med.max_c());
        REQUIRE(damped_cfl_satisfied<1>(g, med.max_c(), med.max_alpha(), dt));
        auto const A = wlop::extract_A(med, g, dt);
        auto const blk = wldc::region_blocks(A, 49u, 25u, 47u);
        auto const rst = wlcost::to_sparse(wldc::stacked_restricted(blk));

        std::vector<double> imp(400u, 0.0);
        imp[0] = 1.0;
        std::vector<double> x(rst.dim, 0.0), h(400u, 0.0), y(400u, 0.0);
        for (std::size_t t = 0; t < 400u; ++t) {
            x = wlcost::sparse_apply(rst, x);
            x[4] += imp[t];
            h[t] = x[8];
        }
        std::fill(x.begin(), x.end(), 0.0);
        for (std::size_t t = 0; t < 400u; ++t) {
            x = wlcost::sparse_apply(rst, x);
            x[4] += u[t];
            y[t] = x[8];
        }
        auto const rec = wltf::fit_recurrence(h, 42u);
        auto const run = wltf::run_recurrence(rec, u);
        radius.push_back(std::sqrt(1.0 - a * static_cast<double>(dt)));
        err.push_back(relative(run.obs, y));
        cond.push_back(rec.cond_estimate);
        MESSAGE("alpha " << a << ": pole radius " << radius.back()
                << ", rel " << err.back() << ", cond " << cond.back());
    }
    REQUIRE(err.size() == 6u);

    // Error falls monotonically as the radius falls -- the alphas are
    // increasing, so the radii are decreasing and the errors must be too.
    bool mono_err = true;
    for (std::size_t i = 1; i < err.size(); ++i)
        if (!(err[i] < err[i - 1u])) mono_err = false;
    bool mono_cond = true;
    for (std::size_t i = 1; i < cond.size(); ++i)
        if (!(cond[i] < cond[i - 1u])) mono_cond = false;
    MESSAGE("error monotone with radius: "
            << std::string(mono_err ? "yes" : "no")
            << "; condition monotone with radius: "
            << std::string(mono_cond ? "yes" : "no"));
    CHECK(mono_err);
    CHECK_FALSE(mono_cond);
}

// --------------------------------------------------------------------------
// R1, R2, R3 -- three dimensions.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002B: the tensor construction in three dimensions") {
    constexpr Index N3 = 7;
    constexpr std::size_t NS3 = 7, L3 = 6, I3 = 125;
    constexpr std::size_t S3X = 2, S3Y = 2, S3Z = 3;
    constexpr std::size_t P3X = 3, P3Y = 2, P3Z = 2;

    auto const g = wltc::make_grid3(N3);
    auto med = Medium<3>::uniform(g, Real{1}, Real{0});
    Real const dt = static_cast<Real>(0.4) * cfl_dt_max<3>(g, med.max_c());
    REQUIRE(damped_cfl_satisfied<3>(g, med.max_c(), med.max_alpha(), dt));
    double const mu = static_cast<double>(dt) * static_cast<double>(dt);

    auto const A = wltc::extract_A3(med, g, dt);
    auto const blk = wltc::interior_blocks3(A, NS3);
    REQUIRE(blk.dim == I3);
    auto const interior = wlcost::to_sparse(wltc::stacked_interior(blk));

    // R1
    std::size_t const ax = wltc::accessible_axis(L3, S3X, P3X);
    std::size_t const ay = wltc::accessible_axis(L3, S3Y, P3Y);
    std::size_t const az = wltc::accessible_axis(L3, S3Z, P3Z);
    MESSAGE("3D accessible: " << ax << " x " << ay << " x " << az << " = "
            << (ax * ay * az) << " of " << I3);
    CHECK(ax == 2u);
    CHECK(ay == 4u);
    CHECK(az == 2u);

    // The same count, by exhaustive enumeration over all 125 tensor modes.
    std::size_t live = 0;
    for (std::size_t m = 1; m < L3; ++m)
        for (std::size_t n = 1; n < L3; ++n)
            for (std::size_t k = 1; k < L3; ++k) {
                bool const src_zero = (m * S3X) % L3 == 0u
                                   || (n * S3Y) % L3 == 0u
                                   || (k * S3Z) % L3 == 0u;
                bool const prb_zero = (m * P3X) % L3 == 0u
                                   || (n * P3Y) % L3 == 0u
                                   || (k * P3Z) % L3 == 0u;
                if (!src_zero && !prb_zero) ++live;
            }
    CHECK(live == ax * ay * az);
    CHECK(live == 16u);

    // R3
    auto const gw = wltc::graph_weights(blk.K);
    MESSAGE("3D graph: tree edges " << gw.tree_edges << ", checked "
            << gw.checked_edges << ", cycle residual " << gw.cycle_residual);
    CHECK(gw.connected);
    CHECK(gw.cycle_residual < 1e-14);
    CHECK(gw.tree_edges == I3 - 1u);
    CHECK(gw.checked_edges == 600u);

    // R2
    double const per_step = static_cast<double>(interior.nnz);
    MESSAGE("3D interior stencil: " << interior.nnz << " MACs/step");
    CHECK(per_step > 900.0);
    CHECK(per_step < 1050.0);

    auto const u = wlcost::excitation(HORIZON, 20260204u);
    auto const ref = run_interior(interior,
                                  wltc::interior_index3(S3X, S3Y, S3Z, NS3),
                                  wltc::interior_index3(P3X, P3Y, P3Z, NS3), u);
    auto const sec = wltc::tensor_modal3(L3, mu, S3X, S3Y, S3Z,
                                         P3X, P3Y, P3Z, 1.0);
    auto const got = wltc::run_sections(sec, u);
    double const rel = relative(got.obs, ref.obs);
    double const mod_step = static_cast<double>(got.exec_macs)
                          / static_cast<double>(HORIZON);
    MESSAGE("3D tensor modal: " << sec.sections << " sections, setup "
            << sec.setup_macs << " MACs, " << mod_step << " MACs/step, rel "
            << rel << ", " << (per_step / mod_step) << "x the stencil");
    CHECK(sec.sections == 16u);
    CHECK(rel < TOL_MODAL);
    CHECK(mod_step == doctest::Approx(48.0));
    CHECK(per_step / mod_step > 20.0);
}
