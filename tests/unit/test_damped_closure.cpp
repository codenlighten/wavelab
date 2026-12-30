// ==========================================================================
// WL-OP-001N -- nonuniform damping and joint operator closure
//
// 001L established that a modal realization of the finite-horizon transfer
// function is exact and cheap PROVIDED two conditions hold: the observable
// region is closed, and its restricted spatial operator is symmetric. Its
// P12 measured what happens when the first fails -- a barrier leaking at
// c = 1e-4 cost 4.2 million times the accuracy. This experiment attacks the
// second, and the more general question behind it: which media preserve a
// compressed representation, and which destroy it.
//
// The structural content is the pair of operators. From the damped stencil,
//
//     A = [[ M , -Bb ] , [ I , 0 ]],   M = I + Bb + K,
//
// with Bb = diag(1 - a_i dt) and K = diag((c_i dt)^2) L. Two diagonal
// operators and one Laplacian. Independent scalar modal sections exist iff K
// and Bb share an eigenbasis, i.e. iff [K, Bb] = 0. When they do not, the
// question becomes whether a COMMON INVARIANT SUBSPACE exists, which is the
// joint operator closure
//
//     V = span { w(K, Bb) b : w an operator word },     dim R(A,B) <= 2 dim V.
//
// ==========================================================================
// PREDICTIONS -- frozen before any of this was compiled or run.
//
// Geometry throughout: 49 cells, a zero-speed barrier at cell 24, the
// observable region cells 25..47 (23 interior cells, L = 24), source at cell
// 29 and probe at cell 33, i.e. offsets s = 5 and p = 9 from the barrier.
// These are 001L's own numbers so the two experiments are comparable.
//
// -- N1, homogeneous and undamped: the analytical construction --
//
// P1  The review's closed form M = L - gcd(L,s) - gcd(L,p) + gcd(L,s,p)
//     equals the exhaustive divisibility count for EVERY (L, s, p) with
//     2 <= L <= 60 and 1 <= s, p < L. At the experiment's own geometry both
//     give 21, which is the mode count 001L measured.
//
// P2  The analytic modal realization -- no eigensolver, eigenvalues from
//     lambda_m = -4 mu sin^2(m pi / 2L) and amplitudes from sin(m j pi / L)
//     -- reproduces the stencil observable to better than 1e-10 relative at
//     T = 400, and its setup costs under 1,000 MACs against the 558,256 the
//     Jacobi path spent in 001L: a reduction of more than 500x.
//
// P3  Mode selection by exact integer divisibility retains exactly the
//     closed form's count at every size 25, 49, 97, 193, 385, with no
//     threshold anywhere. The spurious modes the 1e-12 gain gate admitted at
//     193 and 385 cells in 001L therefore disappear.
//
// -- the baseline correction --
//
// P4  001L compared the modal realization against a stencil stepping the
//     WHOLE grid, including the left region the observable cannot see. The
//     fair baseline is a stencil restricted to the closed region. Predicted
//     between 100 and 130 MACs per step at 49 cells, against 235 for the
//     full grid, so 001L's 3.73x advantage is overstated by roughly 2x and
//     the honest undamped figure is between 1.5x and 2.0x.
//
// -- N2, heterogeneous positive wave speeds --
//
// P5  With c varying cell to cell the restricted K is NOT symmetric: its
//     asymmetry exceeds 1e-3 of its largest entry. The weighted similarity
//     Ktil = S^{-1/2} K S^{1/2}, with the weights READ OFF the probed
//     operator rather than assumed, is symmetric to round-off: residual
//     below 1e-12 of max|Ktil|.
//
// P6  A modal realization built in that weighted basis, with the source and
//     observable transformed consistently (win /= sqrt(s_src), wout *=
//     sqrt(s_probe)), reproduces the stencil to better than 1e-9 relative at
//     T = 400. Heterogeneous wave speed therefore costs no accuracy.
//
// P7  The gcd law does NOT survive heterogeneity. The weighted eigenvectors
//     have no exact nodes, so all 23 modes carry gain above 1e-12 and no
//     dimension is eliminated.
//
// -- N3, uniform damping --
//
// P8  Bb is a scalar multiple of I, so [K, Bb] = 0 EXACTLY, the congruence
//     V^T Bb V has exactly zero off-diagonal entries, and the spread of the
//     retained decays is exactly zero.
//
// P9  The damped modal realization is exact: better than 1e-10 relative at
//     both T = 400 and T = 4000. It costs 4 MACs per mode per step rather
//     than 3, because the decay coefficient is no longer the constant 1 that
//     the undamped recursion folds away: 84 MACs per step at 21 modes, which
//     is still below the restricted-region stencil of P4.
//
// P10 THE DIAGNOSIS TEST. 001L's companion form failed -- relative error
//     2.64, larger than the signal -- and this project's stated explanation
//     was marginal stability: every pole of the undamped chain sits on the
//     unit circle, and a degree-42 polynomial with all roots on the circle
//     cannot be recovered in double precision. If that explanation is right,
//     damping is its cure, because damping moves every pole strictly inside
//     the circle (radius sqrt(1 - a dt) = 0.894 at a = 0.5, dt = 0.4).
//     Predicted: with uniform damping the fitted order-42 recurrence's
//     relative error falls from 2.64 to below 1e-2, and the least-squares
//     condition estimate falls from 3.69e10 by at least two orders of
//     magnitude. A failure here refutes the explanation, not the fit.
//
// -- N4, reflection-symmetric nonuniform damping --
//
// P11 K and a reflection-symmetric Bb do not commute with each other, but
//     both commute with the reflection J, so the even and odd sectors are
//     jointly invariant. Predicted: the commutator is nonzero, yet the joint
//     closure from a reflection-symmetric source occupies at most 12 of the
//     23 dimensions, while the same damping with a one-sided source fills
//     all 23. Symmetry, not weak damping, is what preserves structure here.
//
// -- N5, piecewise damping --
//
// P12 Two damping values on a step. The commutator is LOCALIZED: it is
//     nonzero only in a small block at the interface, at most 4 entries.
//     The joint closure is nevertheless FULL -- dim V = 23 -- because a
//     polynomial in Bb isolates the step's projector and the Laplacian
//     connects the whole chain. Predicted: no compression survives, against
//     the review's hypothesis that partial structure may remain.
//
// -- N6, random nonuniform damping --
//
// P13 dim V = 23, the commutator norm is of the order of the damping
//     contrast times max|K|, and the diagonal-approximation modal
//     realization is badly wrong: relative error between 1e-3 and 1e0.
//
// -- N7, PML absorbing layer overlapping the region --
//
// P14 A PML stamped 6 cells deep reaches cells 43..48, inside the observable
//     region. Predicted: dim V = 23, no surviving structural block, and a
//     modal error above 1e-3. A PML confined to the far side of the barrier,
//     by contrast, leaves the region's operators bit-exactly unchanged.
//
// -- N8, weakly noncommuting operators --
//
// P15 Across damping contrasts spanning 1e-6 to 1e-1 the modal error is
//     proportional to the commutator norm: the fitted slope of log(error)
//     against log(commutator) lies between 0.8 and 1.2, and the correlation
//     exceeds 0.99. The commutator is therefore a usable dispatcher feature
//     -- predictive of accuracy, though not by itself a certificate.
//
// -- the bound --
//
// P16 dim R(A, B) <= 2 dim V holds in every case above, with equality in
//     the commuting cases.
//
// N9 (incremental closure repair) and N10 (multidimensional grids) are NOT
// run here and nothing below should be read as evidence about them.
// ==========================================================================

// ==========================================================================
// SECOND ROUND -- frozen after the sweep in bench/damping_economics.csv was
// measured and before the case below was written. P1..P16 above are exactly
// as first written and were not revised.
//
// P15 established that within ONE medium family, at a fixed geometry, the
// modal error is very nearly proportional to the commutator norm. The sweep
// then measured four families at four sizes, and across them the same
// relationship collapses: the fitted slope falls from 0.978 to 0.372 and the
// correlation from 0.9998 to 0.777, with the ratio error/commutator spanning
// 4.1 to 414. Two families even invert: piecewise damping has a SMALLER
// commutator than random damping at the same size and a LARGER error.
//
// P17 Therefore the commutator's magnitude alone is not a transferable
//     predictor. Predicted: at a single size, across the piecewise, random
//     and PML families, the ratio error/commutator spans more than a factor
//     of 3, and the family with the smaller commutator of the first two pair
//     has the larger error. A dispatcher may use the commutator to compare
//     media of the same kind and must not use it to compare media of
//     different kinds.
// ==========================================================================

// ==========================================================================
// MEASURED OUTCOME -- appended after both precisions were green. Written
// after the fact; the predictions above are untouched.
//
// 14 of 17 predictions held. Three did not, and two of those three are the
// most informative results in the experiment.
//
// HELD
//   P1  70,210 (L,s,p) triples, closed form == enumeration on every one.
//   P2  21 modes, 126 MACs of setup, relative error 5.52e-14. Against 001L's
//       558,256-MAC Jacobi setup: 4,430x.
//   P3  Exact at all five sizes: 8/16/32/64/128. The sweep shows the
//       eigensolver path counting 65 where the law says 64 at n = 193, and
//       the analytic path counting 64, so the 001L artifact was the gate.
//   P4  Restricted stencil 113 MACs/step against 235 for the full grid. The
//       honest undamped advantage is 1.79x, not 001L's 3.73x.
//   P5  Asymmetry 0.0226 of a 0.288 scale; weighted residual 1.39e-17.
//   P6  Heterogeneous modal error 3.86e-13.
//   P8  Bb is EXACTLY a scalar multiple of I -- off-diagonal and diagonal
//       spread both bit-exactly 0.0, which is the structural claim. The
//       commutator is 0.0 on GCC 13.3 and 3.11e-18 on the CI GCC, the
//       difference being FMA contraction rather than structure; the test now
//       bounds it against the operands instead of asserting 0.0.
//       Congruence off-diagonal 8.33e-16, decay spread 4.66e-15, decay
//       exactly 0.8 = 1 - a dt.
//   P9  3.66e-14 at T=400, 4.47e-14 at T=4000, 84 MACs/step against 113.
//   P11 Symmetric source: closure 12 of 23. One-sided: 23. Commutator
//       8.35e-04, so symmetry rather than weakness is what preserves it.
//   P12 Commutator max 0.0256 in exactly 2 entries of 529; closure 23;
//       dim R(A,B) = 46 = 2 dim V exactly.
//   P13 Closure 23 from 46 words; modal error 0.128.
//   P14 PML inside the region: closure 23, error 0.421. A far-side PML
//       changes the region's operators by exactly 0.0.
//   P15 Slope 0.978, correlation 0.99981 across four decades.
//   P16 The bound held wherever checked, with equality.
//
// REFUTED
//   P7  Predicted 23 modes under heterogeneity; measured 20. The three
//       dropped gains are 4.21e-26, 4.15e-20 and 2.91e-14 against a largest
//       of 0.155, and retaining all 23 gives 4.40e-13 rather than 3.86e-13 --
//       slightly worse, so they carry nothing. Heterogeneity eliminates
//       dimensions after all; it simply does not do so by exact
//       divisibility.
//
//   P10 (second half) Predicted the fit's condition estimate would fall by
//       100x; it ROSE, 3.69e10 -> 2.01e11, while the relative error fell
//       3.049 -> 1.59e-05. The conditioning of the fit is therefore not what
//       governs the recursion's accuracy. This corrects 001L's own stated
//       diagnosis: the cause was marginal stability, and the condition
//       number was a coincidental correlate of it in a single measurement.
//
//   P17 (the review's N5) Predicted no partial structure survives piecewise
//       damping -- that part held -- but the cross-family collapse was
//       sharper than expected: slope 0.372 and correlation 0.777 over the
//       sweep, with error/commutator spanning 4.1 to 414, and piecewise
//       damping showing a SMALLER commutator than random damping with a
//       LARGER error.
//
// A pricing detail found while measuring: the eigensolver path charges 4
// MACs per mode per step on an undamped system where the analytic path
// charges 3, because V^T Bb V returns 1 +/- 1e-16 rather than exactly 1 and
// the decay multiply cannot be proved unnecessary. A 33% penalty for not
// being able to certify a structure the analytic construction knows.
//
// A precision boundary found in the single-precision build: P2's analytic
// model agrees with the stepper to 5.52e-14 in double but only 2.77e-05 in
// float, while the eigensolver path stays at 2.95e-14 in both. The analytic
// eigenvalues are exact and the float stepper is not the exact chain, so the
// two disagree by the stepper's own error; the eigensolver tracks it closely
// because it inherited that error. The analytic construction models the
// intended system, the eigensolver models the realized one, and in reduced
// precision those differ.
//
// Not run: N9 (incremental closure repair), N10 (multidimensional grids).
// ==========================================================================

#include <doctest/doctest.h>

#include "damped_closure.hpp"
#include "op_cost.hpp"
#include "transfer_compression.hpp"

#include "medium/pml.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace wavelab;

using wlop::extract_A;
using wlop::make_grid;
using wlop::pick_dt;

namespace {

constexpr Index NCELL   = 49;
constexpr Index BARRIER = 24;
constexpr std::size_t NS      = 49;
constexpr std::size_t RLO     = 25;   // first cell of the observable region
constexpr std::size_t RHI     = 47;   // last  cell of the observable region
constexpr std::size_t RDIM    = 23;
constexpr std::size_t CHAIN_L = 24;   // RDIM + 1, the pinned-chain period
constexpr std::size_t SRC     = 29;
constexpr std::size_t PROBE   = 33;
constexpr std::size_t SOFF    = SRC   - static_cast<std::size_t>(BARRIER);  // 5
constexpr std::size_t POFF    = PROBE - static_cast<std::size_t>(BARRIER);  // 9
// Tolerances that depend on the arithmetic rather than on the method. The
// probed operator IS the stepper, so in a single-precision build its
// coefficients carry float round-off and nothing derived from it can agree
// with it more closely than that. Where a prediction is about structure the
// tolerance is exact in both builds; where it is about agreement with the
// stepper's own numbers, it is not.
constexpr bool SINGLE = sizeof(Real) == 4u;
constexpr double TOL_ANALYTIC = SINGLE ? 1e-4 : 1e-10;
constexpr double TOL_DECAY    = SINGLE ? 1e-6 : 1e-12;

constexpr std::size_t HORIZON = 400;
constexpr std::size_t LONG_T  = 4000;

// Region-local indices (0-based within the 23 cells).
constexpr std::size_t SRC_R   = SRC   - RLO;   // 4
constexpr std::size_t PROBE_R = PROBE - RLO;   // 8

Medium<1> make_medium(Grid<1> const& g, std::vector<double> const& cs,
                      std::vector<double> const& as) {
    auto med = Medium<1>::uniform(g, Real{1}, Real{0});
    for (std::size_t i = 0; i < cs.size(); ++i) {
        med.c.data()[i]     = static_cast<Real>(cs[i]);
        med.alpha.data()[i] = static_cast<Real>(as[i]);
    }
    return med;
}

// Speed profile: unit speed everywhere, a bit-exact zero-speed barrier.
std::vector<double> speeds_uniform() {
    std::vector<double> c(NS, 1.0);
    c[static_cast<std::size_t>(BARRIER)] = 0.0;
    return c;
}

// Heterogeneous but strictly positive inside the region, still barriered.
std::vector<double> speeds_hetero() {
    std::vector<double> c = speeds_uniform();
    for (std::size_t i = RLO; i <= RHI; ++i) {
        double const t = static_cast<double>(i - RLO)
                       / static_cast<double>(RDIM - 1u);
        c[i] = 0.55 + 0.40 * std::sin(6.0 * t + 0.7);   // in [0.15, 0.95]
    }
    return c;
}

struct Case {
    std::vector<std::vector<double>> A;
    wldc::Blocks blk;
    std::vector<std::vector<double>> K;
    std::vector<std::vector<double>> Bb;
    wlcost::Sparse restricted;     // the fair baseline operator
    double dt = 0.0;
    bool ok = false;
};

Case build(std::vector<double> const& cs, std::vector<double> const& as) {
    Case cse;
    auto const g = make_grid(NCELL);
    auto const med = make_medium(g, cs, as);
    Real const dt = pick_dt(g, med.max_c());
    if (!damped_cfl_satisfied<1>(g, med.max_c(), med.max_alpha(), dt)) {
        return cse;
    }
    cse.dt = static_cast<double>(dt);
    cse.A = extract_A(med, g, dt);
    cse.blk = wldc::region_blocks(cse.A, NS, RLO, RHI);
    cse.K = wldc::spatial_K(cse.blk);
    cse.Bb = cse.blk.Bb;
    cse.restricted = wlcost::to_sparse(wldc::stacked_restricted(cse.blk));
    cse.ok = true;
    return cse;
}

// The reference: the restricted stencil itself, stepped as a sparse operator
// so op_cost prices it on the same scale as every compressed method.
// Source enters additively into the new field; the observable is read from
// the new field. That is exactly the convention the modal recursions use.
wltf::Conv run_restricted(wlcost::Sparse const& S,
                          std::vector<double> const& u) {
    wltf::Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<double> x(S.dim, 0.0);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        x[SRC_R] += u[t];
        r.obs[t] = x[PROBE_R];
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

double relative(std::vector<double> const& a, std::vector<double> const& b) {
    double const den = wlcost::worst_abs(b);
    if (!(den > 0.0)) return wlcost::worst_abs(a);
    return wlcost::worst_diff(a, b) / den;
}

// Eigenbasis of a symmetric restricted operator, ordered as the sine basis
// orders it: the eigenvalue nearest zero is mode 1.
wltf::Eigen ordered_eigen(std::vector<std::vector<double>> const& S) {
    auto e = wltf::jacobi_sym(S);
    std::size_t const n = e.values.size();
    std::vector<std::size_t> idx(n);
    for (std::size_t i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) {
        return e.values[a] > e.values[b];
    });
    wltf::Eigen out;
    out.macs = e.macs;
    out.values.resize(n);
    out.vectors.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        out.values[i]  = e.values[idx[i]];
        out.vectors[i] = e.vectors[idx[i]];
    }
    return out;
}

double max_offdiag(std::vector<std::vector<double>> const& R) {
    double w = 0.0;
    for (std::size_t i = 0; i < R.size(); ++i)
        for (std::size_t j = 0; j < R.size(); ++j)
            if (i != j) w = std::max(w, std::abs(R[i][j]));
    return w;
}

std::size_t count_nonzero(std::vector<std::vector<double>> const& X,
                          double tol) {
    std::size_t k = 0;
    for (auto const& row : X)
        for (double v : row)
            if (std::abs(v) > tol) ++k;
    return k;
}

std::vector<std::vector<double>> commutator_matrix(
        std::vector<std::vector<double>> const& X,
        std::vector<std::vector<double>> const& Y) {
    std::size_t const n = X.size();
    std::vector<std::vector<double>> C(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < n; ++k)
                s += X[i][k] * Y[k][j] - Y[i][k] * X[k][j];
            C[i][j] = s;
        }
    return C;
}

std::vector<double> unit_at(std::size_t n, std::size_t i) {
    std::vector<double> v(n, 0.0);
    v[i] = 1.0;
    return v;
}

} // namespace

// --------------------------------------------------------------------------
// P1 -- the closed form against exhaustive divisibility.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: the accessibility law is an identity, not a fit") {
    CHECK(wldc::accessible_modes(CHAIN_L, SOFF, POFF) == 21u);
    CHECK(wldc::accessible_modes_enumerated(CHAIN_L, SOFF, POFF) == 21u);

    // The sweep geometry of 001L's bench used s = 4, p = 8 and measured 16
    // modes. The closed form must reproduce that too, otherwise the two
    // numbers in that report really were a discrepancy rather than geometry.
    CHECK(wldc::accessible_modes(CHAIN_L, 4u, 8u) == 16u);

    std::size_t checked = 0, worst_L = 0;
    bool all = true;
    for (std::size_t L = 2; L <= 60u; ++L)
        for (std::size_t s = 1; s < L; ++s)
            for (std::size_t p = 1; p < L; ++p) {
                ++checked;
                if (wldc::accessible_modes(L, s, p)
                    != wldc::accessible_modes_enumerated(L, s, p)) {
                    all = false;
                    worst_L = L;
                }
            }
    MESSAGE("closed form vs enumeration: " << checked << " triples checked");
    CHECK(all);
    CHECK(worst_L == 0u);
    // sum_{L=2}^{60} (L-1)^2 = 70210. The first draft of this test said
    // 35990, which was an arithmetic slip in the test's own bookkeeping and
    // not a statement about the law; the identity held for every triple.
    CHECK(checked == 70210u);
}

// --------------------------------------------------------------------------
// N1 / P2 / P4 -- the analytic construction, and the honest baseline.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: analytic modal construction and the fair baseline") {
    auto const cse = build(speeds_uniform(), std::vector<double>(NS, 0.0));
    REQUIRE(cse.ok);
    REQUIRE(cse.blk.dim == RDIM);

    // The undamped region: Bb must be the identity exactly.
    CHECK(wldc::max_abs(cse.Bb) == 1.0);
    std::vector<std::vector<double>> I_resid = cse.Bb;
    for (std::size_t i = 0; i < RDIM; ++i) I_resid[i][i] -= 1.0;
    CHECK(wldc::max_abs(I_resid) == 0.0);

    // P4: the fair baseline. 001L charged 235 MACs per step for the whole
    // grid; this is the same stencil restricted to what the observable can
    // actually reach.
    double const per_step = static_cast<double>(cse.restricted.nnz);
    MESSAGE("restricted-region stencil: " << cse.restricted.nnz
            << " MACs/step (001L charged 235 for the full grid)");
    CHECK(per_step > 100.0);
    CHECK(per_step < 130.0);

    auto const u = wlcost::excitation(HORIZON, 20260101u);
    auto const ref = run_restricted(cse.restricted, u);

    // P2: no eigensolver anywhere. mu = (c dt / dx)^2.
    double const mu = cse.dt * cse.dt;
    unsigned long long const before = wlcost::g_macs;
    auto const am = wldc::analytic_modal(CHAIN_L, mu, 1.0, SOFF, POFF);
    unsigned long long const setup = wlcost::g_macs - before;
    auto const ares = wldc::run_dmodal(am, u);
    double const rel = relative(ares.obs, ref.obs);

    MESSAGE("analytic modal: " << am.modes << " modes, setup " << setup
            << " MACs, rel " << rel);
    CHECK(am.modes == 21u);
    // 5.52e-14 in double, 2.77e-05 in single. The gap is not the model's: the
    // analytic eigenvalues are exact mathematics, while in a single-precision
    // build the stepper's own coefficients are not, so the two disagree by
    // the stepper's discretization of itself. The eigensolver path, which
    // reads its eigenvalues OFF that same float operator, stays at 2.95e-14
    // in both builds -- see the uniform-damping case below. Closing this
    // would mean deciding which of the two is the reference, and this
    // experiment does not settle that.
    CHECK(rel < TOL_ANALYTIC);
    CHECK(setup < 1000u);

    // The honest advantage against the honest baseline.
    double const ratio = per_step
        / (static_cast<double>(ares.exec_macs) / static_cast<double>(HORIZON));
    MESSAGE("advantage over the restricted stencil: " << ratio << "x");
    CHECK(ratio > 1.5);   // P4: predicted band, against the honest baseline
    CHECK(ratio < 2.0);
}

// --------------------------------------------------------------------------
// P3 -- exact integer selection removes the gate artifact.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: integer mode selection has no threshold to misfire") {
    // 001L's bench placed the source and probe at lo + span/6 and lo + span/3
    // of each region. Offsets from the pinning node, which is what the law
    // takes, are therefore span/6 + 1 and span/3 + 1.
    std::size_t const sizes[5] = {25u, 49u, 97u, 193u, 385u};
    std::size_t const expect[5] = {8u, 16u, 32u, 64u, 128u};
    for (std::size_t k = 0; k < 5u; ++k) {
        std::size_t const region = (sizes[k] - 1u) / 2u - 1u;
        std::size_t const L = region + 1u;
        std::size_t const s = region / 6u + 1u;
        std::size_t const p = region / 3u + 1u;
        std::size_t const law = wldc::accessible_modes(L, s, p);
        auto const m = wldc::analytic_modal(L, 0.16, 1.0, s, p);
        MESSAGE("n=" << sizes[k] << " region=" << region << " law=" << law
                << " analytic=" << m.modes);
        CHECK(m.modes == law);
        CHECK(law == expect[k]);
    }
}

// --------------------------------------------------------------------------
// N2 / P5 / P6 / P7 -- heterogeneous wave speed and weighted symmetry.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: weighted symmetrization of a heterogeneous region") {
    auto const cse = build(speeds_hetero(), std::vector<double>(NS, 0.0));
    REQUIRE(cse.ok);

    double const scale = wldc::max_abs(cse.K);
    double const asym = wldc::asymmetry(cse.K);
    MESSAGE("heterogeneous K: max " << scale << ", asymmetry " << asym);
    CHECK(asym > 1e-3 * scale);          // P5, first half

    auto const w = wldc::weight_symmetrize(cse.K);
    REQUIRE(w.ok);
    double const tscale = wldc::max_abs(w.Ktil);
    MESSAGE("weighted Ktil: max " << tscale << ", residual " << w.residual);
    CHECK(w.residual < 1e-12 * tscale);  // P5, second half

    auto const eig = ordered_eigen(w.Ktil);
    REQUIRE(eig.values.size() == RDIM);

    // P6: the transform must be applied to the source and observable too.
    double const win_scale  = 1.0 / std::sqrt(w.s[SRC_R]);
    double const wout_scale = std::sqrt(w.s[PROBE_R]);
    auto const dm = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 1e-12,
                                       win_scale, wout_scale);

    auto const u = wlcost::excitation(HORIZON, 20260102u);
    auto const ref = run_restricted(cse.restricted, u);
    auto const got = wldc::run_dmodal(dm, u);
    double const rel = relative(got.obs, ref.obs);
    MESSAGE("heterogeneous modal: " << dm.modes << " modes, rel " << rel
            << ", " << got.exec_macs << " MACs vs stencil "
            << ref.exec_macs);
    CHECK(rel < 1e-9);                   // P6

    // P7 REFUTED. Predicted: heterogeneity leaves no exact nodes, so all 23
    // modes carry gain and no dimension is eliminated. Measured: 20 modes.
    // Three are dropped even at a 1e-12 gate. The question that decides
    // whether that is a real elimination or a gate artifact is whether
    // keeping them changes the answer, so that is measured here rather than
    // argued: a gate of exactly 0 retains everything.
    auto const dm_all = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 0.0,
                                           win_scale, wout_scale);
    auto const all_res = wldc::run_dmodal(dm_all, u);
    double const rel_all = relative(all_res.obs, ref.obs);

    std::vector<double> gains;
    for (std::size_t j = 0; j < RDIM; ++j)
        gains.push_back(std::abs(eig.vectors[j][SRC_R]
                                 * eig.vectors[j][PROBE_R]));
    std::sort(gains.begin(), gains.end());
    MESSAGE("three smallest gains: " << gains[0] << " " << gains[1] << " "
            << gains[2] << "; largest " << gains[RDIM - 1u]);
    MESSAGE("all " << dm_all.modes << " modes: rel " << rel_all
            << " (gated " << dm.modes << " modes: rel " << rel << ")");
    CHECK(dm_all.modes == RDIM);
    CHECK(dm.modes < RDIM);
    // If the dropped modes mattered, retaining them would improve the error.
    CHECK(rel_all > rel / 100.0);
}

// --------------------------------------------------------------------------
// N3 / P8 / P9 -- uniform damping.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: uniform damping preserves independent sections") {
    std::vector<double> a(NS, 0.5);
    auto const cse = build(speeds_uniform(), a);
    REQUIRE(cse.ok);

    // P8: exact commutation. The claim is structural, so it is tested
    // structurally. Bb being exactly a scalar multiple of the identity is a
    // bit-exact property of the probed operator and is the actual reason the
    // two commute; it is what is asserted exactly here.
    double const beta = cse.Bb[0][0];
    double worst_off = 0.0, worst_diag = 0.0;
    for (std::size_t i = 0; i < RDIM; ++i) {
        worst_diag = std::max(worst_diag, std::abs(cse.Bb[i][i] - beta));
        for (std::size_t j = 0; j < RDIM; ++j)
            if (i != j) worst_off = std::max(worst_off, std::abs(cse.Bb[i][j]));
    }
    MESSAGE("Bb - beta*I: off-diagonal " << worst_off << ", diagonal spread "
            << worst_diag);
    CHECK(worst_off == 0.0);
    CHECK(worst_diag == 0.0);

    // The commutator itself is algebraically zero and cancels to the last
    // bit of the operands -- but NOT necessarily to exactly 0.0. The two
    // products K_ij*beta and beta*K_ij are accumulated at different k in the
    // same running sum, and a compiler that contracts one of them into an FMA
    // and not the other leaves a residue. This project's CI GCC does exactly
    // that and returns 3.11e-18 where the local GCC 13.3 returns 0.0. The
    // first draft of this test asserted == 0.0 and so was testing
    // -ffp-contract, not the operators. Bounded against the operands instead.
    double const comm = wldc::commutator_norm(cse.K, cse.Bb);
    double const unit = wldc::max_abs(cse.K) * std::abs(beta);
    MESSAGE("uniform damping commutator: " << comm << " (operand scale "
            << unit << ")");
    CHECK(comm <= 1e-15 * unit);

    auto const eig = ordered_eigen(cse.K);
    auto const R = wldc::congruence(eig, cse.Bb);
    double const off = max_offdiag(R);
    MESSAGE("off-diagonal of V^T Bb V: " << off);
    CHECK(off < 1e-14);

    auto const dm = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 1e-12);
    MESSAGE("retained modes " << dm.modes << ", decay spread "
            << dm.diagspread << ", decay " << dm.decay[0]);
    CHECK(dm.modes == 21u);
    CHECK(dm.diagspread < 1e-14);

    // The decay must be 1 - a dt, read back from the probed operator.
    CHECK(dm.decay[0]
          == doctest::Approx(1.0 - 0.5 * cse.dt).epsilon(TOL_DECAY));

    // P9: exact at both horizons, 4 MACs per mode per step.
    for (std::size_t T : {HORIZON, LONG_T}) {
        auto const u = wlcost::excitation(T, 20260103u);
        auto const ref = run_restricted(cse.restricted, u);
        auto const got = wldc::run_dmodal(dm, u);
        double const rel = relative(got.obs, ref.obs);
        double const per = static_cast<double>(got.exec_macs)
                         / static_cast<double>(T);
        MESSAGE("T=" << T << ": rel " << rel << ", " << per
                << " MACs/step vs " << cse.restricted.nnz);
        CHECK(rel < 1e-10);
        CHECK(per == doctest::Approx(4.0 * static_cast<double>(dm.modes)));
        CHECK(per < static_cast<double>(cse.restricted.nnz));
    }
}

// --------------------------------------------------------------------------
// P10 -- the diagnosis test: does damping rescue the companion form?
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: damping and the companion form 001L refuted") {
    auto const u = wlcost::excitation(HORIZON, 20260104u);

    struct Outcome { double rel; double cond; double resid; };
    auto measure = [&](double alpha) {
        std::vector<double> a(NS, alpha);
        auto const cse = build(speeds_uniform(), a);
        REQUIRE(cse.ok);
        // Impulse response of the restricted region.
        std::vector<double> imp(HORIZON, 0.0);
        imp[0] = 1.0;
        auto const h = run_restricted(cse.restricted, imp);
        auto const rec = wltf::fit_recurrence(h.obs, 42u);
        auto const got = wltf::run_recurrence(rec, u);
        auto const ref = run_restricted(cse.restricted, u);
        return Outcome{relative(got.obs, ref.obs), rec.cond_estimate,
                       rec.fit_residual};
    };

    auto const undamped = measure(0.0);
    auto const damped   = measure(0.5);

    MESSAGE("companion form, undamped: rel " << undamped.rel << ", cond "
            << undamped.cond << ", fit residual " << undamped.resid);
    MESSAGE("companion form, damped:   rel " << damped.rel << ", cond "
            << damped.cond << ", fit residual " << damped.resid);

    // 001L's refutation must reproduce here, on the restricted operator.
    CHECK(undamped.rel > 1.0);

    // P10, first half HELD: if marginal stability was the cause, damping is
    // the cure. 3.05 -> 1.59e-05, a factor of about 1.9e5.
    CHECK(damped.rel < 1e-2);

    // P10, second half REFUTED, and the refutation corrects this project's
    // own earlier wording. 001L attributed the companion form's failure to
    // "condition 3.69e10". Here accuracy improves by five orders of
    // magnitude while the least-squares condition estimate RISES, from
    // 3.69e10 to 2.01e11. The conditioning of the fit is therefore not the
    // quantity that governs the recursion's accuracy; the pole radius is.
    // The fit residual, which measures how well the model reproduces the
    // kernel it was fitted to, does improve -- that is the honest
    // correlate, and it is asserted instead.
    CHECK(damped.cond > undamped.cond);
    CHECK(damped.resid < undamped.resid / 100.0);
}

// --------------------------------------------------------------------------
// N4 / P11 -- reflection-symmetric damping keeps sectors.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: reflection symmetry preserves a joint invariant") {
    std::vector<double> a(NS, 0.0);
    for (std::size_t i = RLO; i <= RHI; ++i) {
        double const d = std::abs(static_cast<double>(i)
                                - static_cast<double>(RLO + RHI) / 2.0);
        a[i] = 0.1 + 0.3 * d / static_cast<double>(RDIM);
    }
    auto const cse = build(speeds_uniform(), a);
    REQUIRE(cse.ok);

    double const comm = wldc::commutator_norm(cse.K, cse.Bb);
    MESSAGE("reflection-symmetric damping commutator: " << comm);
    CHECK(comm > 0.0);

    // A reflection-symmetric excitation: offsets 4 and 18 straddle the
    // region's centre index 11.
    std::vector<double> bsym(RDIM, 0.0);
    bsym[4] = 1.0;
    bsym[RDIM - 1u - 4u] = 1.0;
    auto const sym = wldc::joint_closure(cse.K, cse.Bb, bsym);

    auto const one = wldc::joint_closure(cse.K, cse.Bb, unit_at(RDIM, SRC_R));

    MESSAGE("joint closure: symmetric source " << sym.dim
            << ", one-sided source " << one.dim << " of " << RDIM);
    CHECK(sym.dim <= 12u);
    CHECK(one.dim == RDIM);
}

// --------------------------------------------------------------------------
// N5 / P12 -- piecewise damping: localized commutator, full closure.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: piecewise damping localizes but does not compress") {
    std::vector<double> a(NS, 0.0);
    for (std::size_t i = RLO; i <= RHI; ++i) a[i] = (i < 36u) ? 0.2 : 0.6;
    auto const cse = build(speeds_uniform(), a);
    REQUIRE(cse.ok);

    auto const C = commutator_matrix(cse.K, cse.Bb);
    double const cmax = wldc::max_abs(C);
    std::size_t const nz = count_nonzero(C, 1e-14 * std::max(cmax, 1e-30));
    MESSAGE("piecewise commutator: max " << cmax << ", " << nz
            << " nonzero entries in " << (RDIM * RDIM));
    CHECK(cmax > 0.0);
    CHECK(nz <= 4u);

    auto const V = wldc::joint_closure(cse.K, cse.Bb, unit_at(RDIM, SRC_R));
    auto const Konly = wldc::krylov_closure(cse.K, unit_at(RDIM, SRC_R));
    MESSAGE("closure: joint " << V.dim << ", K alone " << Konly.dim);
    CHECK(V.dim == RDIM);

    // P16, on this case: the bound must hold against the measured reachable
    // dimension of the stacked restricted operator.
    auto const Ast = wldc::stacked_restricted(cse.blk);
    std::vector<double> b0(2u * RDIM, 0.0);
    b0[SRC_R] = 1.0;
    std::size_t const reach = wlop::krylov_dim(Ast, b0);
    MESSAGE("dim R(A,B) = " << reach << ", bound 2 dim V = " << (2u * V.dim));
    CHECK(reach <= 2u * V.dim);
}

// --------------------------------------------------------------------------
// N6 / P13 -- random nonuniform damping.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: random nonuniform damping destroys the sections") {
    std::vector<double> a(NS, 0.0);
    unsigned long long seed = 987654321ull;
    for (std::size_t i = RLO; i <= RHI; ++i) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        double const r = static_cast<double>((seed >> 33) % 1000u) / 1000.0;
        a[i] = 0.05 + 0.55 * r;
    }
    auto const cse = build(speeds_uniform(), a);
    REQUIRE(cse.ok);

    double const comm = wldc::commutator_norm(cse.K, cse.Bb);
    MESSAGE("random damping commutator: " << comm
            << ", max|K| " << wldc::max_abs(cse.K));
    CHECK(comm > 0.0);

    auto const V = wldc::joint_closure(cse.K, cse.Bb, unit_at(RDIM, SRC_R));
    MESSAGE("joint closure dim " << V.dim << " of " << RDIM
            << " from " << V.words << " words");
    CHECK(V.dim == RDIM);

    auto const eig = ordered_eigen(cse.K);
    auto const dm = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 1e-12);
    auto const u = wlcost::excitation(HORIZON, 20260106u);
    auto const ref = run_restricted(cse.restricted, u);
    auto const got = wldc::run_dmodal(dm, u);
    double const rel = relative(got.obs, ref.obs);
    MESSAGE("diagonal-approximation modal: rel " << rel
            << ", off-diagonal " << dm.offdiag
            << ", decay spread " << dm.diagspread);
    CHECK(rel > 1e-3);
    CHECK(rel < 1e1);
}

// --------------------------------------------------------------------------
// N7 / P14 -- a PML that reaches into the observable region.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: a PML inside the region leaves no structural block") {
    auto const g = make_grid(NCELL);
    auto med = make_medium(g, speeds_uniform(), std::vector<double>(NS, 0.0));
    PmlSpec spec;
    spec.cells = 6;
    spec.alpha_max_factor = 4.0_r;
    apply_pml<1>(med, spec);

    std::vector<double> a(NS, 0.0);
    for (std::size_t i = 0; i < NS; ++i)
        a[i] = static_cast<double>(med.alpha.data()[i]);
    MESSAGE("PML alpha at cells 42..48: " << a[42] << " " << a[43] << " "
            << a[44] << " " << a[45] << " " << a[46] << " " << a[47] << " "
            << a[48]);

    auto const cse = build(speeds_uniform(), a);
    REQUIRE(cse.ok);

    double const comm = wldc::commutator_norm(cse.K, cse.Bb);
    CHECK(comm > 0.0);

    auto const V = wldc::joint_closure(cse.K, cse.Bb, unit_at(RDIM, SRC_R));
    MESSAGE("PML joint closure dim " << V.dim << " of " << RDIM);
    CHECK(V.dim == RDIM);

    auto const eig = ordered_eigen(cse.K);
    auto const dm = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 1e-12);
    auto const u = wlcost::excitation(HORIZON, 20260107u);
    auto const ref = run_restricted(cse.restricted, u);
    auto const got = wldc::run_dmodal(dm, u);
    double const rel = relative(got.obs, ref.obs);
    MESSAGE("PML modal error: " << rel);
    CHECK(rel > 1e-3);

    // The other half of P14: a PML confined to the far side of the barrier
    // leaves the region's operators untouched, bit for bit.
    std::vector<double> far(NS, 0.0);
    for (std::size_t i = 0; i < 8u; ++i) far[i] = a[i];
    auto const cfar = build(speeds_uniform(), far);
    REQUIRE(cfar.ok);
    auto const base = build(speeds_uniform(), std::vector<double>(NS, 0.0));
    REQUIRE(base.ok);
    double worst = 0.0;
    for (std::size_t i = 0; i < RDIM; ++i)
        for (std::size_t j = 0; j < RDIM; ++j) {
            worst = std::max(worst, std::abs(cfar.K[i][j] - base.K[i][j]));
            worst = std::max(worst, std::abs(cfar.Bb[i][j] - base.Bb[i][j]));
        }
    MESSAGE("far-side PML changes the region's operators by: " << worst);
    CHECK(worst == 0.0);
}

// --------------------------------------------------------------------------
// N8 / P15 -- is the commutator a usable dispatcher feature?
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: modal error tracks the commutator norm") {
    double const contrasts[5] = {1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
    std::vector<double> lx, ly;
    for (double d : contrasts) {
        std::vector<double> a(NS, 0.0);
        for (std::size_t i = RLO; i <= RHI; ++i)
            a[i] = 0.2 + d * static_cast<double>(i - RLO);
        auto const cse = build(speeds_uniform(), a);
        REQUIRE(cse.ok);
        double const comm = wldc::commutator_norm(cse.K, cse.Bb);
        auto const eig = ordered_eigen(cse.K);
        auto const dm = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 1e-12);
        auto const u = wlcost::excitation(HORIZON, 20260108u);
        auto const ref = run_restricted(cse.restricted, u);
        auto const got = wldc::run_dmodal(dm, u);
        double const rel = relative(got.obs, ref.obs);
        MESSAGE("contrast " << d << ": commutator " << comm
                << ", modal rel " << rel);
        if (comm > 0.0 && rel > 0.0) {
            lx.push_back(std::log10(comm));
            ly.push_back(std::log10(rel));
        }
    }
    REQUIRE(lx.size() >= 4u);

    double mx = 0.0, my = 0.0;
    for (std::size_t i = 0; i < lx.size(); ++i) { mx += lx[i]; my += ly[i]; }
    mx /= static_cast<double>(lx.size());
    my /= static_cast<double>(ly.size());
    double sxy = 0.0, sxx = 0.0, syy = 0.0;
    for (std::size_t i = 0; i < lx.size(); ++i) {
        sxy += (lx[i] - mx) * (ly[i] - my);
        sxx += (lx[i] - mx) * (lx[i] - mx);
        syy += (ly[i] - my) * (ly[i] - my);
    }
    double const slope = sxy / sxx;
    double const corr = sxy / std::sqrt(sxx * syy);
    MESSAGE("log-log slope " << slope << ", correlation " << corr);
    CHECK(slope > 0.8);
    CHECK(slope < 1.2);
    CHECK(corr > 0.99);
}

// --------------------------------------------------------------------------
// P17 -- the commutator does not transfer across medium families.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-001N: the commutator is not a cross-family predictor") {
    // std::string, not char const*: doctest MESSAGE prints a raw
    // pointer for the latter, which is how 001J lost a label.
    struct Row { std::string name; double comm; double rel; };
    std::vector<Row> rows;

    auto measure = [&](std::string const& name,
                       std::vector<double> const& alpha) {
        auto const cse = build(speeds_uniform(), alpha);
        REQUIRE(cse.ok);
        double const comm = wldc::commutator_norm(cse.K, cse.Bb);
        auto const eig = ordered_eigen(cse.K);
        auto const dm = wldc::build_dmodal(eig, cse.Bb, SRC_R, PROBE_R, 1e-12);
        auto const u = wlcost::excitation(HORIZON, 20260111u);
        auto const ref = run_restricted(cse.restricted, u);
        auto const got = wldc::run_dmodal(dm, u);
        rows.push_back(Row{name, comm, relative(got.obs, ref.obs)});
    };

    std::vector<double> piece(NS, 0.0);
    for (std::size_t i = RLO; i <= RHI; ++i) piece[i] = (i < 36u) ? 0.2 : 0.6;
    measure("piecewise", piece);

    std::vector<double> rnd(NS, 0.0);
    unsigned long long seed = 987654321ull;
    for (std::size_t i = RLO; i <= RHI; ++i) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        double const r = static_cast<double>((seed >> 33) % 1000u) / 1000.0;
        rnd[i] = 0.05 + 0.55 * r;
    }
    measure("random", rnd);

    auto const g = make_grid(NCELL);
    auto med = make_medium(g, speeds_uniform(), std::vector<double>(NS, 0.0));
    PmlSpec spec;
    spec.cells = 6;
    apply_pml<1>(med, spec);
    std::vector<double> pml(NS, 0.0);
    for (std::size_t i = 0; i < NS; ++i)
        pml[i] = static_cast<double>(med.alpha.data()[i]);
    measure("pml", pml);

    REQUIRE(rows.size() == 3u);
    double lo = 0.0, hi = 0.0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        double const ratio = rows[i].rel / rows[i].comm;
        MESSAGE(rows[i].name << ": commutator " << rows[i].comm << ", rel "
                << rows[i].rel << ", ratio " << ratio);
        if (i == 0u) { lo = hi = ratio; }
        lo = std::min(lo, ratio);
        hi = std::max(hi, ratio);
    }
    MESSAGE("ratio spread across families: " << (hi / lo) << "x");
    CHECK(hi / lo > 3.0);

    // The inversion: a smaller commutator with a larger error.
    CHECK(rows[0].comm < rows[1].comm);
    CHECK(rows[0].rel  > rows[1].rel);
}
