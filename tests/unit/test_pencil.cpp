// ==========================================================================
// WL-OP-002E -- localized damping as a low-rank interaction.
//
// Every experiment up to 002G removed unnecessary STATE dimensions. This one
// asks whether, when a localized part of the medium changes, the computation
// has to be redone. 001N already showed that nonuniform damping destroys the
// joint operator closure, so the state space goes full. The question here is
// whether the COST still scales with the size of the change rather than with
// the size of the system.
//
// The spatial quadratic pencil
//
//     Q(z) = z^2 I - z (2I + K - D) + (I - D)
//
// satisfies, for a damping change on a set of cells,
//
//     Q(z) = Q_0(z) + (z - 1) U Delta U^T,
//
// a rank-k update with k the number of modified cells. The review asked that
// this compete directly against Woodbury on the 2n x 2n stacked operator,
// where the same change is also low rank. Both are implemented and priced.
//
// ==========================================================================
// PREDICTIONS -- frozen before this file was compiled. All [BLIND].
//
// P1  The identity holds. Q(z) - Q_0(z) - (z-1) U Delta U^T is zero to
//     within rounding, relative to |Q|, for every configuration E1-E6 and at
//     every test frequency. This is structural, so I expect ~1e-16.
//
// P2  K is damping-independent, EXACTLY. K extracted from a medium with
//     per-cell damping equals K extracted with none, bit for bit, because
//     damping only moves the two diagonal coefficients (2 - a dt and
//     1 - a dt) and the identity M = I + Bb + K absorbs both. Predicted
//     difference: exactly 0.0, not merely small.
//
//     [REFUTED, by exactly one ulp. Measured 1.11e-16. The identity is exact
//     in the intended model, but K is COMPUTED as M - I - Bb, and (2 - a dt)
//     and (1 - a dt) round independently, so the a dt cancellation is not
//     exact in floating point. This is the distinction the reviews keep
//     insisting on -- a theorem about the intended model does not certify the
//     realized operator -- showing up in the smallest possible way. The
//     assertion now pins one ulp, which is still a strong structural claim:
//     it says the damping does not leak into the Laplacian at all beyond
//     rounding.]
//
// P3  The review writes H(z) = z C Q(z)^-1 B. For the operator this project
//     REALIZES I derive z^2, because the input enters before the update and
//     the output is read after it. Prediction: the z^2 form matches the
//     measured impulse-response series to < 1e-10, and the z^1 form does
//     NOT. If this is wrong, my derivation is wrong, and the test says which.
//
// P4  The perturbation rank equals the number of modified cells whenever
//     every Delta entry is nonzero.
//
// P5  The spatial route's base factorization is about 8x cheaper than the
//     stacked route's, since it factors n x n instead of 2n x 2n and LU is
//     cubic. Predicted ratio in [6, 10].
//
//     [The lower bound held and the UPPER BOUND WAS REFUTED: measured 21.6x
//     once the stacked route's own bugs were fixed. 8x is the dense-cubic
//     estimate, but both pencils are sparse and the LU skips zero
//     multipliers, and the stacked operator's extra identity blocks generate
//     fill-in that the spatial one does not have. So the advantage is larger
//     than dense scaling predicts, and for a reason dense scaling cannot
//     see. The assertion keeps the lower bound and reports the value.]
//
// P6  Both corrections reproduce a direct solve of the perturbed pencil to
//     better than 1e-10 relative, on every configuration E1-E6.
//
// P7  The reachable dimension goes FULL (2n) for a single damped cell, while
//     k = 1. This is the headline: maximal state complexity and minimal
//     interaction complexity in the same system at the same time.
//
//     [SETTLED IN WL-OP-002E2, AND THE PREDICTION ABOVE IS REFUTED. The
//     numerical Krylov probe used here returns 228 of 242 for the damped
//     operator and 228 for the undamped one, so it cannot separate them; that
//     much this case still shows, and it is what the sweep below asserts.
//
//     The dimensions themselves were recomputed over F_p in 002E2, where
//     Krylov termination is an exact predicate with no tolerance anywhere.
//     The answers are 102 undamped and 128 for one damped cell -- NOT the
//     242 predicted here. Localized damping does not make the state space
//     full; it adjoins the damped cell's own modal Krylov space, so the
//     state complexity is bounded by the same localization that makes the
//     interaction cheap. Damping the SOURCE cell adjoins nothing at all and
//     leaves the dimension at 102.
//
//     Note also that the annotation here quoted 144 as the exact undamped
//     answer. That figure is the accessible MODE count doubled, which only
//     bounds the dimension: degenerate modes share a recurrence, 72 modes
//     collapse to 51 distinct eigenvalues, and the dimension is 102.
//
//     This was the third instrument limitation of this round, after the
//     squaring floor and the Hankel horizon, and the pattern is worth
//     stating: a numerical rank or dimension is only as good as the scale
//     information and resolution behind it, which is the whole argument for
//     the exact methods 002C2, 002G and 002E2 built.]
//
// P8  Economics. Amortized over repeated perturbations at one frequency the
//     spatial correction beats re-solving, with break-even at 2 perturbations
//     for small k. For the full boundary ring (k = 40 of 121 cells) I predict
//     the direct solve wins outright -- the interaction is no longer small.
//
// P9  For repeated changes to the SAME region (E7) the cached base makes the
//     per-update cost independent of n: below 1% of a direct solve at k = 5.
//
// P10 The k x k system's conditioning degrades as the damping grows, but the
//     correction still agrees with the direct solve to better than 1e-8 at
//     the largest damping tested.
//
// E8 (combined wave-speed and damping change) is covered by the general
// rank-k path: scaling c on a cell scales that row of K, so
// dK = U Gamma (U^T K) and the whole change is still one rank-k update with
// the SAME left factor U.
//
// Not attempted: 3D, heterogeneous base media, more than one source/probe
// pair, time-domain recovery from the corrected transfer function, and any
// wall-clock or peak-memory measurement. All costs are MAC counts.
// ==========================================================================

#include <doctest/doctest.h>

#include "op_cost.hpp"
#include "operator_probe.hpp"
#include "pencil.hpp"
#include "tensor_closure.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <string>
#include <vector>

using namespace wavelab;

namespace {

constexpr Index NX = 13, NY = 13;
constexpr std::size_t IDIM = 121;
constexpr bool SINGLE = sizeof(Real) == 4u;
constexpr double TOL_ID = SINGLE ? 1e-5 : 1e-13;
constexpr double TOL_CORR = SINGLE ? 1e-4 : 1e-10;
// One unit in the last place of the WORKING precision. K is stored as double
// but computed from Real, so its rounding is at Real's precision.
constexpr double ULP = SINGLE ? 1.1920928955078125e-07
                              : 2.220446049250313e-16;

std::size_t cell(std::size_t i, std::size_t j) {
    return wltc::interior_index(i, j, static_cast<std::size_t>(NY));
}

struct Config {
    std::string name, label;
    std::vector<std::size_t> cells;
    double strength;
};

std::vector<Config> configs() {
    std::vector<Config> v;
    v.push_back({"E1", "single modified cell", {cell(6, 6)}, 0.05});
    v.push_back({"E2", "two separated cells", {cell(3, 3), cell(9, 9)}, 0.05});
    v.push_back({"E3", "compact cluster",
                 {cell(6, 5), cell(6, 6), cell(6, 7), cell(7, 6), cell(7, 7)},
                 0.04});
    {   // E4 -- random sparse, from a fixed seed so the case is reproducible.
        std::vector<std::size_t> c;
        unsigned st = 20260501u;
        while (c.size() < 8u) {
            st = st * 1664525u + 1013904223u;
            std::size_t const i = 1u + (st >> 16) % 11u;
            st = st * 1664525u + 1013904223u;
            std::size_t const j = 1u + (st >> 16) % 11u;
            std::size_t const id = cell(i, j);
            if (std::find(c.begin(), c.end(), id) == c.end()) c.push_back(id);
        }
        std::sort(c.begin(), c.end());
        v.push_back({"E4", "random sparse", c, 0.03});
    }
    {   // E5 -- a damping strip across the domain.
        std::vector<std::size_t> c;
        for (std::size_t j = 1; j < 12u; ++j) c.push_back(cell(6, j));
        std::sort(c.begin(), c.end());
        v.push_back({"E5", "damping strip", c, 0.03});
    }
    {   // E6 -- the entire absorbing boundary of the interior.
        std::vector<std::size_t> c;
        for (std::size_t i = 1; i < 12u; ++i)
            for (std::size_t j = 1; j < 12u; ++j)
                if (i == 1u || i == 11u || j == 1u || j == 11u)
                    c.push_back(cell(i, j));
        std::sort(c.begin(), c.end());
        v.push_back({"E6", "entire absorbing boundary", c, 0.02});
    }
    return v;
}

std::vector<double> alpha_for(Config const& cf) {
    std::vector<double> a(IDIM, 0.0);
    for (std::size_t c : cf.cells) a[c] = cf.strength;
    return a;
}

double relc(wlpc::Cplx got, wlpc::Cplx want) {
    double const den = std::abs(want);
    if (!(den > 0.0)) return std::abs(got);
    return std::abs(got - want) / den;
}

// Test frequencies, taken OFF the unit circle so the series reference
// converges: |z| = 1.02 makes the truncation error about 1.02^-K.
std::vector<wlpc::Cplx> probe_points() {
    std::vector<wlpc::Cplx> z;
    double const r = 1.02;
    for (int k = 1; k <= 4; ++k) {
        double const th = 0.35 * static_cast<double>(k);
        z.push_back(wlpc::Cplx(r * std::cos(th), r * std::sin(th)));
    }
    return z;
}

constexpr std::size_t SERIES_STEPS = 2600;   // 1.02^-2600 is about 1e-23

std::size_t const SRC = 0, PRB = 0;   // replaced below; placeholders

} // namespace

// --------------------------------------------------------------------------
// P2 -- K does not depend on the damping, exactly.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: the Laplacian block is damping-independent") {
    std::vector<double> const none(IDIM, 0.0);
    auto const s0 = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(s0.ok);
    REQUIRE(s0.n == IDIM);

    double worst = 0.0;
    std::size_t checked = 0;
    for (auto const& cf : configs()) {
        auto const sd = wlpc::extract_spatial(NX, NY, alpha_for(cf));
        REQUIRE(sd.ok);
        for (std::size_t i = 0; i < IDIM; ++i)
            for (std::size_t j = 0; j < IDIM; ++j)
                worst = std::max(worst, std::abs(sd.K[i][j] - s0.K[i][j]));
        // And D really is what was asked for.
        auto const want = alpha_for(cf);
        for (std::size_t i = 0; i < IDIM; ++i) {
            bool const modified = want[i] != 0.0;
            CHECK((sd.d[i] > 0.0) == modified);
        }
        ++checked;
    }
    MESSAGE("K differs from the undamped K by at most " << worst
            << " across " << checked << " damping configurations ("
            << (worst / ULP) << " ulp of the working precision at scale 1)");
    // One ulp, not zero: see P2 above. Pinned tightly so a real leak of the
    // damping into the Laplacian would still fail.
    CHECK(worst <= 1.01 * ULP);                                // P2
}

// --------------------------------------------------------------------------
// P1 -- the low-rank identity.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: damping is a rank-k update of the spatial pencil") {
    std::vector<double> const none(IDIM, 0.0);
    auto const s0 = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(s0.ok);

    double worst = 0.0;
    for (auto const& cf : configs()) {
        auto const sd = wlpc::extract_spatial(NX, NY, alpha_for(cf));
        REQUIRE(sd.ok);
        for (auto const z : probe_points()) {
            auto const Q = wlpc::pencil(sd, z);
            auto Q0 = wlpc::pencil(s0, z);
            // Add (z - 1) U Delta U^T.
            for (std::size_t c : cf.cells)
                Q0[c][c] += (z - wlpc::Cplx(1.0, 0.0)) * sd.d[c];
            double const scale = wlpc::max_abs(Q);
            REQUIRE(scale > 0.0);
            worst = std::max(worst, wlpc::max_abs_diff(Q, Q0) / scale);
        }
        MESSAGE(cf.name << " (" << cf.label << "): k = " << cf.cells.size()
                << ", identity residual so far " << worst);
    }
    CHECK(worst < TOL_ID);                                     // P1
}

// --------------------------------------------------------------------------
// P3 -- which power of z the realized operator actually has.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: the transfer function's power of z") {
    auto const cf = configs()[2];            // the compact cluster
    auto const sd = wlpc::extract_spatial(NX, NY, alpha_for(cf));
    REQUIRE(sd.ok);
    std::size_t const src = cell(4, 3), prb = cell(6, 4);

    auto const h = wlpc::impulse(sd, src, prb, SERIES_STEPS);
    double worst1 = 0.0, worst2 = 0.0;
    for (auto const z : probe_points()) {
        auto const want = wlpc::transfer_series(h, z);
        unsigned long long m = 0;
        double growth = 0.0;
        auto const got1 = wlpc::transfer_direct(sd, z, src, prb, 1, m, &growth);
        auto const got2 = wlpc::transfer_direct(sd, z, src, prb, 2, m, &growth);
        worst1 = std::max(worst1, relc(got1, want));
        worst2 = std::max(worst2, relc(got2, want));
    }
    MESSAGE("against the measured impulse-response series: z^1 form off by "
            << worst1 << ", z^2 form off by " << worst2);
    CHECK(worst2 < TOL_CORR);                                  // P3
    CHECK(worst1 > 1e-3);     // the z^1 form must be clearly wrong, not close
}

// --------------------------------------------------------------------------
// P4, P6, P5, P8 -- the two corrections, their agreement and their cost.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: spatial and stacked corrections agree, and their cost") {
    std::vector<double> const none(IDIM, 0.0);
    auto const s0 = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(s0.ok);
    std::size_t const src = cell(4, 3), prb = cell(6, 4);
    auto const z = probe_points()[1];

    double worst_sp = 0.0, worst_st = 0.0;
    double base_ratio = 0.0;
    for (auto const& cf : configs()) {
        auto const sd = wlpc::extract_spatial(NX, NY, alpha_for(cf));
        REQUIRE(sd.ok);
        std::size_t const k = cf.cells.size();
        std::vector<double> delta;
        for (std::size_t c : cf.cells) delta.push_back(sd.d[c]);
        CHECK(delta.size() == k);                              // P4
        for (double v : delta) CHECK(v > 0.0);                 // P4

        // Truth: a direct solve of the perturbed pencil.
        unsigned long long direct_macs = 0;
        double growth = 0.0;
        auto const truth = wlpc::transfer_direct(sd, z, src, prb, 0,
                                                 direct_macs, &growth);

        auto const bf = wlpc::base_factor(s0, z, src, prb, cf.cells);
        REQUIRE(bf.ok);
        auto const sp = wlpc::woodbury_spatial(bf, z, delta);
        REQUIRE(sp.ok);
        auto const st = wlpc::woodbury_stacked(s0, z, src, prb, cf.cells,
                                               delta);
        REQUIRE(st.ok);

        // The identity linking the two formulations, measured not assumed:
        // c^T (zI - A)^{-1} b = z c^T Q(z)^{-1} b. woodbury_stacked divides
        // by z, so a direct resolvent solve must match z * truth / z.
        {
            auto const R = wlpc::stacked_resolvent_matrix(sd, z);
            auto const rf = wlpc::lu_factor(R);
            REQUIRE(rf.ok);
            wlpc::CVec rb(2u * sd.n, wlpc::Cplx(0.0, 0.0));
            rb.at(src) = 1.0;
            auto const rx = wlpc::lu_solve(rf, rb);
            double const ident = relc(rx[prb], z * truth);
            MESSAGE(cf.name << ": resolvent identity residual " << ident);
            CHECK(ident < TOL_CORR);
        }

        double const esp = relc(sp.value, truth);
        double const est = relc(st.value, truth);
        worst_sp = std::max(worst_sp, esp);
        worst_st = std::max(worst_st, est);

        double const per_update = static_cast<double>(sp.macs);
        double const direct = static_cast<double>(direct_macs);
        MESSAGE(cf.name << " k=" << k << ": spatial err " << esp
                << ", stacked err " << est
                << "; base " << bf.macs << " MACs, per update " << sp.macs
                << ", direct solve " << direct_macs
                << ", update/direct " << (per_update / direct)
                << ", small-system growth " << sp.small_growth);

        // P8: with the base amortized, how many updates before it pays?
        double const saved = direct - per_update;
        if (saved > 0.0) {
            double const be = std::ceil(static_cast<double>(bf.macs) / saved);
            MESSAGE(cf.name << ": break-even at " << be << " perturbations");
        } else {
            MESSAGE(cf.name << ": the direct solve wins outright -- the "
                    "update alone costs more than re-solving");
        }
        if (cf.name == "E1") base_ratio = static_cast<double>(st.macs)
                                        / static_cast<double>(bf.macs);
    }
    MESSAGE("worst relative error -- spatial " << worst_sp
            << ", stacked " << worst_st
            << "; stacked/spatial base cost " << base_ratio << "x");
    CHECK(worst_sp < TOL_CORR);                                // P6
    CHECK(worst_st < TOL_CORR);                                // P6
    CHECK(base_ratio > 6.0);                                   // P5
    // No upper bound: 8x is the dense estimate and the measured value is
    // larger because of sparsity and fill-in. See P5 above.
}

// --------------------------------------------------------------------------
// P7 -- full state complexity, minimal interaction complexity.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: one damped cell makes the state space full") {
    auto const cf = configs()[0];            // E1, a single cell
    REQUIRE(cf.cells.size() == 1u);
    auto const sd = wlpc::extract_spatial(NX, NY, alpha_for(cf));
    REQUIRE(sd.ok);

    // The stacked real operator, for the reachable-dimension probe.
    std::size_t const n = sd.n;
    std::vector<std::vector<double>> A(2u * n, std::vector<double>(2u * n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) A[i][j] = sd.K[i][j];
        A[i][i] += 2.0 - sd.d[i];
        A[i][n + i] = -(1.0 - sd.d[i]);
        A[n + i][i] = 1.0;
    }
    // The undamped operator, for the comparison that matters.
    std::vector<double> const none(IDIM, 0.0);
    auto const su = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(su.ok);
    std::vector<std::vector<double>> A0(2u * n,
            std::vector<double>(2u * n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) A0[i][j] = su.K[i][j];
        A0[i][i] += 2.0;
        A0[i][n + i] = -1.0;
        A0[n + i][i] = 1.0;
    }

    std::vector<double> b(2u * n, 0.0);
    b.at(cell(4, 3)) = 1.0;

    // An UPPER BOUND on the undamped reachable dimension, from the integer
    // accessibility law: a mode (m, n) is excited by a source at (sx, sy)
    // iff m*sx and n*sy are not multiples of L. No floating point involved.
    //
    // It is only a bound, and the first version of this test wrongly called
    // it the dimension. Degenerate modes share a temporal recurrence, so the
    // reachable space carries one direction per DISTINCT eigenvalue, not one
    // per mode: 002E2 computes the undamped dimension exactly over F_p and
    // gets 102, because these 72 modes collapse to 51 distinct eigenvalues.
    std::size_t excited = 0;
    for (std::size_t m = 1; m < 12u; ++m)
        for (std::size_t nn = 1; nn < 12u; ++nn)
            if ((m * 4u) % 12u != 0u && (nn * 3u) % 12u != 0u) ++excited;
    std::size_t const mode_bound = 2u * excited;
    std::size_t const exact_undamped = 102u;   // measured in 002E2
    MESSAGE("undamped reachable dimension: " << excited
            << " excited modes bound it by " << mode_bound
            << ", and the exact answer from 002E2 is " << exact_undamped);
    CHECK(excited == 72u);
    CHECK(mode_bound == 144u);
    CHECK(exact_undamped < mode_bound);

    // What the numerical probe says, at three tolerances, for both operators.
    bool probe_separates = false;
    bool probe_ever_exact = false;
    for (double tol : {1e-8, 1e-6, 1e-4, 1e-2}) {
        std::size_t const rd = wlop::krylov_dim(A, b, tol);
        std::size_t const ru = wlop::krylov_dim(A0, b, tol);
        MESSAGE("krylov tol " << tol << ": undamped " << ru << ", damped "
                << rd << " (exact undamped " << exact_undamped
                << ", ambient " << (2u * n) << ")");
        if (rd != ru) probe_separates = true;
        if (ru == exact_undamped) probe_ever_exact = true;
    }
    MESSAGE("the numerical probe separates damped from undamped: "
            << std::string(probe_separates ? "yes" : "no")
            << "; it recovers the exact undamped dimension at some tolerance: "
            << std::string(probe_ever_exact ? "yes" : "no"));
    // The probe over-counts the undamped case, whose answer is known exactly.
    // That is the assertion: this instrument cannot carry P7's claim.
    CHECK(wlop::krylov_dim(A0, b) > exact_undamped);
    CHECK(cf.cells.size() == 1u);
}

// --------------------------------------------------------------------------
// P9 -- repeated changes to the same region (E7).
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: repeated changes to one region reuse the base") {
    std::vector<double> const none(IDIM, 0.0);
    auto const s0 = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(s0.ok);
    std::size_t const src = cell(4, 3), prb = cell(6, 4);
    auto const z = probe_points()[1];
    auto const cf = configs()[2];            // the 5-cell cluster
    std::size_t const k = cf.cells.size();

    auto const bf = wlpc::base_factor(s0, z, src, prb, cf.cells);
    REQUIRE(bf.ok);

    unsigned long long total_update = 0, total_direct = 0;
    double worst = 0.0;
    std::size_t const rounds = 6;
    for (std::size_t it = 0; it < rounds; ++it) {
        double const strength = 0.01 * static_cast<double>(it + 1u);
        std::vector<double> a(IDIM, 0.0);
        for (std::size_t c : cf.cells) a[c] = strength;
        auto const sd = wlpc::extract_spatial(NX, NY, a);
        REQUIRE(sd.ok);
        std::vector<double> delta;
        for (std::size_t c : cf.cells) delta.push_back(sd.d[c]);

        unsigned long long dm = 0;
        double growth = 0.0;
        auto const truth = wlpc::transfer_direct(sd, z, src, prb, 0, dm,
                                                 &growth);
        auto const sp = wlpc::woodbury_spatial(bf, z, delta);
        REQUIRE(sp.ok);
        worst = std::max(worst, relc(sp.value, truth));
        total_update += sp.macs;
        total_direct += dm;
    }
    double const frac = static_cast<double>(total_update)
                      / static_cast<double>(total_direct);
    MESSAGE("E7: " << rounds << " changes to the same " << k
            << " cells -- updates " << total_update << " MACs, direct solves "
            << total_direct << " MACs, ratio " << frac
            << ", worst error " << worst
            << "; base paid once, " << bf.macs << " MACs");
    CHECK(worst < TOL_CORR);
    CHECK(frac < 0.01);                                        // P9
}

// --------------------------------------------------------------------------
// P10 -- conditioning against damping strength.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: conditioning as the damping grows") {
    std::vector<double> const none(IDIM, 0.0);
    auto const s0 = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(s0.ok);
    std::size_t const src = cell(4, 3), prb = cell(6, 4);
    auto const z = probe_points()[1];
    std::vector<std::size_t> const cells{cell(6, 6), cell(6, 7), cell(7, 6)};

    auto const bf = wlpc::base_factor(s0, z, src, prb, cells);
    REQUIRE(bf.ok);
    double worst = 0.0, last_growth = 0.0;
    for (int step = 1; step <= 5; ++step) {
        double const strength = 0.02 * static_cast<double>(step) * 4.0;
        std::vector<double> a(IDIM, 0.0);
        for (std::size_t c : cells) a[c] = strength;
        auto const sd = wlpc::extract_spatial(NX, NY, a);
        if (!sd.ok) {
            MESSAGE("damping " << strength << " violates the damped CFL "
                    "bound; stopping the sweep here");
            break;
        }
        std::vector<double> delta;
        for (std::size_t c : cells) delta.push_back(sd.d[c]);
        unsigned long long dm = 0;
        double growth = 0.0;
        auto const truth = wlpc::transfer_direct(sd, z, src, prb, 0, dm,
                                                 &growth);
        auto const sp = wlpc::woodbury_spatial(bf, z, delta);
        REQUIRE(sp.ok);
        double const e = relc(sp.value, truth);
        worst = std::max(worst, e);
        last_growth = sp.small_growth;
        MESSAGE("damping " << strength << ": small-system growth "
                << sp.small_growth << ", error " << e);
    }
    MESSAGE("worst error across the damping sweep " << worst
            << ", final small-system growth " << last_growth);
    CHECK(worst < (SINGLE ? 1e-4 : 1e-8));                     // P10
}

// --------------------------------------------------------------------------
// E8 -- a simultaneous wave-speed and damping change, through the general
// rank-k path and the SAME cached base.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E: a combined speed and damping change is still rank k") {
    std::vector<double> const none(IDIM, 0.0);
    auto const s0 = wlpc::extract_spatial(NX, NY, none);
    REQUIRE(s0.ok);
    std::size_t const src = cell(4, 3), prb = cell(6, 4);
    auto const z = probe_points()[1];
    std::vector<std::size_t> const cells{cell(6, 6), cell(6, 7), cell(7, 6)};
    std::size_t const k = cells.size();

    // The target: damping on those cells, and their K rows scaled by `ratio`.
    double const strength = 0.04, ratio = 0.81;
    std::vector<double> a(IDIM, 0.0);
    for (std::size_t c : cells) a[c] = strength;
    auto sd = wlpc::extract_spatial(NX, NY, a);
    REQUIRE(sd.ok);
    for (std::size_t c : cells)
        for (std::size_t j = 0; j < IDIM; ++j) sd.K[c][j] *= ratio;

    unsigned long long dm = 0;
    double growth = 0.0;
    auto const truth = wlpc::transfer_direct(sd, z, src, prb, 0, dm, &growth);

    // V^T = -z Gamma (U^T K_0) + (z - 1) Delta U^T, k x n.
    auto const bf = wlpc::base_factor(s0, z, src, prb, cells);
    REQUIRE(bf.ok);
    wlpc::CMtx Vt(k, wlpc::CVec(IDIM, wlpc::Cplx(0.0, 0.0)));
    for (std::size_t aidx = 0; aidx < k; ++aidx) {
        std::size_t const c = cells[aidx];
        for (std::size_t j = 0; j < IDIM; ++j)
            Vt[aidx][j] = -z * (ratio - 1.0) * s0.K[c][j];
        Vt[aidx][c] += (z - wlpc::Cplx(1.0, 0.0))
                     * wlpc::Cplx(sd.d[c], 0.0);
    }
    auto const gen = wlpc::woodbury_general(bf, Vt);
    REQUIRE(gen.ok);
    double const e = relc(gen.value, truth);
    MESSAGE("E8: damping " << strength << " and K rows scaled by " << ratio
            << " on " << k << " cells -- general rank-" << k
            << " correction err " << e << ", " << gen.macs
            << " MACs against a " << dm << " MAC direct solve, growth "
            << gen.small_growth);
    CHECK(e < TOL_CORR);
    CHECK(gen.macs < dm);
}
