// ==========================================================================
// WL-OP-002E2 -- settling P7 exactly.
//
// 002E's P7 was left unestablished because wlop::krylov_dim returned 228 of
// 242 for the damped operator and 228 for the undamped one. These cases
// recompute the same dimensions over F_p, where Krylov termination is an
// exact predicate and no tolerance appears anywhere.
//
// ROUND ONE -- PREDICTIONS FROZEN BEFORE THE FILE WAS FIRST COMPILED, with
// what the measurement did to each. Two of the three central ones were wrong.
//
// X1  METHOD CHECK. Predicted the undamped dimension equals 2 * the
//     ACCESSIBLE MODE COUNT of 002B's law -- 2 * 72 = 144 for the source at
//     grid (4,3).
//     *** REFUTED, and the prediction was the error, not the method. ***
//     The exact answer is 102, over all four primes and for every source
//     tested. The accessibility law counts modes; the reachable dimension
//     counts DISTINCT EIGENVALUES among them, because degenerate modes share
//     a temporal recurrence and the Krylov space sees one direction per
//     distinct pole, not one per mode. 002C2 and 002G had already measured
//     that collapse -- it is their "classes" -- and P7's annotation in
//     test_pencil.cpp quoted the mode count as if it were the dimension.
//     The corrected law, checked below against an independent cyclotomic
//     computation over Z[x]/Phi_24 that shares no code with the modular
//     Krylov:
//
//         dim R(A,b) = 2 * #{ distinct eigenvalues among accessible modes }
//
//     72 accessible modes collapse to 51 distinct eigenvalues: 34 simple,
//     16 pairs and one class of six. 2 * 51 = 102.
//
// X2  THE P7 QUESTION. Predicted one damped cell takes the dimension to the
//     full 242 -- "maximal state complexity, minimal interaction
//     complexity".
//     *** REFUTED. *** One damped cell gives 128 of 242. P7's claim was
//     wrong in its direction, not just its number: localized damping does
//     not maximize state complexity, and the measurements below show the
//     state complexity is governed by the same localization that makes the
//     interaction cheap.
//
// X3  CONTROL. Uniform damping on all 121 interior cells leaves the
//     dimension where undamped leaves it. *** HELD *** at 102, so it is
//     localization and not damping that enlarges the space. Without this
//     control the X2 figure would be uninterpretable.
//
// X4  POSITION SWEEP. Predicted 242 at every position, on the argument that
//     no interior cell is a common node of all accessible modes.
//     *** REFUTED, and informatively. *** The dimension depends strongly on
//     WHERE the damped cell sits, from 102 to 196, and never reaches 242.
//     The argument was sound but answered a different question: not being a
//     common node makes the space grow, it does not make it full.
//     The striking case is the damped cell ON the source cell, which leaves
//     the dimension at exactly the undamped 102 -- there D maps the source's
//     own Krylov space into itself and adjoins nothing.
//
// X5  k SWEEP. Predicted 242 for all of k = 1, 2, 5, 8, 11, 40.
//     *** REFUTED, and NOT MONOTONE IN k: *** 5 damped cells give a smaller
//     dimension than 2 do. The count of damped cells does not determine the
//     dimension; which cells they are does.
//
// X6  THE 001N BOUND IS TIGHT. dim R == 2 dim V for the joint closure
//     V = span{w(K,D)b}. *** HELD *** in every configuration measured,
//     damped and undamped alike.
//
// X7  PRIME INDEPENDENCE. *** HELD ***: identical over four primes.
//
// X8  THE BRIDGE, AND ITS LIMIT. *** HELD ***: the rational model sits 0.75
//     ulp from the K the stepper actually produces and 0.125 ulp in the
//     damping, so these exact results are claims about an operator that far
//     from the realized one -- close, and not identical. 002E's P2 is the
//     standing reminder that the difference can matter.
//
// X9  THE INSTRUMENT. *** HELD ***: the floating-point probe returns the
//     same value for the damped and undamped operators at every tolerance,
//     while the exact computation separates them.
//
// ROUND TWO -- the structure behind the refutations. Formed AFTER seeing the
// round-one numbers, so it is tested below on configurations that played no
// part in forming it: a different grid (15x15), a different source, and
// damping patterns not in the round-one sweeps.
//
// H1  Because D = sum_c d_c e_c e_c^T sends every vector into
//     span{e_c : c damped}, the smallest subspace closed under K and D and
//     containing b ought to be the smallest K-invariant subspace containing b
//     and every damped cell's indicator:
//
//         V  =  K(K, e_s) + sum_{c damped} K(K, e_c).
//
//     *** HOLDS AS AN INCLUSION, NOT AN EQUALITY. *** V is contained in that
//     span in all 13 configurations measured and equals it in 12, but E5 (a
//     straight strip of 11 cells) gives dim V = 89 against a span sum of 101.
//     The flaw in the argument is visible once stated: D v is the single
//     combination sum_c d_c v_c e_c, NOT each e_c separately. Recovering the
//     individual indicators needs the words in K and D to separate the damped
//     cells, and with one shared damping value a symmetric pattern can fail to
//     separate them. This is the mechanism the 001L review anticipated when it
//     noted that distinct damping coefficients let polynomials isolate
//     coordinates.
//
// H4  A direct consequence, frozen before it was run: giving E5's eleven
//     cells DISTINCT damping values should restore the separation and close
//     the gap, taking dim V from 89 to the span sum of 101 with nothing else
//     changed.
//
// H2  The bound that survives both failures, and the one that matters:
//
//         dim R  <=  2 dim V  <=  2 ( dim K(K,e_s) + sum_c dim K(K,e_c) )
//
//     so the state complexity is bounded by a quantity that grows with the
//     DAMPED CELLS and never with n. *** HELD in every configuration. *** This
//     inverts P7: the localization that makes the interaction rank-k also
//     keeps the state space small. "Full reachable dimension with a cheap
//     interaction" is not what this operator does.
//
// H3  A cell whose indicator already lies in K(K,e_s) adjoins nothing, so
//     damping it leaves the dimension exactly at its undamped value.
//     *** HELD *** for the source cell: 102 either way.
//
// X6 (revised) The 001N relation dim R <= 2 dim V is likewise an inequality
//     and not an identity. It is tight in 11 of 13 configurations and STRICT
//     for E3 (146 against a bound of 206) and E6 (182 against 242). 001N gave
//     it as an inequality and said equality was not automatic under damping;
//     both halves of that are now measured. What remains true everywhere is
//     that dim R is even -- the two temporal layers still contribute equally
//     -- but its half is not dim V in general, and this experiment does not
//     identify what it is. That is the open question it leaves behind.
//
// Not attempted: 3D, heterogeneous wave speed, more than one source, and any
// rational-arithmetic (as opposed to modular) computation. rank over F_p
// <= rank over Q always, so each figure is a lower bound on the rational one,
// pinned from above wherever a closed form is available. Costs are modular
// multiplication counts.
// ==========================================================================

#include <doctest/doctest.h>

#include "cyclotomic.hpp"
#include "exact_reach.hpp"
#include "operator_probe.hpp"
#include "pencil.hpp"
#include "tensor_closure.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {

constexpr bool SINGLE = sizeof(wavelab::Real) == 4u;

constexpr std::size_t NX = 13, NY = 13;
constexpr std::size_t IDIM = (NX - 2u) * (NY - 2u);   // 121
constexpr std::size_t DIM = 2u * IDIM;                // 242
constexpr std::size_t SRC_I = 4, SRC_J = 3;           // 002E's source cell

// mu = 2/25 exactly: h = 1, c = 1, dt = 0.4 * cfl_dt_max = 0.4/sqrt(2).
constexpr long long MU_NUM = 2, MU_DEN = 25;
// The damping value used throughout, d = alpha * dt = 1/10.
constexpr long long D_NUM = 1, D_DEN = 10;

inline std::vector<long long> primes() {
    return {2147483647LL, 2000000011LL, 1000000007LL, 998244353LL};
}

inline std::size_t icell_g(std::size_t i, std::size_t j, std::size_t ny) {
    return (i - 1u) * (ny - 2u) + (j - 1u);
}
inline std::size_t icell(std::size_t i, std::size_t j) {
    return icell_g(i, j, NY);
}

inline std::vector<long long> unit(std::size_t len, std::size_t at) {
    std::vector<long long> v(len, 0);
    v.at(at) = 1;
    return v;
}

inline std::vector<long long> damp_on(std::vector<std::size_t> const& cells,
                                      std::size_t idim = IDIM) {
    std::vector<long long> d(idim, 0);
    for (auto const c : cells) d.at(c) = D_NUM;
    return d;
}

struct KCase {
    std::string name;
    std::vector<std::size_t> cells;
};

inline std::vector<KCase> kcases() {
    std::vector<KCase> v;
    v.push_back({"E1 one cell", {icell(6, 6)}});
    v.push_back({"E2 two separated", {icell(3, 3), icell(9, 9)}});
    v.push_back({"E3 cluster of 5",
                 {icell(6, 6), icell(5, 6), icell(7, 6), icell(6, 5),
                  icell(6, 7)}});
    std::vector<std::size_t> sparse;
    for (std::size_t t = 0; t < 8u; ++t) {
        std::size_t const i = 1u + (3u * t + 1u) % 11u;
        std::size_t const j = 1u + (7u * t + 2u) % 11u;
        sparse.push_back(icell(i, j));
    }
    std::sort(sparse.begin(), sparse.end());
    sparse.erase(std::unique(sparse.begin(), sparse.end()), sparse.end());
    v.push_back({"E4 sparse", sparse});
    std::vector<std::size_t> strip;
    for (std::size_t j = 1; j <= 11u; ++j) strip.push_back(icell(6, j));
    v.push_back({"E5 strip of 11", strip});
    std::vector<std::size_t> ring;
    for (std::size_t i = 1; i <= 11u; ++i)
        for (std::size_t j = 1; j <= 11u; ++j)
            if (i == 1u || i == 11u || j == 1u || j == 11u)
                ring.push_back(icell(i, j));
    v.push_back({"E6 boundary ring", ring});
    return v;
}

inline wlxr::ExactDim dim_for(std::vector<long long> const& d, long long p) {
    auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, d, D_DEN);
    REQUIRE(m.ok);
    return wlxr::krylov_dim_exact(m, unit(DIM, icell(SRC_I, SRC_J)));
}

// #{distinct eigenvalues among accessible modes}, exactly, by cyclotomic
// reduction -- no linear algebra and no modular arithmetic, so it shares no
// machinery with krylov_dim_exact. lambda/mu = zeta^m + zeta^-m + zeta^n +
// zeta^-n - 4 in conductor Q = lcm(2Lx, 2Ly); two modes are degenerate iff
// their reduced polynomials are equal in Z[x]/Phi_Q.
inline std::size_t distinct_eigenvalues(std::size_t nx, std::size_t ny,
                                        std::size_t si, std::size_t sj) {
    std::size_t const lx = nx - 1u, ly = ny - 1u;
    std::size_t const Q = wlcy::lcm_sz(2u * lx, 2u * ly);
    auto const phi = wlcy::cyclotomic(Q);
    std::set<wlcy::Poly> keys;
    for (std::size_t m = 1; m < lx; ++m) {
        if ((m * si) % lx == 0u) continue;
        for (std::size_t n = 1; n < ly; ++n) {
            if ((n * sj) % ly == 0u) continue;
            auto const e = wlcy::eigen_poly(Q, {{m, 2u * lx}, {n, 2u * ly}});
            keys.insert(wlcy::rem_monic(e, phi));
        }
    }
    return keys.size();
}

} // namespace

// --------------------------------------------------------------------------
// X1 (corrected) + X7 -- the exact dimension is twice the DISTINCT
// EIGENVALUE count, checked against an independent cyclotomic computation.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: undamped reachable dimension is twice the distinct "
          "eigenvalue count") {
    std::vector<long long> const none(IDIM, 0);
    struct Src { std::size_t i, j; };
    std::vector<Src> const srcs = {{4, 3}, {1, 1}, {6, 6}, {5, 7}, {2, 9}};

    for (auto const& s : srcs) {
        std::size_t const modes = wlxr::accessible_modes(NX, NY, s.i, s.j);
        std::size_t const distinct = distinct_eigenvalues(NX, NY, s.i, s.j);
        std::vector<std::size_t> seen;
        for (auto const p : primes()) {
            auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, none,
                                            D_DEN);
            REQUIRE(m.ok);
            auto const r = wlxr::krylov_dim_exact(m, unit(DIM,
                                                 icell(s.i, s.j)));
            seen.push_back(r.dim);
            CHECK(r.dim == 2u * distinct);     // the corrected law
        }
        for (auto const v : seen) CHECK(v == seen.front());   // X7
        // The mode count is an upper bound, and a strictly loose one here.
        CHECK(distinct <= modes);
        MESSAGE("undamped source (" << s.i << "," << s.j << ") -- "
                << modes << " accessible modes, " << distinct
                << " distinct eigenvalues, exact dimension " << seen.front()
                << " over " << seen.size() << " primes");
    }

    // The figure P7 got wrong, and the one that is right.
    CHECK(wlxr::accessible_modes(NX, NY, SRC_I, SRC_J) == 72u);
    CHECK(distinct_eigenvalues(NX, NY, SRC_I, SRC_J) == 51u);
}

// --------------------------------------------------------------------------
// X2 refuted + X3 control.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: one damped cell does NOT make the state space full") {
    std::vector<long long> const none(IDIM, 0);
    auto const one = damp_on({icell(6, 6)});
    std::vector<long long> const uniform(IDIM, D_NUM);

    for (auto const p : primes()) {
        auto const u = dim_for(none, p);
        auto const o = dim_for(one, p);
        auto const f = dim_for(uniform, p);

        CHECK(u.dim == 102u);          // corrected undamped figure
        CHECK(o.dim == 128u);          // X2 REFUTED: not 242
        CHECK(o.dim < DIM);            // the refutation, stated plainly
        CHECK(o.dim > u.dim);          // localization does enlarge it
        CHECK(f.dim == u.dim);         // X3: uniform damping changes nothing

        if (p == primes().front()) {
            MESSAGE("of " << DIM << " possible -- undamped " << u.dim
                    << ", ONE damped cell " << o.dim
                    << ", uniform damping on all " << IDIM << " cells "
                    << f.dim);
            MESSAGE("modular multiplications -- undamped " << u.mulmod
                    << ", one damped cell " << o.mulmod);
        }
    }
}

// --------------------------------------------------------------------------
// X4 -- position decides the dimension, and damping the source cell is free.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: the damped cell's position decides the dimension") {
    struct Pos { std::size_t i, j; };
    std::vector<Pos> const pos = {{1, 1}, {6, 6}, {4, 3}, {2, 7}, {11, 11},
                                  {6, 1}, {3, 9}};
    long long const p = primes().front();
    std::size_t lo = DIM, hi = 0;
    for (auto const& q : pos) {
        auto const r = dim_for(damp_on({icell(q.i, q.j)}), p);
        CHECK(r.dim < DIM);                       // never full
        CHECK(r.dim >= 102u);                     // never below undamped
        lo = std::min(lo, r.dim);
        hi = std::max(hi, r.dim);
        MESSAGE("damped cell at (" << q.i << "," << q.j << ") -- exact "
                "reachable dimension " << r.dim << " of " << DIM);
    }
    // H3: damping the SOURCE cell adjoins nothing at all.
    CHECK(dim_for(damp_on({icell(SRC_I, SRC_J)}), p).dim == 102u);
    // Position spans a wide range, which is the refutation of "always full".
    CHECK(lo == 102u);
    CHECK(hi > 150u);
    CHECK(hi < DIM);
    MESSAGE("position sweep -- dimension ranges over [" << lo << ", " << hi
            << "] of " << DIM);
}

// --------------------------------------------------------------------------
// X5 -- the dimension is not monotone in k.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: reachable dimension is not monotone in the number of "
          "damped cells") {
    long long const p = primes().front();
    std::vector<std::size_t> dims, ks;
    for (auto const& kc : kcases()) {
        auto const r = dim_for(damp_on(kc.cells), p);
        dims.push_back(r.dim);
        ks.push_back(kc.cells.size());
        MESSAGE(kc.name << " -- k = " << kc.cells.size()
                << " damped cells, exact reachable dimension " << r.dim
                << " of " << DIM);
    }
    REQUIRE(dims.size() == 6u);
    CHECK(ks.front() == 1u);
    CHECK(ks.back() == 40u);
    // The headline of X5: more damped cells is not more dimension. E3 has
    // five cells and E2 two, and E3 is the smaller space.
    CHECK(ks[2] > ks[1]);
    CHECK(dims[2] < dims[1]);
    bool monotone = true;
    for (std::size_t i = 1; i < dims.size(); ++i)
        if (dims[i] < dims[i - 1u]) monotone = false;
    CHECK_FALSE(monotone);
}

// --------------------------------------------------------------------------
// X6 + H1 -- the joint closure bound is tight, and the closure is exactly
// the span of the source's and the damped cells' own Krylov spaces.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: both structural relations are inequalities, each "
          "strict somewhere") {
    auto const sb = unit(IDIM, icell(SRC_I, SRC_J));

    std::vector<KCase> cases = kcases();
    cases.push_back({"undamped", {}});
    cases.push_back({"source cell itself", {icell(SRC_I, SRC_J)}});

    std::size_t strict_r = 0, strict_v = 0;
    for (auto const& kc : cases) {
        // Every figure over all four primes, so a strict case cannot be an
        // artefact of one prime dividing a minor.
        std::vector<std::size_t> rs, vs, ws;
        for (auto const p : primes()) {
            auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                            damp_on(kc.cells), D_DEN);
            REQUIRE(m.ok);
            vs.push_back(wlxr::joint_closure_dim(m, sb).dim);
            rs.push_back(wlxr::krylov_dim_exact(m,
                            unit(DIM, icell(SRC_I, SRC_J))).dim);
            std::vector<std::vector<long long>> seeds{sb};
            for (auto const c : kc.cells) seeds.push_back(unit(IDIM, c));
            ws.push_back(wlxr::span_sum_dim(m, seeds).dim);
        }
        for (std::size_t i = 1; i < 4u; ++i) {
            CHECK(rs[i] == rs[0]);
            CHECK(vs[i] == vs[0]);
            CHECK(ws[i] == ws[0]);
        }
        std::size_t const r = rs[0], v = vs[0], w = ws[0];

        CHECK(v <= w);                 // H1 as an inclusion
        CHECK(r <= 2u * v);            // 001N as an inequality
        CHECK(r % 2u == 0u);           // dim R is even in every case
        if (r < 2u * v) ++strict_r;
        if (v < w) ++strict_v;
        MESSAGE(kc.name << " -- dim V " << v << ", span sum " << w
                << ", dim R " << r << ", bound 2 dim V " << 2u * v
                << (r < 2u * v ? std::string("  [001N STRICT]")
                               : std::string())
                << (v < w ? std::string("  [H1 STRICT]")
                          : std::string()));
    }
    // Neither relation is an identity: each has at least one counterexample
    // among these configurations, and most cases are tight.
    CHECK(strict_r >= 1u);
    CHECK(strict_v >= 1u);
    CHECK(strict_r < cases.size());
    CHECK(strict_v < cases.size());
    MESSAGE("strict cases -- 001N bound " << strict_r << " of "
            << cases.size() << ", H1 span " << strict_v << " of "
            << cases.size());
}

// --------------------------------------------------------------------------
// H4 -- distinct damping values should restore the separation E5 loses.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: distinct damping values separate the damped cells") {
    long long const p = primes().front();
    auto const sb = unit(IDIM, icell(SRC_I, SRC_J));
    std::vector<std::size_t> strip;
    for (std::size_t j = 1; j <= 11u; ++j) strip.push_back(icell(6, j));

    // Shared value: the configuration that failed H1.
    auto const m_same = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                         damp_on(strip), D_DEN);
    REQUIRE(m_same.ok);
    std::size_t const v_same = wlxr::joint_closure_dim(m_same, sb).dim;

    // Distinct values: d_c = t/100 for t = 1..11, nothing else changed.
    std::vector<long long> dn(IDIM, 0);
    for (std::size_t t = 0; t < strip.size(); ++t) {
        dn.at(strip[t]) = static_cast<long long>(t + 1u);
    }
    auto const m_diff = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, dn, 100);
    REQUIRE(m_diff.ok);
    std::size_t const v_diff = wlxr::joint_closure_dim(m_diff, sb).dim;

    std::vector<std::vector<long long>> seeds{sb};
    for (auto const c : strip) seeds.push_back(unit(IDIM, c));
    std::size_t const span = wlxr::span_sum_dim(m_same, seeds).dim;

    MESSAGE("E5 strip -- shared damping dim V " << v_same
            << ", distinct damping dim V " << v_diff << ", span sum "
            << span);
    CHECK(v_same == 89u);
    CHECK(span == 101u);
    CHECK(v_diff == span);          // H4: the gap closes
    CHECK(v_diff > v_same);
}

// --------------------------------------------------------------------------
// H1 + H2 on configurations that did not form them: a 15x15 grid, a
// different source, and damping patterns not used above.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: the span law holds on a grid and source it was not "
          "built from") {
    constexpr std::size_t MX = 15, MY = 15;
    constexpr std::size_t MI = (MX - 2u) * (MY - 2u);   // 169
    long long const p = primes()[1];                   // a different prime too
    std::size_t const si = 7, sj = 2;                  // a different source

    auto cell = [](std::size_t i, std::size_t j) {
        return icell_g(i, j, MY);
    };
    std::vector<std::vector<std::size_t>> const pats = {
        {},
        {cell(si, sj)},
        {cell(2, 2)},
        {cell(8, 8), cell(3, 11)},
        {cell(4, 4), cell(4, 5), cell(5, 4), cell(5, 5), cell(9, 12),
         cell(13, 1)},
    };

    for (auto const& pat : pats) {
        auto const m = wlxr::make_model(MX, MY, p, MU_NUM, MU_DEN,
                                        damp_on(pat, MI), D_DEN);
        REQUIRE(m.ok);
        REQUIRE(m.n == MI);
        auto const sb = unit(MI, cell(si, sj));
        auto const r = wlxr::krylov_dim_exact(m, unit(2u * MI, cell(si, sj)));
        auto const v = wlxr::joint_closure_dim(m, sb);
        std::vector<std::vector<long long>> seeds{sb};
        for (auto const c : pat) seeds.push_back(unit(MI, c));
        auto const w = wlxr::span_sum_dim(m, seeds);

        CHECK(v.dim <= w.dim);                 // H1 on fresh configurations
        CHECK(r.dim <= 2u * v.dim);            // the 001N inequality
        CHECK(r.dim % 2u == 0u);

        // H2: the bound from the individual Krylov dimensions.
        std::size_t bound = wlxr::krylov_K_dim(m, sb).dim;
        for (auto const c : pat) bound += wlxr::krylov_K_dim(m, unit(MI, c)).dim;
        CHECK(v.dim <= bound);
        MESSAGE("15x15, source (" << si << "," << sj << "), k = "
                << pat.size() << " -- dim R " << r.dim << " of " << 2u * MI
                << ", dim V " << v.dim << ", span sum " << w.dim
                << ", H2 bound " << bound);
    }

    // The undamped figure on this grid against the independent cyclotomic
    // count, so the fresh grid is pinned by the closed form too.
    auto const m0 = wlxr::make_model(MX, MY, p, MU_NUM, MU_DEN,
                                     std::vector<long long>(MI, 0), D_DEN);
    REQUIRE(m0.ok);
    auto const r0 = wlxr::krylov_dim_exact(m0, unit(2u * MI, cell(si, sj)));
    CHECK(r0.dim == 2u * distinct_eigenvalues(MX, MY, si, sj));
}

// --------------------------------------------------------------------------
// X8 -- the bridge from the rational model to the realized operator.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: distance from the realized floating-point operator") {
    using namespace wavelab;
    double const ulp = SINGLE ? 1.1920928955078125e-07
                              : 2.220446049250313e-16;

    auto const g = wltc::make_grid2(static_cast<Index>(NX),
                                    static_cast<Index>(NY));
    auto const med0 = Medium<2>::uniform(g, Real{1}, Real{0});
    double const dt = 0.4 * static_cast<double>(cfl_dt_max<2>(g, med0.max_c()));
    double const alpha = (static_cast<double>(D_NUM)
                          / static_cast<double>(D_DEN)) / dt;

    std::vector<double> a(IDIM, 0.0);
    a.at(icell(6, 6)) = alpha;
    auto const sd = wlpc::extract_spatial(static_cast<Index>(NX),
                                          static_cast<Index>(NY), a);
    REQUIRE(sd.ok);
    REQUIRE(sd.n == IDIM);

    double const mu = static_cast<double>(MU_NUM) / static_cast<double>(MU_DEN);
    double worst_k = 0.0;
    for (std::size_t i = 1; i <= 11u; ++i) {
        for (std::size_t j = 1; j <= 11u; ++j) {
            std::size_t const c = icell(i, j);
            for (std::size_t r = 0; r < IDIM; ++r) {
                double model = 0.0;
                if (r == c) model = -4.0 * mu;
                else if ((i > 1u && r == icell(i - 1u, j))
                         || (i < 11u && r == icell(i + 1u, j))
                         || (j > 1u && r == icell(i, j - 1u))
                         || (j < 11u && r == icell(i, j + 1u))) model = mu;
                double const diff = std::abs(sd.K[r][c] - model);
                if (diff > worst_k) worst_k = diff;
            }
        }
    }

    double const d_model = static_cast<double>(D_NUM)
                         / static_cast<double>(D_DEN);
    double worst_d = 0.0;
    for (std::size_t i = 0; i < IDIM; ++i) {
        double const want = (i == icell(6, 6)) ? d_model : 0.0;
        double const diff = std::abs(sd.d[i] - want);
        if (diff > worst_d) worst_d = diff;
    }

    MESSAGE("realized vs rational model -- worst K entry difference "
            << worst_k << " (" << (worst_k / ulp) << " ulp), worst damping "
            << "difference " << worst_d << " (" << (worst_d / ulp) << " ulp)");
    CHECK(worst_k <= 8.0 * ulp);
    CHECK(worst_d <= 8.0 * ulp);
}

// --------------------------------------------------------------------------
// X9 -- the two instruments side by side on the same pair of operators.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E2: the exact computation separates what the probe "
          "cannot") {
    using namespace wavelab;
    auto const g = wltc::make_grid2(static_cast<Index>(NX),
                                    static_cast<Index>(NY));
    auto const med0 = Medium<2>::uniform(g, Real{1}, Real{0});
    double const dt = 0.4 * static_cast<double>(cfl_dt_max<2>(g, med0.max_c()));
    double const alpha = (static_cast<double>(D_NUM)
                          / static_cast<double>(D_DEN)) / dt;

    std::vector<double> a(IDIM, 0.0);
    a.at(icell(6, 6)) = alpha;
    std::vector<double> const zero(IDIM, 0.0);
    auto const sd = wlpc::extract_spatial(static_cast<Index>(NX),
                                          static_cast<Index>(NY), a);
    auto const su = wlpc::extract_spatial(static_cast<Index>(NX),
                                          static_cast<Index>(NY), zero);
    REQUIRE(sd.ok);
    REQUIRE(su.ok);

    auto stack = [](wlpc::Spatial const& s) {
        std::size_t const n = s.n;
        std::vector<std::vector<double>> A(2u * n,
                std::vector<double>(2u * n, 0.0));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) A[i][j] = s.K[i][j];
            A[i][i] += 2.0 - s.d[i];
            A[i][n + i] = -(1.0 - s.d[i]);
            A[n + i][i] = 1.0;
        }
        return A;
    };
    auto const Ad = stack(sd);
    auto const Au = stack(su);
    std::vector<double> b(DIM, 0.0);
    b.at(icell(SRC_I, SRC_J)) = 1.0;

    long long const p = primes().front();
    std::size_t const exact_u = dim_for(std::vector<long long>(IDIM, 0), p).dim;
    std::size_t const exact_d = dim_for(damp_on({icell(6, 6)}), p).dim;
    CHECK(exact_u == 102u);
    CHECK(exact_d == 128u);

    std::vector<double> const tols = {1e-6, 1e-8, 1e-10, 1e-12};
    std::size_t worst_gap = 0;
    std::size_t closest = DIM;
    for (auto const t : tols) {
        std::size_t const pu = wlop::krylov_dim(Au, b, t);
        std::size_t const pd = wlop::krylov_dim(Ad, b, t);
        std::size_t const gap = pu > pd ? pu - pd : pd - pu;
        worst_gap = std::max(worst_gap, gap);
        closest = std::min(closest, pu > exact_u ? pu - exact_u
                                                 : exact_u - pu);
        MESSAGE("tolerance " << t << " -- probe says undamped " << pu
                << ", damped " << pd << " (gap " << gap
                << "); exact says " << exact_u << " and " << exact_d
                << " (gap " << (exact_d - exact_u) << ")");
    }
    // The probe never separates the two operators by the real 26, and never
    // comes near the known undamped 102 at any tolerance.
    CHECK(worst_gap < exact_d - exact_u);
    CHECK(closest > 100u);
    CHECK(exact_d - exact_u == 26u);
}

// ==========================================================================
// WL-OP-002E3 -- acting on the review of 002E2.
//
// PREDICTIONS FROZEN BEFORE THESE CASES WERE COMPILED.
//
// F1  SOURCE-ALIGNED FEEDBACK INVARIANCE. The review derives A = A_0 + BF
//     with F = d(-e_s^T, e_s^T) for damping at the source cell, making the
//     perturbation a state feedback THROUGH the input direction. Checked
//     symbolically over Q on a 3x3 interior before this was written: the
//     identity is exact, and for a non-source cell the perturbation's range
//     leaves span{B}, so the factorization is specific and not vacuous.
//     Predicted here: the identity holds entrywise over F_p on the 13x13
//     operator, and -- the part a dimension count cannot show -- the two
//     reachable spaces are the SAME SUBSPACE, not merely the same size.
//
// F2  THE GENERALIZATION. If range(dA) lies in span{B}, the reachable space
//     is untouched. Consequence predicted for a set: damping {s} union C
//     gives exactly the same dimension as damping C alone, for every C,
//     because the source-cell part of the perturbation is absorbed into the
//     feedback. Tested on all six E-patterns with the source cell added.
//
// F3  NEGATIVE CONTROL. For a damped cell other than the source the same
//     construction must FAIL -- the perturbation has a nonzero row outside
//     the input's support -- and the dimension must actually move.
//
// S1  THE SPECTRAL INTERACTION BOUND. The review proposes
//     dim K(K,J) = sum_lambda rank(P_lambda J) for J = [e_s, e_c...].
//     Predicted: equality with the span sum measured in 002E2, for every
//     damping pattern, computed in a prime where zeta_Q genuinely exists
//     (p = 1 mod 168 covers Q = 24 and Q = 28). This is the "predict the
//     structural growth before applying the interaction" claim: the right
//     side needs only the cyclotomic classes and modal amplitudes, never the
//     perturbed operator.
//
// S2  SHARPNESS. The spectral bound should be strictly sharper than H2's
//     sum of individual Krylov dimensions wherever the cells share spectral
//     directions, and never worse.
// ==========================================================================

namespace {

// Primes that are 1 mod 168, so zeta_24 and zeta_28 both exist in F_p.
inline std::vector<long long> split_primes() {
    return {2147483353LL, 2147482681LL, 2147481673LL, 2147481337LL};
}

// Class id per mode (m,n), from the exact cyclotomic reduction over Z. Index
// (m-1)*(L-1) + (n-1); classes are numbered in first-appearance order.
inline std::vector<std::size_t> mode_classes(std::size_t L,
                                             std::size_t& count) {
    std::size_t const Q = wlcy::lcm_sz(2u * L, 2u * L);
    auto const phi = wlcy::cyclotomic(Q);
    std::map<wlcy::Poly, std::size_t> seen;
    std::vector<std::size_t> out((L - 1u) * (L - 1u), 0);
    for (std::size_t m = 1; m < L; ++m)
        for (std::size_t n = 1; n < L; ++n) {
            auto const key = wlcy::rem_monic(
                wlcy::eigen_poly(Q, {{m, 2u * L}, {n, 2u * L}}), phi);
            auto const it = seen.find(key);
            std::size_t id;
            if (it == seen.end()) {
                id = seen.size();
                seen.emplace(key, id);
            } else {
                id = it->second;
            }
            out[(m - 1u) * (L - 1u) + (n - 1u)] = id;
        }
    count = seen.size();
    return out;
}

} // namespace

// --------------------------------------------------------------------------
// F1 -- the factorization, and subspace equality.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E3: damping the source cell is state feedback through "
          "the input") {
    long long const p = primes().front();
    std::vector<long long> const none(IDIM, 0);
    auto const at_src = damp_on({icell(SRC_I, SRC_J)});

    auto const m0 = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, none, D_DEN);
    auto const ms = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, at_src, D_DEN);
    REQUIRE(m0.ok);
    REQUIRE(ms.ok);
    std::size_t const sidx = icell(SRC_I, SRC_J);

    // A - A_0 == B F entrywise, with B = [e_s;0] and F = d(-e_s^T, e_s^T).
    // Both operators are applied as functions, so the columns are probed.
    long long const d = ms.d.at(sidx);
    std::size_t bad = 0;
    for (std::size_t col = 0; col < DIM; ++col) {
        auto const e = unit(DIM, col);
        auto const a1 = wlxr::apply_stacked(ms, e);
        auto const a0 = wlxr::apply_stacked(m0, e);
        for (std::size_t row = 0; row < DIM; ++row) {
            long long const diff = wlxr::subm(a1[row], a0[row], p);
            // B F has -d at (s, s), +d at (s, n+s) and zero everywhere else.
            long long want = 0;
            if (row == sidx && col == sidx) want = wlxr::subm(0, d, p);
            else if (row == sidx && col == IDIM + sidx) want = d;
            if (diff != want) ++bad;
        }
    }
    CHECK(bad == 0u);
    MESSAGE("A - A_0 == B F over F_p: " << (DIM * DIM) << " entries checked, "
            << bad << " mismatched");

    // The reachable spaces are the SAME SUBSPACE, which equal dimensions
    // alone would not show.
    auto basis = [&](wlxr::Model const& m) {
        wlxr::Echelon ech(p);
        std::vector<long long> v = unit(DIM, sidx);
        while (ech.insert(v)) v = wlxr::apply_stacked(m, v);
        return ech.canonical();
    };
    auto const b0 = basis(m0);
    auto const bs = basis(ms);
    CHECK(b0.size() == 102u);
    CHECK(bs.size() == 102u);
    CHECK(b0 == bs);               // identical reduced row echelon forms
    MESSAGE("reachable subspaces identical, not merely equidimensional: "
            << b0.size() << " basis rows, RREF equal: "
            << std::string(b0 == bs ? "yes" : "no"));
}

// --------------------------------------------------------------------------
// F2 + F3 -- the generalization, and the control that makes it non-vacuous.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E3: adding the source cell to any damping pattern is "
          "free") {
    long long const p = primes().front();
    std::size_t const sidx = icell(SRC_I, SRC_J);

    for (auto const& kc : kcases()) {
        auto cells = kc.cells;
        bool const had = std::find(cells.begin(), cells.end(), sidx)
                         != cells.end();
        REQUIRE_FALSE(had);
        auto const without = dim_for(damp_on(cells), p).dim;
        cells.push_back(sidx);
        auto const with = dim_for(damp_on(cells), p).dim;
        CHECK(with == without);                      // F2
        MESSAGE(kc.name << " -- without the source cell " << without
                << ", with it " << with);
    }

    // F3: any OTHER single cell does move the dimension, so F2 is a
    // statement about the input direction and not about damping generally.
    std::size_t moved = 0, total = 0;
    for (std::size_t i = 1; i <= 11u; ++i)
        for (std::size_t j = 1; j <= 11u; ++j) {
            if (icell(i, j) == sidx) continue;
            if ((i + j) % 5u != 0u) continue;        // a sample, for cost
            ++total;
            if (dim_for(damp_on({icell(i, j)}), p).dim > 102u) ++moved;
        }
    CHECK(total > 10u);
    CHECK(moved == total);
    MESSAGE("every one of " << total << " sampled non-source cells increases "
            "the dimension; the source cell alone does not");
}

// --------------------------------------------------------------------------
// S1 + S2 -- the spectral interaction bound.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E3: the spectral bound predicts the closure before the "
          "interaction is applied") {
    constexpr std::size_t L = NX - 1u;            // 12
    std::size_t nclasses = 0;
    auto const classes = mode_classes(L, nclasses);
    CHECK(nclasses == 55u);        // all modes, not only the accessible ones

    std::vector<KCase> cases = kcases();
    cases.push_back({"undamped", {}});

    for (auto const p : split_primes()) {
        for (auto const& kc : cases) {
            // J = [e_s, e_c...], as grid coordinates for the modal side.
            std::vector<std::pair<std::size_t, std::size_t>> pts{
                {SRC_I, SRC_J}};
            for (std::size_t i = 1; i <= 11u; ++i)
                for (std::size_t j = 1; j <= 11u; ++j)
                    if (std::find(kc.cells.begin(), kc.cells.end(),
                                  icell(i, j)) != kc.cells.end())
                        pts.push_back({i, j});

            auto const sb = wlxr::spectral_bound(L, p, pts, classes,
                                                 nclasses);
            REQUIRE(sb.ok);
            CHECK(sb.distinct_in_fp);

            // The same quantity the hard way, in the same field.
            auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                            damp_on(kc.cells), D_DEN);
            REQUIRE(m.ok);
            std::vector<std::vector<long long>> seeds;
            seeds.push_back(unit(IDIM, icell(SRC_I, SRC_J)));
            for (auto const c : kc.cells) seeds.push_back(unit(IDIM, c));
            auto const span = wlxr::span_sum_dim(m, seeds);

            CHECK(sb.dim == span.dim);            // S1

            if (p == split_primes().front()) {
                // S2: sharper than adding the individual Krylov dimensions.
                std::size_t h2 = 0;
                for (auto const& sd : seeds)
                    h2 += wlxr::krylov_K_dim(m, sd).dim;
                CHECK(sb.dim <= h2);
                MESSAGE(kc.name << " -- spectral bound " << sb.dim
                        << ", span sum " << span.dim << ", H2 sum of Krylov "
                        << "dimensions " << h2 << ", cost " << sb.mulmod
                        << " vs " << span.mulmod << " modular products");
            }
        }
    }
}

// --------------------------------------------------------------------------
// C1 -- closing the certification gap where it can be closed.
//
// The review's methodological point is correct: Gaussian elimination over F_p
// is exact over F_p, and rank over F_p <= rank over Q, so every figure in
// 002E2 is a LOWER bound on the rational answer. Agreement across primes is
// evidence, not a proof.
//
// Two things are done about it here.
//
//   (a) On grids small enough for exact rational arithmetic, the SAME
//       dimensions are recomputed over Q with Fractions, by an independent
//       implementation in another language (bench/op_rational_reach.py). The
//       figures below are its output, hardcoded, and checked here against the
//       modular computation. Agreement on every case closes the certificate
//       on those grids.
//
//   (b) For the UNDAMPED case the certificate closes at any size, because
//       2 * #{distinct eigenvalues} is a rigorous rational UPPER bound -- the
//       Krylov space lies in the span of the spectral projections of b, there
//       is one per distinct eigenvalue, and the second-order factorization
//       doubles it. The modular figure meets that bound exactly, so 102 on
//       13x13 is certified over Q and not merely bounded from below.
//
// What this does NOT settle: the damped figures on 13x13 (128, 146, 182 and
// the rest) remain modular lower bounds with 2 dim V as their only rational
// upper bound, which is not tight for E3 and E6. The annihilating-polynomial
// certificate the review proposes is not implemented here.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E3: modular dimensions agree with exact rational ones") {
    struct Case {
        std::size_t grid;                 // ambient grid side
        std::string name;
        std::vector<std::size_t> cells;   // interior indices
        std::size_t src;
        std::size_t dim_Q;                // from bench/op_rational_reach.py
    };
    std::vector<Case> cases;
    // 7x7 grid, 5x5 interior, source at interior index 11 (grid (3,2)).
    cases.push_back({7, "5x5 undamped", {}, 11, 22});
    cases.push_back({7, "5x5 source cell", {11}, 11, 22});
    cases.push_back({7, "5x5 one other cell", {18}, 11, 36});
    cases.push_back({7, "5x5 two cells", {6, 24}, 11, 46});
    std::vector<std::size_t> ring5;
    for (std::size_t i = 0; i < 5u; ++i)
        for (std::size_t j = 0; j < 5u; ++j)
            if (i == 0u || i == 4u || j == 0u || j == 4u)
                ring5.push_back(i * 5u + j);
    cases.push_back({7, "5x5 ring of 16", ring5, 11, 30});
    // 9x9 grid, 7x7 interior, source at interior index 23 (grid (4,3)).
    cases.push_back({9, "7x7 undamped", {}, 23, 42});
    cases.push_back({9, "7x7 source cell", {23}, 23, 42});
    cases.push_back({9, "7x7 one other cell", {32}, 23, 84});
    cases.push_back({9, "7x7 two cells", {8, 40}, 23, 72});

    for (auto const& c : cases) {
        std::size_t const idim = (c.grid - 2u) * (c.grid - 2u);
        for (auto const p : primes()) {
            std::vector<long long> d(idim, 0);
            for (auto const x : c.cells) d.at(x) = D_NUM;
            auto const m = wlxr::make_model(c.grid, c.grid, p, MU_NUM, MU_DEN,
                                            d, D_DEN);
            REQUIRE(m.ok);
            auto const r = wlxr::krylov_dim_exact(m,
                               unit(2u * idim, c.src));
            CHECK(r.dim == c.dim_Q);       // modular == rational
        }
        MESSAGE(c.name << " -- dim over Q " << c.dim_Q
                << ", dim over F_p the same over 4 primes");
    }

    // (b) The undamped certificate at full size: the modular figure meets the
    // rational upper bound 2 * #distinct, so it is exact over Q.
    std::size_t const upper = 2u * distinct_eigenvalues(NX, NY, SRC_I, SRC_J);
    std::size_t const lower = dim_for(std::vector<long long>(IDIM, 0),
                                      primes().front()).dim;
    CHECK(lower == upper);
    CHECK(upper == 102u);
    MESSAGE("13x13 undamped -- rational upper bound 2 x 51 = " << upper
            << ", modular lower bound " << lower
            << "; the two meet, so 102 is certified over Q");
}

// ==========================================================================
// WL-OP-002E4 -- exact certification.
//
// PREDICTIONS FROZEN BEFORE THESE CASES WERE COMPILED.
//
// A1  THE ANNIHILATING RELATION EXISTS AND HAS THE MEASURED DEGREE. The
//     Krylov recurrence terminates in a monic relation A^r b + sum a_j A^j b
//     = 0 with r equal to the reachable dimension, and Horner evaluation of
//     that polynomial at the operator returns the zero vector. Over F_p this
//     is exact. Predicted for every damping pattern.
//
// A2  A WRONG CERTIFICATE MUST FAIL. Perturbing any single coefficient, or
//     truncating the polynomial, must make the residual nonzero. Without
//     this the verifier could be vacuous -- it is the same discipline that
//     caught three tests in this repository that could not fail.
//
// A3  INTEGER SCALING IS FREE. M = qA has the same reachable space, so the
//     dimension computed from the integer operator must equal the one from
//     the rational model. Predicted identical for all patterns.
//
// A4  THE REALIZED OPERATOR IS THE SAME OBJECT HERE. The review is right
//     that the intended rational operator and the realized floating-point
//     one are different mathematical objects which may have different exact
//     reachable dimensions, and 002E2 measured them 0.75 ulp apart. The
//     prediction is that their exact dimensions are nonetheless IDENTICAL.
//
//     [The mechanism first written here was WRONG and is recorded because
//     the measurement corrected it. The claim was that K_realized is
//     bit-exactly cdt2 * L. The off-diagonal is -- those multiplies are by
//     exactly 1 against a unit vector -- but the DIAGONAL is not, because K
//     is recovered as M - I - Bb and that subtraction rounds. All 121
//     diagonal entries differ from -4*cdt2.
//
//     What the measurement then showed is better than the guess: the 121
//     diagonal offsets take exactly ONE distinct value, so
//
//         K_realized = cdt2 * L + eps * I   exactly,
//
//     a UNIFORM shift. Adding eps*I moves every eigenvalue by the same
//     amount, so it preserves every spectral degeneracy exactly, and the
//     reachable dimension depends on K only through those degeneracies. That
//     is why the realized dimensions match, and it is checked below as two
//     separate facts: the off-diagonal bit-exactness, and the diagonal
//     offsets being a single value.
//
//     The reason is specific, not general. It would not survive a
//     heterogeneous wave speed, where the per-cell multiplies are no longer
//     by powers of two and the shift would no longer be uniform.]
//
// ==========================================================================

// --------------------------------------------------------------------------
// A1 + A2 -- the certificate, and its falsifiability.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E4: the annihilating polynomial verifies, and a corrupted "
          "one does not") {
    long long const p = primes().front();
    std::size_t const src = icell(SRC_I, SRC_J);

    std::vector<KCase> cases = kcases();
    cases.push_back({"undamped", {}});

    for (auto const& kc : cases) {
        auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                        damp_on(kc.cells), D_DEN);
        REQUIRE(m.ok);
        auto const dep = wlxr::krylov_dependence(m, src);
        REQUIRE(dep.ok);
        auto const dim = wlxr::krylov_dim_exact(m, unit(DIM, src)).dim;

        // A1: the degree is the dimension, and the relation holds.
        CHECK(dep.degree == dim);
        auto const res = wlxr::annihilator_residual(m, src, dep.coeffs);
        bool zero = true;
        for (auto const x : res) if (x != 0) zero = false;
        CHECK(zero);

        // A2: corrupt one coefficient at a time -- every corruption must be
        // caught. Also a truncation, which a sloppy verifier would miss.
        std::size_t caught = 0, tried = 0;
        std::vector<std::size_t> spots{0u, dep.degree / 2u, dep.degree - 1u};
        for (auto const j : spots) {
            for (long long delta : {1LL, -1LL, 12345LL}) {
                auto bad = dep.coeffs;
                bad[j] = wlxr::addm(bad[j], ((delta % p) + p) % p, p);
                ++tried;
                auto const r2 = wlxr::annihilator_residual(m, src, bad);
                bool nz = false;
                for (auto const x : r2) if (x != 0) nz = true;
                if (nz) ++caught;
            }
        }
        {
            auto trunc = dep.coeffs;
            trunc.pop_back();
            ++tried;
            auto const r3 = wlxr::annihilator_residual(m, src, trunc);
            bool nz = false;
            for (auto const x : r3) if (x != 0) nz = true;
            if (nz) ++caught;
        }
        CHECK(caught == tried);
        MESSAGE(kc.name << " -- annihilating polynomial of degree "
                << dep.degree << " verifies; " << caught << " of " << tried
                << " corrupted certificates rejected");
    }
}

// --------------------------------------------------------------------------
// A4 -- the realized floating-point operator, treated as the exact dyadic
// object it is.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E4: the realized operator has the same exact dimensions") {
    using namespace wavelab;
    long long const p = primes().front();
    std::size_t const src = icell(SRC_I, SRC_J);

    auto const g = wltc::make_grid2(static_cast<Index>(NX),
                                    static_cast<Index>(NY));
    auto const med0 = Medium<2>::uniform(g, Real{1}, Real{0});
    double const dt = 0.4 * static_cast<double>(cfl_dt_max<2>(g, med0.max_c()));
    double const alpha = (static_cast<double>(D_NUM)
                          / static_cast<double>(D_DEN)) / dt;

    struct Pat { std::string name; std::vector<std::size_t> cells;
                 std::size_t want; };
    std::vector<Pat> pats = {
        {"undamped", {}, 102u},
        {"one damped cell", {icell(6, 6)}, 128u},
        {"two separated", {icell(3, 3), icell(9, 9)}, 168u},
        {"cluster of 5", {icell(6, 6), icell(5, 6), icell(7, 6), icell(6, 5),
                          icell(6, 7)}, 146u},
    };

    bool checked_scalar = false;
    for (auto const& pat : pats) {
        std::vector<double> a(IDIM, 0.0);
        for (auto const c : pat.cells) a.at(c) = alpha;
        auto const sd = wlpc::extract_spatial(static_cast<Index>(NX),
                                              static_cast<Index>(NY), a);
        REQUIRE(sd.ok);
        REQUIRE(sd.n == IDIM);

        if (!checked_scalar) {
            // Two separate facts. (1) Every OFF-diagonal entry is bit-exactly
            // cdt2 or zero. (2) The diagonal offsets K[c][c] + 4*cdt2 take a
            // single value, so K = cdt2*L + eps*I exactly.
            double cdt2 = 0.0;
            for (std::size_t r = 0; r < IDIM && cdt2 == 0.0; ++r)
                for (std::size_t c = 0; c < IDIM; ++c)
                    if (r != c && sd.K[r][c] != 0.0) { cdt2 = sd.K[r][c];
                                                        break; }
            REQUIRE(cdt2 != 0.0);
            std::size_t off = 0;
            std::set<double> offsets;
            for (std::size_t i = 1; i <= 11u; ++i)
                for (std::size_t j = 1; j <= 11u; ++j) {
                    std::size_t const c = icell(i, j);
                    offsets.insert(sd.K[c][c] - (-4.0 * cdt2));
                    for (std::size_t r = 0; r < IDIM; ++r) {
                        if (r == c) continue;        // diagonal handled above
                        double want = 0.0;
                        if ((i > 1u && r == icell(i - 1u, j))
                            || (i < 11u && r == icell(i + 1u, j))
                            || (j > 1u && r == icell(i, j - 1u))
                            || (j < 11u && r == icell(i, j + 1u)))
                            want = cdt2;
                        if (sd.K[r][c] != want) ++off;
                    }
                }
            CHECK(off == 0u);               // off-diagonal bit-exact
            CHECK(offsets.size() == 1u);    // a UNIFORM diagonal shift
            double const eps = *offsets.begin();
            double const ulp = SINGLE ? 1.1920928955078125e-07
                                      : 2.220446049250313e-16;
            MESSAGE("realized K = cdt2 * L + eps * I exactly, cdt2 = "
                    << cdt2 << ", one distinct diagonal offset eps = " << eps
                    << " (" << (eps / ulp) << " ulp), off-diagonal mismatches "
                    << off);
            checked_scalar = true;
        }

        // The realized stacked operator, converted to F_p exactly.
        std::vector<std::vector<long long>> A(DIM,
                std::vector<long long>(DIM, 0));
        for (std::size_t i = 0; i < IDIM; ++i) {
            for (std::size_t j = 0; j < IDIM; ++j)
                A[i][j] = wlxr::double_mod(sd.K[i][j], p);
            A[i][i] = wlxr::addm(A[i][i],
                                 wlxr::double_mod(2.0 - sd.d[i], p), p);
            A[i][IDIM + i] = wlxr::double_mod(-(1.0 - sd.d[i]), p);
            A[IDIM + i][i] = 1 % p;
        }
        auto const r = wlxr::krylov_dim_rows(A, src, p);
        CHECK(r.dim == pat.want);
        MESSAGE(pat.name << " -- realized floating-point operator, exact "
                "dimension " << r.dim << "; intended rational model "
                << pat.want);
    }
}
