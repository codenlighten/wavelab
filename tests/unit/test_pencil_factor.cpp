// WL-OP-002E5 -- explaining the strict joint-closure gaps through the
// quadratic pencil's cancellation factor.
//
// The hypotheses G1-G6 were frozen in bench/WL_OP_002E5_PROTOCOL.md, and the
// review's tests E5.1-E5.9 were frozen with it, BEFORE any of this ran. The
// outcomes are recorded below as they came out.
//
// E5.1  RESOLVENT IDENTITY. (zI-A)^{-1}B = (z Q(z)^{-1}b, Q(z)^{-1}b),
//       checked at random points of F_p against the probed operators, not
//       assumed from the intended algebra.
//
// E5.2  RESTRICTED PENCIL. A restricted to V (+) V, built by probing, with
//       the invariance M V, N V subset V checked rather than assumed.
//
// E5.3  CANCELLATION FACTOR. g = charpoly(A|_{V+V}) / p_b, with exact
//       division. deg g must equal 2 dim V - dim R; a nonzero remainder
//       would refute the whole framing.
//
// E5.4  THE TWO DEGREE-60 FACTORS. Are they the same polynomial, or two
//       different polynomials of the same degree?
//
// E5.5  THE MECHANISM, found after the sweep refuted G1. In this sweep the
//       deficit is 0 or 60 and nothing else, every strict case has a
//       dihedrally symmetric damped set, and giving the cells distinct values
//       takes the deficit to 0. The candidate explanation: a symmetric damped
//       set with EQUAL values makes D commute with the grid symmetry, so the
//       restricted spatial operator M|_V acquires repeated eigenvalues, and
//       each repeat costs the Krylov sequence two dimensions.
//          Tested here as: deficit == 2 * (dim V - distinct eigenvalues of
//       M|_V). This was formed AFTER measurement and is therefore a fit to
//       this sweep until it predicts an unseen configuration (E5.8).
//
// E5.7  EQUAL VERSUS DISTINCT damping values.
//
// E5.9  The polynomial route against exact Krylov certification: deg p_b
//       must reproduce the dimensions 002E4 certified over the rationals.

#include "pencil_factor.hpp"

#include <doctest/doctest.h>

#include <cstdint>
#include <set>
#include <string>
#include <vector>

namespace {

constexpr std::size_t NX = 13, NY = 13;
constexpr std::size_t IDIM = 121, DIM = 242;
constexpr std::size_t SRC_I = 4, SRC_J = 3;
constexpr long long MU_NUM = 2, MU_DEN = 25;
constexpr long long D_NUM = 1, D_DEN = 10;

std::vector<long long> pf_primes() {
    return {2147483647LL, 2000000011LL, 1000000007LL};
}

std::size_t icell(std::size_t i, std::size_t j) {
    return (i - 1u) * 11u + (j - 1u);
}

std::vector<long long> damp_on(std::vector<std::size_t> const& cells,
                               long long num = D_NUM) {
    std::vector<long long> d(IDIM, 0);
    for (auto const c : cells) d[c] = num;
    return d;
}

struct Conf {
    std::string name;
    std::vector<std::size_t> cells;
    std::size_t certified;     // the rational dimension 002E4 certified
};

std::vector<std::size_t> ring_cells() {
    std::vector<std::size_t> r;
    for (std::size_t i = 1; i <= 11u; ++i)
        for (std::size_t j = 1; j <= 11u; ++j)
            if (i == 1u || i == 11u || j == 1u || j == 11u)
                r.push_back(icell(i, j));
    return r;
}

std::vector<std::size_t> sparse_cells() {
    std::set<std::size_t> s;
    for (std::size_t t = 0; t < 8u; ++t)
        s.insert(icell(1u + (3u * t + 1u) % 11u, 1u + (7u * t + 2u) % 11u));
    return {s.begin(), s.end()};
}

std::vector<Conf> confs() {
    return {
        {"undamped", {}, 102},
        {"one damped cell", {icell(6, 6)}, 128},
        {"two separated", {icell(3, 3), icell(9, 9)}, 168},
        {"cluster of 5",
         {icell(6, 6), icell(5, 6), icell(7, 6), icell(6, 5), icell(6, 7)},
         146},
        {"sparse of 8", sparse_cells(), 234},
        {"strip of 11",
         [] {
             std::vector<std::size_t> s;
             for (std::size_t j = 1; j <= 11u; ++j) s.push_back(icell(6, j));
             return s;
         }(),
         178},
        {"boundary ring", ring_cells(), 182},
    };
}

} // namespace

// --------------------------------------------------------------------------
// E5.1 -- the resolvent identity, at random points, on the probed operators.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E5: the quadratic-pencil resolvent identity holds "
          "exactly") {
    std::size_t checked = 0, singular = 0;
    for (auto const& cf : {confs()[0], confs()[3], confs()[6]}) {
        for (auto const p : {pf_primes()[0], pf_primes()[1]}) {
            auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                            damp_on(cf.cells), D_DEN);
            REQUIRE(m.ok);
            auto const A = wlpf::stacked_matrix(m);

            // Deterministic pseudo-random evaluation points.
            std::uint64_t st = 0x9E3779B97F4A7C15ULL;
            for (std::size_t trial = 0; trial < 6u; ++trial) {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                long long const z =
                    static_cast<long long>(st % static_cast<std::uint64_t>(p));
                if (z == 0) continue;

                // Left side: (zI - A)^{-1} B over the full 2n space.
                wlpf::Mat zIA = A;
                for (std::size_t i = 0; i < DIM; ++i)
                    for (std::size_t j = 0; j < DIM; ++j)
                        zIA[i][j] = wlxr::subm(i == j ? z : 0, A[i][j], p);
                std::vector<long long> rhs(DIM, 0);
                rhs[icell(SRC_I, SRC_J)] = 1 % p;
                bool ok1 = false;
                auto const x = wlpf::solve_mod(zIA, rhs, p, ok1);

                // Right side: Q(z)^{-1} b over the interior.
                std::vector<long long> b(IDIM, 0);
                b[icell(SRC_I, SRC_J)] = 1 % p;
                bool ok2 = false;
                auto const y =
                    wlpf::solve_mod(wlpf::pencil_at(m, z), b, p, ok2);

                if (!ok1 || !ok2) { ++singular; continue; }
                ++checked;
                std::size_t bad = 0;
                for (std::size_t i = 0; i < IDIM; ++i) {
                    if (x[i] != wlxr::mulm(z, y[i], p)) ++bad;
                    if (x[IDIM + i] != y[i]) ++bad;
                }
                CHECK(bad == 0u);
            }
        }
    }
    CHECK(checked >= 20u);
    MESSAGE("resolvent identity verified at " << checked
            << " random points (" << singular << " singular, skipped)");
}

// --------------------------------------------------------------------------
// E5.2 + E5.3 + E5.9 -- the restricted pencil, the cancellation factor, and
// agreement with the rational certificates.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E5: dim R = 2 dim V - deg g, with g an exact divisor") {
    for (auto const& cf : confs()) {
        std::vector<std::size_t> degs, vs, rs;
        for (auto const p : pf_primes()) {
            auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                            damp_on(cf.cells), D_DEN);
            REQUIRE(m.ok);
            auto const f = wlpf::cancellation_factor(m, icell(SRC_I, SRC_J));
            REQUIRE(f.ok);

            // The closure really is invariant under both M and N.
            CHECK(f.invariant);
            // charpoly of a 2d x 2d matrix has degree 2d.
            CHECK(wlpf::poly_degree(f.charpoly_v) == 2u * f.dim_v);
            // p_b divides it exactly. A nonzero remainder refutes the framing.
            CHECK(f.divides);
            CHECK(wlpf::poly_degree(f.p_b) == f.dim_r);
            CHECK(wlpf::poly_degree(f.g) == 2u * f.dim_v - f.dim_r);
            // E5.9: the polynomial route reproduces the certified dimension.
            CHECK(f.dim_r == cf.certified);

            degs.push_back(wlpf::poly_degree(f.g));
            vs.push_back(f.dim_v);
            rs.push_back(f.dim_r);
        }
        for (std::size_t i = 1; i < degs.size(); ++i) {
            CHECK(degs[i] == degs[0]);
            CHECK(vs[i] == vs[0]);
            CHECK(rs[i] == rs[0]);
        }
        MESSAGE(cf.name << " -- dim V " << vs[0] << ", 2 dim V "
                << 2u * vs[0] << ", dim R " << rs[0] << ", deg g "
                << degs[0]);
    }
}

// --------------------------------------------------------------------------
// E5.4 -- are the two degree-60 factors the same polynomial?
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E5: the two degree-60 cancellation factors compared") {
    std::size_t equal_count = 0, trials = 0;
    std::vector<std::size_t> gcd_degs;
    for (auto const p : pf_primes()) {
        auto const m3 = wlxr::make_model(
            NX, NY, p, MU_NUM, MU_DEN, damp_on(confs()[3].cells), D_DEN);
        auto const m6 = wlxr::make_model(
            NX, NY, p, MU_NUM, MU_DEN, damp_on(confs()[6].cells), D_DEN);
        REQUIRE(m3.ok);
        REQUIRE(m6.ok);
        auto const f3 = wlpf::cancellation_factor(m3, icell(SRC_I, SRC_J));
        auto const f6 = wlpf::cancellation_factor(m6, icell(SRC_I, SRC_J));
        REQUIRE(f3.ok);
        REQUIRE(f6.ok);
        REQUIRE(wlpf::poly_degree(f3.g) == 60u);
        REQUIRE(wlpf::poly_degree(f6.g) == 60u);

        auto const g3 = wlpf::poly_scale(
            f3.g, wlxr::invm(f3.g.back(), p), p);
        auto const g6 = wlpf::poly_scale(
            f6.g, wlxr::invm(f6.g.back(), p), p);
        ++trials;
        if (g3 == g6) ++equal_count;
        auto const gg = wlpf::poly_gcd(g3, g6, p);
        gcd_degs.push_back(wlpf::poly_degree(gg));

        // Reciprocal-root structure: is g palindromic?
        bool const pal3 = (g3 == wlpf::poly_scale(
            wlpf::poly_reverse(g3, p),
            wlxr::invm(wlpf::poly_reverse(g3, p).back(), p), p));
        bool const pal6 = (g6 == wlpf::poly_scale(
            wlpf::poly_reverse(g6, p),
            wlxr::invm(wlpf::poly_reverse(g6, p).back(), p), p));
        MESSAGE("prime " << p << " -- deg gcd(g3,g6) "
                << wlpf::poly_degree(gg) << ", g3 == g6 "
                << (g3 == g6 ? 1 : 0) << ", palindromic g3 "
                << (pal3 ? 1 : 0) << " g6 " << (pal6 ? 1 : 0)
                << ", g3(1) " << wlpf::poly_eval(g3, 1 % p, p)
                << ", g6(1) " << wlpf::poly_eval(g6, 1 % p, p));
    }
    for (std::size_t i = 1; i < gcd_degs.size(); ++i)
        CHECK(gcd_degs[i] == gcd_degs[0]);
    MESSAGE("the two degree-60 factors are identical in "
            << equal_count << " of " << trials
            << " primes; deg gcd = " << gcd_degs[0]);
}

// --------------------------------------------------------------------------
// E5.7 -- equal against distinct damping values, through the factor.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E5: distinct damping values and the cancellation "
          "factor") {
    long long const p = pf_primes()[0];
    for (auto const& cf : {confs()[3], confs()[6]}) {
        std::vector<long long> d(IDIM, 0);
        long long t = 1;
        for (auto const c : cf.cells) d[c] = t++;
        auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, d, 100);
        REQUIRE(m.ok);
        auto const f = wlpf::cancellation_factor(m, icell(SRC_I, SRC_J));
        REQUIRE(f.ok);
        CHECK(f.divides);
        CHECK(wlpf::poly_degree(f.g) == 2u * f.dim_v - f.dim_r);
        MESSAGE(cf.name << " with distinct values -- dim V " << f.dim_v
                << ", dim R " << f.dim_r << ", deg g "
                << wlpf::poly_degree(f.g));
    }
}

// --------------------------------------------------------------------------
// E5.5 -- the mechanism: does the deficit count repeated eigenvalues of the
// restricted spatial operator?
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E5: the deficit counts repeated eigenvalues of M|_V") {
    std::size_t agree = 0, total = 0;
    for (auto const& cf : confs()) {
        std::vector<std::size_t> excess;
        std::size_t def = 0, dv = 0, dist = 0;
        for (auto const p : pf_primes()) {
            auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                            damp_on(cf.cells), D_DEN);
            REQUIRE(m.ok);
            auto const res = wlpf::restrict_to_closure(
                m, [&] {
                    std::vector<long long> b(IDIM, 0);
                    b[icell(SRC_I, SRC_J)] = 1 % p;
                    return b;
                }());
            REQUIRE(res.ok);
            auto const cp = wlpf::charpoly(res.M, p);
            REQUIRE(wlpf::poly_degree(cp) == res.d);
            std::size_t const nd = wlpf::distinct_roots(cp, p);
            excess.push_back(res.d - nd);
            dv = res.d;
            dist = nd;
            auto const f = wlpf::cancellation_factor(m, icell(SRC_I, SRC_J));
            REQUIRE(f.ok);
            def = 2u * f.dim_v - f.dim_r;
        }
        for (std::size_t i = 1; i < excess.size(); ++i)
            CHECK(excess[i] == excess[0]);
        ++total;
        if (def == 2u * excess[0]) ++agree;
        MESSAGE(cf.name << " -- dim V " << dv << ", distinct eigenvalues of "
                "M|_V " << dist << ", excess " << excess[0]
                << ", 2 x excess " << 2u * excess[0] << ", deficit " << def
                << (def == 2u * excess[0]
                        ? std::string()
                        : std::string("   [DOES NOT MATCH]")));
    }
    MESSAGE("the relation deficit == 2 x excess holds in " << agree
            << " of " << total << " configurations");
    CHECK(agree == total);
}

// --------------------------------------------------------------------------
// E5.8 -- PREDICTION. The relation above was fitted to the seven
// configurations of 002E2, so on its own it is a description, not a law. Here
// it predicts dim R on configurations it was never fitted to, from the
// SPATIAL side only: dim V and the distinct eigenvalues of M|_V, never the
// temporal Krylov. The prediction is formed and compared in the same breath,
// and the cost of each route is counted.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E5: the spatial predictor gets unseen configurations "
          "right") {
    long long const p = pf_primes()[0];

    struct Fresh {
        std::string name;
        std::vector<std::size_t> cells;
    };
    std::vector<Fresh> fresh;
    // Dihedrally symmetric, and none of these is among the seven fitted.
    {
        std::vector<std::size_t> blk;
        for (std::size_t a = 5; a <= 7u; ++a)
            for (std::size_t b = 5; b <= 7u; ++b) blk.push_back(icell(a, b));
        fresh.push_back({"centred 3x3 block", blk});
    }
    {
        std::vector<std::size_t> dia;
        for (std::size_t i = 1; i <= 11u; ++i) {
            dia.push_back(icell(i, i));
            dia.push_back(icell(i, 12u - i));
        }
        std::sort(dia.begin(), dia.end());
        dia.erase(std::unique(dia.begin(), dia.end()), dia.end());
        fresh.push_back({"both diagonals", dia});
    }
    for (std::size_t t : {2u, 3u}) {
        std::vector<std::size_t> ring;
        for (std::size_t i = t; i <= 12u - t; ++i)
            for (std::size_t j = t; j <= 12u - t; ++j)
                if (i == t || i == 12u - t || j == t || j == 12u - t)
                    ring.push_back(icell(i, j));
        fresh.push_back({"ring inset " + std::to_string(t - 1u), ring});
    }
    fresh.push_back({"four corners", {icell(1, 1), icell(1, 11),
                                      icell(11, 1), icell(11, 11)}});
    // A symmetric X of 9 cells, and a symmetric frame of 8 -- both new shapes.
    {
        std::vector<std::size_t> x{icell(6, 6)};
        for (std::size_t t = 1; t <= 2u; ++t) {
            x.push_back(icell(6 - t, 6 - t));
            x.push_back(icell(6 - t, 6 + t));
            x.push_back(icell(6 + t, 6 - t));
            x.push_back(icell(6 + t, 6 + t));
        }
        std::sort(x.begin(), x.end());
        fresh.push_back({"centred X of 9", x});
    }
    {
        std::vector<std::size_t> f;
        for (std::size_t t : {4u, 8u}) {
            f.push_back(icell(t, 4));
            f.push_back(icell(t, 8));
            f.push_back(icell(4, t));
            f.push_back(icell(8, t));
        }
        std::sort(f.begin(), f.end());
        f.erase(std::unique(f.begin(), f.end()), f.end());
        fresh.push_back({"inner square of 4", f});
    }
    // Asymmetric controls: the predictor must not invent a deficit.
    fresh.push_back({"off-centre plus5",
                     {icell(4, 8), icell(3, 8), icell(5, 8), icell(4, 7),
                      icell(4, 9)}});
    fresh.push_back({"L shape of 7",
                     {icell(2, 2), icell(3, 2), icell(4, 2), icell(5, 2),
                      icell(5, 3), icell(5, 4), icell(5, 5)}});

    std::size_t right = 0;
    for (auto const& fr : fresh) {
        auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN,
                                        damp_on(fr.cells), D_DEN);
        REQUIRE(m.ok);
        std::vector<long long> b(IDIM, 0);
        b[icell(SRC_I, SRC_J)] = 1 % p;

        // --- the spatial route: no temporal operator is ever applied ---
        std::size_t const c0 = wlxr::g_mulmod;
        auto const res = wlpf::restrict_to_closure(m, b);
        REQUIRE(res.ok);
        REQUIRE(res.invariant);
        auto const cp = wlpf::charpoly(res.M, p);
        std::size_t const nd = wlpf::distinct_roots(cp, p);
        std::size_t const predicted = 2u * res.d - 2u * (res.d - nd);
        std::size_t const cost_spatial = wlxr::g_mulmod - c0;

        // --- the temporal route: the exact Krylov dimension ---
        std::size_t const c1 = wlxr::g_mulmod;
        auto const actual = wlxr::krylov_dim_exact(
            m, [&] {
                std::vector<long long> v(DIM, 0);
                v[icell(SRC_I, SRC_J)] = 1 % p;
                return v;
            }());
        std::size_t const cost_temporal = wlxr::g_mulmod - c1;

        CHECK(predicted == actual.dim);
        if (predicted == actual.dim) ++right;
        MESSAGE(fr.name << " (k=" << fr.cells.size() << ") -- predicted "
                << predicted << ", actual " << actual.dim << ", dim V "
                << res.d << ", distinct " << nd << ", deficit "
                << 2u * (res.d - nd) << ";  mulmods spatial " << cost_spatial
                << " temporal " << cost_temporal);
    }
    MESSAGE("the spatial predictor was right in " << right << " of "
            << fresh.size() << " unseen configurations");
    CHECK(right == fresh.size());
}
