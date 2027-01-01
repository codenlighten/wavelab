// WL-OP-002E6 -- exact classification of structure-preserving perturbations.
//
// The frozen protocol is bench/WL_OP_002E6_PROTOCOL.md. Tests S1-S9 and the
// predictions P1-P7 are named in the checks below.
#include <doctest/doctest.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "cyclotomic.hpp"
#include "exact_reach.hpp"
#include "perturb_class.hpp"
#include "wiedemann.hpp"

namespace {

// Split primes: p = 1 (mod 240), so a primitive 2L-th root of unity exists in
// F_p for every L used here (12, 10, 8) and the closed-form spectrum of
// accessible_eigenvalues is available.
std::vector<long long> pb_primes() { return {2147482801LL, 2147482081LL}; }

constexpr std::size_t PB_NX = 13u;        // interior 11 x 11 = 121
constexpr std::size_t PB_SI = 4u;         // source grid position
constexpr std::size_t PB_SJ = 3u;
constexpr long long PB_MU_NUM = 2;        // mu = (c dt / h)^2 at cfl 0.4
constexpr long long PB_MU_DEN = 25;

struct Built {
    wlxr::Model m;
    wlpb::Rows k;
    wlpb::Rows a;
    std::vector<long long> b;     // spatial e_s, length n
    std::vector<long long> xb;    // stacked e_s, length 2n
    std::size_t src = 0;
};

// The undamped model on an nside x nside grid with the source at grid (si,sj).
Built build(std::size_t nside, std::size_t si, std::size_t sj, long long p) {
    Built r;
    std::size_t const n = (nside - 2u) * (nside - 2u);
    r.m = wlxr::make_model(nside, nside, p, PB_MU_NUM, PB_MU_DEN,
                           std::vector<long long>(n, 0), 1);
    if (!r.m.ok) return r;
    r.src = wlxr::idx_of(r.m, si, sj);
    r.k = wlpb::dense_K(r.m);
    r.a = wlpb::dense_stacked(r.m, r.k);
    r.b.assign(r.m.n, 0);
    r.b[r.src] = 1 % p;
    r.xb.assign(2u * r.m.n, 0);
    r.xb[r.src] = 1 % p;
    return r;
}

// K + shift*I + (scale-1)*K, i.e. scale*K + shift*I, as dense rows.
wlpb::Rows affine(wlpb::Rows const& k, long long scale, long long shift,
                  long long p) {
    wlpb::Rows out;
    out.reserve(k.size());
    for (std::size_t i = 0; i < k.size(); ++i) {
        std::vector<long long> row(k.size(), 0);
        for (std::size_t j = 0; j < k.size(); ++j) {
            row[j] = wlxr::mulm(k[i][j], ((scale % p) + p) % p, p);
        }
        row[i] = wlxr::addm(row[i], ((shift % p) + p) % p, p);
        out.push_back(std::move(row));
    }
    return out;
}

} // namespace

// --------------------------------------------------------------------------
// Baseline: the dense operators must BE the model, not merely resemble it,
// and the unperturbed dimensions must reproduce the certified figures.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: the dense operators reproduce the matrix-free model") {
    long long const p = pb_primes()[0];
    auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
    REQUIRE(bt.m.ok);
    REQUIRE(bt.m.n == 121u);

    wlwd::Rng rng(0x002E6001ull);
    for (int trial = 0; trial < 4; ++trial) {
        std::vector<long long> u(bt.m.n), x(2u * bt.m.n);
        for (auto& e : u) e = static_cast<long long>(rng.next() % static_cast<std::uint64_t>(p));
        for (auto& e : x) e = static_cast<long long>(rng.next() % static_cast<std::uint64_t>(p));
        CHECK(wlpb::apply_rows(bt.k, u, p) == wlxr::apply_K(bt.m, u));
        CHECK(wlpb::apply_rows(bt.a, x, p) == wlxr::apply_stacked(bt.m, x));
    }

    auto const lam = wlpb::accessible_eigenvalues(PB_NX - 1u, PB_SI, PB_SJ,
                                                  bt.m.mu, p);
    REQUIRE_FALSE(lam.empty());
    auto const v = wlpb::krylov_echelon(bt.k, bt.b, p);
    auto const rr = wlpb::krylov_echelon(bt.a, bt.xb, p);

    // 002E2's certified figures: 72 accessible modes, 51 distinct eigenvalues,
    // dim V = 51 and dim R = 102.
    CHECK(wlxr::accessible_modes(PB_NX, PB_NX, PB_SI, PB_SJ) == 72u);
    CHECK(lam.size() == 51u);
    CHECK(v.rank() == lam.size());
    CHECK(rr.rank() == 2u * v.rank());
    MESSAGE("  modes=72 distinct=" << lam.size() << " dim V=" << v.rank()
            << " dim R=" << rr.rank());
}

// --------------------------------------------------------------------------
// S1, S2, P1: affine perturbations preserve the SPACE, not just its size.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: affine perturbations preserve the reachable subspace") {
    for (long long const p : pb_primes()) {
        auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
        REQUIRE(bt.m.ok);
        auto const v0 = wlpb::krylov_echelon(bt.k, bt.b, p);
        auto const r0 = wlpb::krylov_echelon(bt.a, bt.xb, p);

        struct Case { long long scale, shift; };
        std::vector<Case> const cases = {
            {1, 1}, {1, -1}, {1, 7}, {1, p - 3},      // S1 uniform shift
            {2, 0}, {p - 1, 0}, {999983, 0},           // S2 uniform scaling
            {3, 5}, {p - 2, p - 11},                   // both at once
        };
        for (auto const& c : cases) {
            auto const kp = affine(bt.k, c.scale, c.shift, p);
            auto const vp = wlpb::krylov_echelon(kp, bt.b, p);
            CHECK(vp.rank() == v0.rank());
            CHECK(wlpb::subspace_equal(vp, v0));          // P1: same SPACE

            auto const ap = wlpb::dense_stacked(bt.m, kp);
            auto const rp = wlpb::krylov_echelon(ap, bt.xb, p);
            CHECK(rp.rank() == r0.rank());
            CHECK(wlpb::subspace_equal(rp, r0));
        }

        // Control: scale 0 is not an affine perturbation with nonzero leading
        // coefficient, and it must collapse the space to the source alone.
        auto const kz = affine(bt.k, 0, 0, p);
        CHECK(wlpb::krylov_echelon(kz, bt.b, p).rank() == 1u);
    }
}

// --------------------------------------------------------------------------
// S3, P2, P3, P4: Law A. dim K(q(K), b) = #distinct q(lambda).
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: Law A predicts the dimension of a polynomial perturbation") {
    for (long long const p : pb_primes()) {
        auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
        REQUIRE(bt.m.ok);
        auto const lam = wlpb::accessible_eigenvalues(PB_NX - 1u, PB_SI, PB_SJ,
                                                      bt.m.mu, p);
        REQUIRE(lam.size() == 51u);

        // The pair to collide has to be NAMED, and sorting F_p residues does
        // not name anything: it picks a different element on each prime. The
        // two classes are therefore selected in Z, by the 002C2 cyclotomic
        // reduction, and only then evaluated in F_p.
        auto const sp = wlpb::exact_spectrum(PB_NX - 1u, PB_SI, PB_SJ);
        REQUIRE(sp.ok);
        CHECK(sp.modes == 72u);
        CHECK(sp.distinct.size() == lam.size());   // the Z and F_p counts agree
        std::size_t const qcond = 2u * (PB_NX - 1u);
        auto const target = wlcy::rem_monic(
            wlpb::poly_add(sp.distinct[0], sp.distinct[1]),
            wlcy::cyclotomic(qcond));
        std::size_t const exact_pairs =
            wlpb::exact_pairs_with_sum(sp, target, qcond);
        long long const sum01 = wlxr::addm(
            wlpb::mode_value_fp(PB_NX - 1u, sp.rep[0].first, sp.rep[0].second,
                                bt.m.mu, p),
            wlpb::mode_value_fp(PB_NX - 1u, sp.rep[1].first, sp.rep[1].second,
                                bt.m.mu, p), p);
        long long const c_collide = wlxr::subm(0, sum01, p);
        std::size_t const colliding_pairs = wlpb::pairs_with_sum(lam, sum01, p);
        // F_p must not invent a degeneracy that Z does not have.
        CHECK(colliding_pairs == exact_pairs);

        struct Q { char const* name; std::vector<long long> c; };
        std::vector<Q> const qs = {
            {"x",              {0, 1}},
            {"x + 7",          {7, 1}},
            {"3x",             {0, 3}},
            {"3x + 5",         {5, 3}},
            {"x^2",            {0, 0, 1}},
            {"x^2 + cx",       {0, c_collide, 1}},
            {"x^3",            {0, 0, 0, 1}},
            {"x^2 + 3x + 5",   {5, 3, 1}},
            {"2x^3 + x",       {0, 1, 0, 2}},
        };
        for (auto const& q : qs) {
            auto const kq = wlpb::poly_matrix(bt.k, q.c, p);
            std::size_t const measured = wlpb::krylov_echelon(kq, bt.b, p).rank();
            std::size_t const predicted = wlpb::distinct_poly_values(lam, q.c, p);
            CHECK(measured == predicted);                      // P4
            MESSAGE("  q=" << std::string(q.name) << " dim=" << measured
                    << " predicted=" << predicted);
        }

        // P2: squaring is injective on a one-signed spectrum, so x^2 costs
        // nothing even though it is not affine.
        CHECK(wlpb::distinct_poly_values(lam, {0, 0, 1}, p) == lam.size());
        CHECK(wlpb::krylov_echelon(wlpb::poly_matrix(bt.k, {0, 0, 1}, p),
                                   bt.b, p).rank() == lam.size());

        // P3: the shifted square drops exactly as many dimensions as there are
        // pairs summing to -c. The prediction said one; the count decides.
        std::size_t const shifted =
            wlpb::krylov_echelon(wlpb::poly_matrix(bt.k, {0, c_collide, 1}, p),
                                 bt.b, p).rank();
        CHECK(lam.size() - shifted == colliding_pairs);
        CHECK(lam.size() - shifted == exact_pairs);
        MESSAGE("  x^2+cx: dim " << lam.size() << " -> " << shifted
                << ", colliding pairs=" << colliding_pairs
                << " (exact over Z: " << exact_pairs << ")");
    }
}

// --------------------------------------------------------------------------
// S4: source-aligned feedback. A -> A + B F for arbitrary F leaves R(A,B)
// identical, because the added range lies inside the input subspace.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: source-aligned feedback leaves the reachable space") {
    long long const p = pb_primes()[0];
    auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
    REQUIRE(bt.m.ok);
    auto const r0 = wlpb::krylov_echelon(bt.a, bt.xb, p);

    wlwd::Rng rng(0x002E6004ull);
    for (int trial = 0; trial < 5; ++trial) {
        auto ap = bt.a;
        for (std::size_t j = 0; j < 2u * bt.m.n; ++j) {
            ap[bt.src][j] = wlxr::addm(
                ap[bt.src][j],
                static_cast<long long>(rng.next() % static_cast<std::uint64_t>(p)), p);
        }
        auto const rp = wlpb::krylov_echelon(ap, bt.xb, p);
        CHECK(rp.rank() == r0.rank());
        CHECK(wlpb::subspace_equal(rp, r0));
    }
}

// --------------------------------------------------------------------------
// S5, P5: range containment. ran(dK) inside V forces K(K',b) inside V.
// S6, P6: a heterogeneous diagonal leaves V, and containment fails.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: range containment is what keeps the perturbation harmless") {
    long long const p = pb_primes()[0];
    auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
    REQUIRE(bt.m.ok);
    auto const v0 = wlpb::krylov_echelon(bt.k, bt.b, p);
    auto const vbasis = v0.canonical();
    std::size_t const dimv = v0.rank();

    wlwd::Rng rng(0x002E6005ull);
    for (int trial = 0; trial < 4; ++trial) {
        // dK = sum_t v_t w_t^T with every v_t a basis vector of V, so the
        // range of dK is contained in V by construction.
        wlpb::Rows kp = bt.k;
        for (int t = 0; t < 3; ++t) {
            auto const& vt = vbasis[static_cast<std::size_t>(rng.next() % vbasis.size())];
            std::vector<long long> w(bt.m.n, 0);
            for (auto& e : w) {
                e = static_cast<long long>(rng.next() % static_cast<std::uint64_t>(p));
            }
            for (std::size_t i = 0; i < bt.m.n; ++i) {
                if (vt[i] == 0) continue;
                for (std::size_t j = 0; j < bt.m.n; ++j) {
                    if (w[j] != 0) {
                        kp[i][j] = wlxr::addm(kp[i][j], wlxr::mulm(vt[i], w[j], p), p);
                    }
                }
            }
        }
        auto const vp = wlpb::krylov_echelon(kp, bt.b, p);
        CHECK(vp.rank() <= dimv);
        CHECK(wlpb::spans_contained(vbasis, vp.canonical(), p));   // P5

        auto const ap = wlpb::dense_stacked(bt.m, kp);
        auto const rp = wlpb::krylov_echelon(ap, bt.xb, p);
        CHECK(rp.rank() <= 2u * dimv);
        MESSAGE("  range-in-V trial " << trial << ": dim V'=" << vp.rank()
                << " (<= " << dimv << "), dim R'=" << rp.rank()
                << " (<= " << 2u * dimv << ")");
    }

    // S6/P6: a genuinely heterogeneous diagonal. Its range is spanned by unit
    // vectors, which V does not contain, and the space must grow.
    {
        wlpb::Rows kp = bt.k;
        for (std::size_t i = 0; i < bt.m.n; ++i) {
            kp[i][i] = wlxr::addm(kp[i][i],
                                  static_cast<long long>(1u + (i % 7u)), p);
        }
        auto const vp = wlpb::krylov_echelon(kp, bt.b, p);
        CHECK(vp.rank() > dimv);
        CHECK_FALSE(wlpb::spans_contained(vbasis, vp.canonical(), p));
        MESSAGE("  heterogeneous diagonal: dim V " << dimv << " -> " << vp.rank());
    }
}

// --------------------------------------------------------------------------
// S7, P7: similarity. The dimension is preserved and the space is not, so a
// certificate has to say which of the two it certifies.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: similarity preserves the dimension but not the space") {
    long long const p = pb_primes()[0];
    auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
    REQUIRE(bt.m.ok);
    auto const v0 = wlpb::krylov_echelon(bt.k, bt.b, p);

    // S = I + c e_i e_j^T with i != j, whose inverse is I - c e_i e_j^T.
    std::size_t const i0 = 0u, j0 = 7u;
    long long const cc = 12345;
    auto s = wlpb::identity_rows(bt.m.n, p);
    s[i0][j0] = cc % p;
    auto sinv = wlpb::identity_rows(bt.m.n, p);
    sinv[i0][j0] = wlxr::subm(0, cc % p, p);
    CHECK(wlpb::mat_mul(s, sinv, p) == wlpb::identity_rows(bt.m.n, p));

    auto const kp = wlpb::mat_mul(wlpb::mat_mul(s, bt.k, p), sinv, p);
    auto const bp = wlpb::apply_rows(s, bt.b, p);
    auto const vp = wlpb::krylov_echelon(kp, bp, p);
    CHECK(vp.rank() == v0.rank());                    // dimension preserved
    CHECK_FALSE(wlpb::subspace_equal(vp, v0));        // P7: space changed
}

// --------------------------------------------------------------------------
// S8, S9: the same classification on configurations not used to develop it,
// on two independent primes.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: the classification holds on unseen configurations") {
    struct Conf { std::size_t nside, si, sj; };
    std::vector<Conf> const confs = {
        {9u, 2u, 3u}, {9u, 3u, 3u}, {11u, 4u, 5u}, {11u, 2u, 7u},
    };
    for (long long const p : pb_primes()) {
        for (auto const& cf : confs) {
            auto const bt = build(cf.nside, cf.si, cf.sj, p);
            REQUIRE(bt.m.ok);
            auto const lam = wlpb::accessible_eigenvalues(cf.nside - 1u, cf.si,
                                                          cf.sj, bt.m.mu, p);
            REQUIRE_FALSE(lam.empty());
            auto const v0 = wlpb::krylov_echelon(bt.k, bt.b, p);
            auto const r0 = wlpb::krylov_echelon(bt.a, bt.xb, p);
            CHECK(v0.rank() == lam.size());
            CHECK(r0.rank() == 2u * v0.rank());

            // Affine: same space.
            auto const kp = affine(bt.k, 5, 13, p);
            CHECK(wlpb::subspace_equal(wlpb::krylov_echelon(kp, bt.b, p), v0));

            // Law A on two polynomials, one of them the non-affine square.
            for (std::vector<long long> const& qc :
                 {std::vector<long long>{0, 0, 1}, std::vector<long long>{2, 0, 0, 1}}) {
                auto const kq = wlpb::poly_matrix(bt.k, qc, p);
                CHECK(wlpb::krylov_echelon(kq, bt.b, p).rank()
                      == wlpb::distinct_poly_values(lam, qc, p));
            }

            // Heterogeneous diagonal: grows.
            wlpb::Rows kh = bt.k;
            for (std::size_t i = 0; i < bt.m.n; ++i) {
                kh[i][i] = wlxr::addm(kh[i][i],
                                      static_cast<long long>(1u + (i % 5u)), p);
            }
            CHECK(wlpb::krylov_echelon(kh, bt.b, p).rank() > v0.rank());

            MESSAGE("  n=" << bt.m.n << " src=(" << cf.si << "," << cf.sj
                    << ") p=" << p << " distinct=" << lam.size()
                    << " dim V=" << v0.rank() << " dim R=" << r0.rank());
        }
    }
}

// --------------------------------------------------------------------------
// How expensive can one polynomial perturbation be? The sine spectrum is
// additively degenerate, so the answer is not "one dimension". The pair sum
// attained by the most pairs is found in Z, and the drop it causes is then
// measured in F_p against that exact count.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002E6: the worst shifted square costs exactly the heaviest pair sum") {
    std::size_t const l = PB_NX - 1u, qcond = 2u * l;
    auto const sp = wlpb::exact_spectrum(l, PB_SI, PB_SJ);
    REQUIRE(sp.ok);
    std::pair<std::size_t, std::size_t> ma{0, 0}, mb{0, 0};
    std::size_t const heaviest = wlpb::heaviest_pair_sum(sp, qcond, ma, mb);
    REQUIRE(heaviest > 1u);

    for (long long const p : pb_primes()) {
        auto const bt = build(PB_NX, PB_SI, PB_SJ, p);
        REQUIRE(bt.m.ok);
        auto const lam = wlpb::accessible_eigenvalues(l, PB_SI, PB_SJ, bt.m.mu, p);
        long long const s2 = wlxr::addm(
            wlpb::mode_value_fp(l, ma.first, ma.second, bt.m.mu, p),
            wlpb::mode_value_fp(l, mb.first, mb.second, bt.m.mu, p), p);
        std::vector<long long> const qc = {0, wlxr::subm(0, s2, p), 1};
        std::size_t const measured =
            wlpb::krylov_echelon(wlpb::poly_matrix(bt.k, qc, p), bt.b, p).rank();
        CHECK(measured == wlpb::distinct_poly_values(lam, qc, p));
        CHECK(lam.size() - measured == heaviest);
        MESSAGE("  heaviest pair sum: modes (" << ma.first << "," << ma.second
                << ")+(" << mb.first << "," << mb.second << "), dim "
                << lam.size() << " -> " << measured << ", drop=" << heaviest);
    }
}
