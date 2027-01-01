// WL-OP-002E4B -- Berlekamp-Massey discovery against dense Krylov elimination.
//
// The frozen protocol is bench/WL_OP_002E4B_PROTOCOL.md. What is tested here:
//
//   W1  Berlekamp-Massey returns the minimal recurrence of sequences whose
//       minimal polynomial is known, including one where a single projection
//       can only ever see a proper divisor -- which is why the lcm exists.
//   W2  For every damping configuration and prime, the Wiedemann degree and
//       the dense-elimination degree agree, and the coefficient vectors are
//       IDENTICAL. p_b is unique, so this is required, not hoped for.
//   W3  How many projections were needed (prediction: one, everywhere).
//   W8  Work actually done, counted in modular multiplications, both routes.
//
// A negative control is included: perturbing any single coefficient of a
// discovered certificate must break the annihilation.
#include <cstddef>
#include <string>
#include <vector>

#include <doctest/doctest.h>

#include "exact_reach.hpp"
#include "wiedemann.hpp"

namespace {

constexpr std::size_t NX = 13, NY = 13;
constexpr std::size_t IDIM = 121;
constexpr std::size_t SRC_I = 4, SRC_J = 3;
constexpr long long MU_NUM = 2, MU_DEN = 25;
constexpr long long D_NUM = 1, D_DEN = 10;

std::vector<long long> wd_primes() { return {2147483647, 2000000011}; }

std::size_t cell(std::size_t i, std::size_t j) { return (i - 1u) * 11u + (j - 1u); }

struct Conf {
    char const* name;
    std::vector<std::size_t> cells;
    std::size_t expect;      // the 002E4-certified degree
};

std::vector<Conf> wd_confs() {
    std::vector<std::size_t> strip, ring, sparse;
    for (std::size_t j = 1; j <= 11u; ++j) strip.push_back(cell(6, j));
    for (std::size_t i = 1; i <= 11u; ++i)
        for (std::size_t j = 1; j <= 11u; ++j)
            if (i == 1u || i == 11u || j == 1u || j == 11u)
                ring.push_back(cell(i, j));
    for (std::size_t t = 0; t < 8u; ++t)
        sparse.push_back(cell(1u + (3u * t + 1u) % 11u, 1u + (7u * t + 2u) % 11u));
    // the sparse pattern repeats cells; duplicates are harmless (same damping)
    return {
        {"undamped", {}, 102},
        {"one damped cell", {cell(6, 6)}, 128},
        {"two separated", {cell(3, 3), cell(9, 9)}, 168},
        {"cluster of 5",
         {cell(6, 6), cell(5, 6), cell(7, 6), cell(6, 5), cell(6, 7)}, 146},
        {"sparse of 8", sparse, 234},
        {"strip of 11", strip, 178},
        {"boundary ring", ring, 182},
    };
}

wlxr::Model model_for(std::vector<std::size_t> const& cells, long long p) {
    std::vector<long long> d(IDIM, 0);
    for (std::size_t c : cells) d[c] = D_NUM;
    return wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, d, D_DEN);
}

// s_{j+deg} = -sum_k L[k] s_{j+k}, from an arbitrary but fixed start.
std::vector<long long> seq_from(wlwd::Poly const& L, long long p,
                                std::size_t len) {
    std::size_t const deg = wlpf::poly_degree(L);
    std::vector<long long> s;
    s.reserve(len);
    for (std::size_t i = 0; i < deg; ++i)
        s.push_back(wlxr::powm(7, static_cast<long long>(i) + 1, p));
    while (s.size() < len) {
        long long nxt = 0;
        for (std::size_t k = 0; k < deg; ++k)
            nxt = wlxr::subm(nxt,
                             wlxr::mulm(L[k], s[s.size() - deg + k], p), p);
        s.push_back(nxt);
    }
    return s;
}

}  // namespace

TEST_CASE("WL-OP-002E4B: Berlekamp-Massey recovers known minimal recurrences") {
    long long const p = 2147483647;
    std::vector<wlwd::Poly> cases = {
        {3, 1},
        {5, 2, 1},
        {1, 0, 0, 1},
        {p - 1, 4, 7, 2, 1},
        {2, 3, 5, 7, 11, 13, 1},
        {1, 1, 1, 1, 1, 1, 1, 1, 1},
    };
    std::size_t recovered = 0;
    for (auto const& L : cases) {
        auto const got = wlwd::berlekamp_massey(
                seq_from(L, p, 4u * L.size() + 8u), p);
        bool const same = (got == wlpf::poly_trim(L, p));
        if (same) ++recovered;
        MESSAGE("  degree " << wlpf::poly_degree(L) << ": "
                            << std::string(same ? "recovered"
                                                : "MISMATCH"));
        CHECK(same);
    }
    CHECK(recovered == cases.size());

    // A projection sees only a divisor of p_b. Two of them, combined by lcm,
    // rebuild the product -- this is the mechanism the full method relies on.
    wlwd::Poly const a = {3, 1};
    wlwd::Poly const b = {5, 2, 1};
    wlwd::Poly const prod = wlpf::poly_mul(a, b, p);
    auto const got_a = wlwd::berlekamp_massey(seq_from(a, p, 40), p);
    auto const got_b = wlwd::berlekamp_massey(seq_from(b, p, 40), p);
    CHECK(got_a == a);
    CHECK(got_a != prod);                       // a proper divisor, observed
    CHECK(wlwd::poly_lcm(got_a, got_b, p) == prod);

    // The zero sequence has no nonzero recurrence; the discovery routine must
    // not accept degree 0 as an answer.
    CHECK(wlpf::poly_degree(wlwd::berlekamp_massey(
                  std::vector<long long>(16, 0), p)) == 0u);
}

TEST_CASE("WL-OP-002E4B: the projected sequence gives exactly the dense answer") {
    for (auto const& cf : wd_confs()) {
        for (long long const p : wd_primes()) {
            auto const m = model_for(cf.cells, p);
            REQUIRE(m.ok);

            std::size_t const mul_a = wlxr::g_mulmod;
            auto const dense = wlxr::krylov_dependence(m, cell(SRC_I, SRC_J));
            std::size_t const mul_dense = wlxr::g_mulmod - mul_a;
            REQUIRE(dense.ok);

            auto const wd = wlwd::wiedemann_dependence(m, cell(SRC_I, SRC_J));
            REQUIRE(wd.ok);

            // W2: the degrees agree and the coefficients are identical.
            CHECK(wd.degree == dense.degree);
            CHECK(wd.coeffs == dense.coeffs);
            // and both reproduce the degree 002E4 certified over Z.
            CHECK(wd.degree == cf.expect);
            // W3
            CHECK(wd.projections == 1u);

            MESSAGE("  " << std::string(cf.name) << " p=" << p << ": degree " << wd.degree
                         << " (dense " << dense.degree << ", expect "
                         << cf.expect << "), " << wd.projections
                         << " projection(s), " << wd.steps << " matvecs, "
                         << "mulmod " << wd.mulmod << " vs dense " << mul_dense
                         << " = " << (wd.mulmod ? mul_dense / wd.mulmod : 0)
                         << "x");
        }
    }
}

TEST_CASE("WL-OP-002E4B: a perturbed certificate does not annihilate") {
    long long const p = 2147483647;
    auto const m = model_for({cell(6, 6)}, p);
    REQUIRE(m.ok);
    auto const wd = wlwd::wiedemann_dependence(m, cell(SRC_I, SRC_J));
    REQUIRE(wd.ok);

    // The discovered certificate annihilates b.
    auto const good = wlxr::annihilator_residual(m, cell(SRC_I, SRC_J),
                                                 wd.coeffs);
    bool good_zero = true;
    for (std::size_t i = 0; i < good.size(); ++i)
        if (good[i]) good_zero = false;
    CHECK(good_zero);

    // Every single-coefficient perturbation must break it.
    std::size_t broke = 0, trials = 0;
    std::vector<std::size_t> const where = {0u, wd.degree / 2u, wd.degree - 1u};
    for (std::size_t j : where) {
        for (long long delta : {1LL, -1LL, 12345LL}) {
            auto bad = wd.coeffs;
            bad[j] = wlxr::addm(bad[j], ((delta % p) + p) % p, p);
            ++trials;
            auto const r = wlxr::annihilator_residual(m, cell(SRC_I, SRC_J),
                                                      bad);
            bool nonzero = false;
            for (std::size_t i = 0; i < r.size(); ++i)
                if (r[i]) nonzero = true;
            if (nonzero) ++broke;
        }
    }
    MESSAGE("  perturbed certificates rejected " << broke << "/" << trials);
    CHECK(broke == trials);
}
