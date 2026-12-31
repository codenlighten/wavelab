// WL-OP-002E5 -- why the joint-closure bound dim R <= 2 dim V is sometimes
// strict, and whether the two deficits of 60 measured in 002E2 share a
// mechanism.
//
// Everything here is exact over F_p, on at least two primes, using the same
// routines the unit test certifies (tests/unit/exact_reach.hpp), so the bench
// and the test cannot drift apart. Modular ranks are lower bounds on rational
// ranks; agreement across primes is evidence, not certification. The headline
// figures get annihilating-polynomial certificates from 002E4 separately.
//
// The hypotheses G1-G6 were frozen in bench/WL_OP_002E5_PROTOCOL.md before
// this program was run.

#include "unit/exact_reach.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {

constexpr std::size_t NX = 13, NY = 13;
constexpr std::size_t IDIM = 121, DIM = 242;
constexpr std::size_t SRC_I = 4, SRC_J = 3;
constexpr long long MU_NUM = 2, MU_DEN = 25;

std::vector<long long> primes() {
    return {2147483647LL, 2000000011LL, 1000000007LL};
}

std::size_t icell(std::size_t i, std::size_t j) {
    return (i - 1u) * 11u + (j - 1u);
}

std::vector<long long> unit_at(std::size_t n, std::size_t k) {
    std::vector<long long> v(n, 0);
    v[k] = 1;
    return v;
}

// Uniform damping numerator on the listed cells; denominator supplied by the
// caller, so d = num/den.
std::vector<long long> damp_on(std::vector<std::size_t> const& cells,
                               long long num = 1) {
    std::vector<long long> d(IDIM, 0);
    for (auto const c : cells) d[c] = num;
    return d;
}

struct Pattern {
    std::string name;
    std::vector<std::size_t> cells;
};

// Is the damped set invariant under all eight symmetries of the 11x11
// interior? (G4.)
bool dihedral(std::vector<std::size_t> const& cells) {
    std::set<std::size_t> s(cells.begin(), cells.end());
    for (auto const c : cells) {
        std::size_t const i = c / 11u + 1u, j = c % 11u + 1u;
        std::size_t const ri = 12u - i, rj = 12u - j;
        std::size_t const img[7] = {
            icell(ri, j), icell(i, rj), icell(ri, rj),
            icell(j, i), icell(rj, i), icell(j, ri), icell(rj, ri)};
        for (auto const q : img)
            if (!s.count(q)) return false;
    }
    return true;
}

std::vector<Pattern> sweep_patterns() {
    std::vector<Pattern> v;

    // Single cells, spread over the interior.
    std::size_t const singles[][2] = {{1, 1}, {1, 6}, {3, 9}, {4, 3},
                                      {6, 1}, {6, 6}, {8, 4}, {11, 11}};
    for (auto const& s : singles)
        v.push_back({"single (" + std::to_string(s[0]) + "," +
                     std::to_string(s[1]) + ")", {icell(s[0], s[1])}});

    // Pairs, including symmetric and asymmetric placements.
    std::size_t const pairs[][4] = {{3, 3, 9, 9}, {1, 1, 11, 11},
                                    {6, 1, 6, 11}, {2, 5, 7, 8},
                                    {6, 5, 6, 7}, {5, 6, 7, 6}};
    for (auto const& q : pairs)
        v.push_back({"pair (" + std::to_string(q[0]) + "," +
                     std::to_string(q[1]) + ")+(" + std::to_string(q[2]) +
                     "," + std::to_string(q[3]) + ")",
                     {icell(q[0], q[1]), icell(q[2], q[3])}});

    // Plus-shaped clusters of 5 at several centres: E3 is the centred one.
    std::size_t const centres[][2] = {{6, 6}, {4, 4}, {3, 8}, {5, 7}, {8, 8}};
    for (auto const& c : centres) {
        std::size_t const i = c[0], j = c[1];
        v.push_back({"plus5 at (" + std::to_string(i) + "," +
                     std::to_string(j) + ")",
                     {icell(i, j), icell(i - 1u, j), icell(i + 1u, j),
                      icell(i, j - 1u), icell(i, j + 1u)}});
    }

    // Solid 3x3 blocks.
    for (auto const& c : centres) {
        std::size_t const i = c[0], j = c[1];
        std::vector<std::size_t> cells;
        for (std::size_t a = i - 1u; a <= i + 1u; ++a)
            for (std::size_t b = j - 1u; b <= j + 1u; ++b)
                cells.push_back(icell(a, b));
        v.push_back({"block3x3 at (" + std::to_string(i) + "," +
                     std::to_string(j) + ")", cells});
    }

    // Full rows and columns.
    for (std::size_t r : {1u, 2u, 4u, 6u, 9u}) {
        std::vector<std::size_t> row, col;
        for (std::size_t j = 1; j <= 11u; ++j) {
            row.push_back(icell(r, j));
            col.push_back(icell(j, r));
        }
        v.push_back({"row " + std::to_string(r), row});
        v.push_back({"col " + std::to_string(r), col});
    }

    // Diagonals.
    {
        std::vector<std::size_t> dia, anti;
        for (std::size_t i = 1; i <= 11u; ++i) {
            dia.push_back(icell(i, i));
            anti.push_back(icell(i, 12u - i));
        }
        v.push_back({"main diagonal", dia});
        v.push_back({"anti diagonal", anti});
        std::vector<std::size_t> both = dia;
        both.insert(both.end(), anti.begin(), anti.end());
        std::sort(both.begin(), both.end());
        both.erase(std::unique(both.begin(), both.end()), both.end());
        v.push_back({"both diagonals", both});
    }

    // Rings: the full boundary ring (E6), the inner ring, and the corners.
    for (std::size_t t : {1u, 2u, 3u}) {
        std::vector<std::size_t> ring;
        for (std::size_t i = t; i <= 12u - t; ++i)
            for (std::size_t j = t; j <= 12u - t; ++j)
                if (i == t || i == 12u - t || j == t || j == 12u - t)
                    ring.push_back(icell(i, j));
        v.push_back({"ring inset " + std::to_string(t - 1u), ring});
    }
    v.push_back({"four corners", {icell(1, 1), icell(1, 11), icell(11, 1),
                                  icell(11, 11)}});

    // The whole interior, and the whole interior minus the source cell.
    {
        std::vector<std::size_t> all, all_but_src;
        for (std::size_t c = 0; c < IDIM; ++c) {
            all.push_back(c);
            if (c != icell(SRC_I, SRC_J)) all_but_src.push_back(c);
        }
        v.push_back({"entire interior", all});
        v.push_back({"interior minus source", all_but_src});
    }

    // More dihedrally symmetric shapes. The first sweep had too few of these
    // and reported every deficit as 60; these are what showed that wrong.
    {
        std::vector<std::size_t> x{icell(6, 6)};
        for (std::size_t t = 1; t <= 2u; ++t) {
            x.push_back(icell(6 - t, 6 - t));
            x.push_back(icell(6 - t, 6 + t));
            x.push_back(icell(6 + t, 6 - t));
            x.push_back(icell(6 + t, 6 + t));
        }
        std::sort(x.begin(), x.end());
        v.push_back({"centred X of 9", x});
    }
    for (std::size_t t : {2u, 3u, 4u, 5u}) {
        std::vector<std::size_t> sq{icell(6 - t, 6 - t), icell(6 - t, 6 + t),
                                    icell(6 + t, 6 - t), icell(6 + t, 6 + t)};
        std::sort(sq.begin(), sq.end());
        v.push_back({"square of 4 at radius " + std::to_string(t), sq});
    }
    for (std::size_t t : {2u, 3u, 4u, 5u}) {
        std::vector<std::size_t> cr{icell(6 - t, 6), icell(6 + t, 6),
                                    icell(6, 6 - t), icell(6, 6 + t)};
        std::sort(cr.begin(), cr.end());
        v.push_back({"cross of 4 at radius " + std::to_string(t), cr});
    }
    {
        // Two concentric rings together.
        std::vector<std::size_t> two;
        for (std::size_t t : {1u, 3u})
            for (std::size_t i = t; i <= 12u - t; ++i)
                for (std::size_t j = t; j <= 12u - t; ++j)
                    if (i == t || i == 12u - t || j == t || j == 12u - t)
                        two.push_back(icell(i, j));
        std::sort(two.begin(), two.end());
        two.erase(std::unique(two.begin(), two.end()), two.end());
        v.push_back({"two concentric rings", two});
    }

    // Deterministic pseudo-random sparse sets, several sizes and seeds.
    for (std::size_t k : {3u, 8u, 15u, 30u}) {
        for (std::size_t seed = 1; seed <= 3u; ++seed) {
            std::uint64_t st = 88172645463325252ULL * seed + k;
            std::set<std::size_t> cells;
            while (cells.size() < k) {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                cells.insert(static_cast<std::size_t>(st % IDIM));
            }
            v.push_back({"random k=" + std::to_string(k) + " seed " +
                         std::to_string(seed),
                         std::vector<std::size_t>(cells.begin(),
                                                  cells.end())});
        }
    }
    return v;
}

struct Figures {
    std::size_t v = 0, r = 0;
    bool agreed = false;
};

// dim V and dim R, computed on every prime and only reported if they agree.
Figures measure(std::vector<long long> const& dnum, long long dden) {
    Figures f;
    std::vector<std::size_t> vs, rs;
    for (auto const p : primes()) {
        auto const m = wlxr::make_model(NX, NY, p, MU_NUM, MU_DEN, dnum, dden);
        if (!m.ok) return f;
        vs.push_back(wlxr::joint_closure_dim(
            m, unit_at(IDIM, icell(SRC_I, SRC_J))).dim);
        rs.push_back(wlxr::krylov_dim_exact(
            m, unit_at(DIM, icell(SRC_I, SRC_J))).dim);
    }
    f.agreed = true;
    for (std::size_t i = 1; i < vs.size(); ++i)
        if (vs[i] != vs[0] || rs[i] != rs[0]) f.agreed = false;
    f.v = vs[0];
    f.r = rs[0];
    return f;
}

} // namespace

int main() {
    std::cout << "WL-OP-002E5 -- the strict-gap sweep\n"
              << "13x13 grid, 242 ambient, source (" << SRC_I << ","
              << SRC_J << "), mu = 2/25, damping 1/10 unless stated.\n"
              << "Every figure computed on " << primes().size()
              << " primes and reported only if they agree.\n\n";

    // ---------------- G1: the distribution of deficits ------------------
    std::cout << "## G1 -- the deficit over " << sweep_patterns().size()
              << " damping patterns\n\n"
              << "| pattern | k | dihedral | dim V | dim R | 2 dim V | "
                 "deficit |\n|---|---|---|---|---|---|---|\n";
    std::map<std::size_t, std::size_t> hist;
    std::size_t disagree = 0, odd_r = 0, odd_gap = 0;
    for (auto const& pat : sweep_patterns()) {
        auto const f = measure(damp_on(pat.cells), 10);
        if (!f.agreed) {
            ++disagree;
            std::cout << "| " << pat.name << " | " << pat.cells.size()
                      << " | - | PRIMES DISAGREE |\n";
            continue;
        }
        std::size_t const gap = 2u * f.v - f.r;
        ++hist[gap];
        if (f.r % 2u) ++odd_r;
        if (gap % 2u) ++odd_gap;
        std::cout << "| " << pat.name << " | " << pat.cells.size() << " | "
                  << (dihedral(pat.cells) ? "yes" : "no") << " | " << f.v
                  << " | " << f.r << " | " << 2u * f.v << " | "
                  << (gap ? "**" + std::to_string(gap) + "**" : "0")
                  << " |\n";
    }
    std::cout << "\nprimes disagreed: " << disagree
              << ";  odd dim R: " << odd_r
              << ";  odd deficit: " << odd_gap << "\n\n"
              << "deficit histogram:";
    for (auto const& kv : hist)
        std::cout << "  " << kv.first << " x" << kv.second;
    std::cout << "\ndistinct nonzero deficits: "
              << (hist.size() - (hist.count(0) ? 1u : 0u)) << "\n\n";

    // ------------- G2: does the deficit depend on d? --------------------
    std::vector<Pattern> const probes = {
        {"E3 cluster of 5", {icell(6, 6), icell(5, 6), icell(7, 6),
                             icell(6, 5), icell(6, 7)}},
        {"E6 boundary ring", [] {
             std::vector<std::size_t> r;
             for (std::size_t i = 1; i <= 11u; ++i)
                 for (std::size_t j = 1; j <= 11u; ++j)
                     if (i == 1u || i == 11u || j == 1u || j == 11u)
                         r.push_back(icell(i, j));
             return r;
         }()}};

    std::cout << "## G2 -- the same patterns at other damping values\n\n"
              << "| pattern | d | dim V | dim R | 2 dim V | deficit |\n"
                 "|---|---|---|---|---|---|\n";
    long long const dnums[] = {1, 1, 2, 3, 1};
    long long const ddens[] = {10, 3, 5, 10, 7};
    for (auto const& pat : probes) {
        for (std::size_t t = 0; t < 5u; ++t) {
            auto const f = measure(damp_on(pat.cells, dnums[t]), ddens[t]);
            std::cout << "| " << pat.name << " | " << dnums[t] << "/"
                      << ddens[t] << " | ";
            if (!f.agreed) { std::cout << "PRIMES DISAGREE |\n"; continue; }
            std::cout << f.v << " | " << f.r << " | " << 2u * f.v << " | "
                      << 2u * f.v - f.r << " |\n";
        }
    }

    // --------- G3: distinct per-cell damping values ---------------------
    std::cout << "\n## G3 -- distinct damping values per cell\n\n"
              << "| pattern | values | dim V | dim R | 2 dim V | deficit |\n"
                 "|---|---|---|---|---|---|\n";
    for (auto const& pat : probes) {
        for (int mode = 0; mode < 2; ++mode) {
            std::vector<long long> d(IDIM, 0);
            long long t = 1;
            for (auto const c : pat.cells) {
                if (mode == 0) {
                    d[c] = t;
                } else {
                    d[c] = (t * t * 7 + 13) % 97 + 1;
                }
                ++t;
            }
            auto const f = measure(d, 100);
            std::cout << "| " << pat.name << " | "
                      << (mode == 0 ? "1,2,3,.../100" : "pseudo-random/100")
                      << " | ";
            if (!f.agreed) { std::cout << "PRIMES DISAGREE |\n"; continue; }
            std::cout << f.v << " | " << f.r << " | " << 2u * f.v << " | "
                      << 2u * f.v - f.r << " |\n";
        }
    }

    // --------- G6: how the two sequences grow ---------------------------
    std::cout << "\n## G6 -- growth of the closure by word length against "
                 "the Krylov sequence by step\n\n";
    for (auto const& pat : probes) {
        auto const m = wlxr::make_model(NX, NY, primes()[0], MU_NUM, MU_DEN,
                                        damp_on(pat.cells), 10);
        auto const prof = wlxr::joint_closure_profile(
            m, unit_at(IDIM, icell(SRC_I, SRC_J)), 60);
        auto const kry = wlxr::krylov_profile(
            m, unit_at(DIM, icell(SRC_I, SRC_J)));
        std::cout << pat.name << ": closure saturates at word length ";
        std::size_t sat = 0;
        for (std::size_t i = 1; i < prof.size(); ++i)
            if (prof[i] != prof[i - 1]) sat = i;
        std::cout << sat << " with dim " << prof.back()
                  << "; Krylov saturates at step " << kry.size() - 1u
                  << " with dim " << kry.back() << "\n  closure by length:";
        for (std::size_t i = 0; i <= sat && i < prof.size(); ++i)
            std::cout << " " << prof[i];
        std::cout << "\n";
    }
    return 0;
}
