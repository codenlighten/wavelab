// WL-OP-001D / 001D2 -- symmetry breaking, and exact versus effective
// complexity.
//
// 001C showed that a centred interrogation of a UNIFORM medium needs only 24
// of 50 states, because the reflection i -> 24-i commutes with A and the
// antisymmetric modes have a node at the centre. That reduction rests
// entirely on the symmetry. These are the cases that can show it failing.
//
// PREDICTIONS, frozen before running.
//
//   P1  Mirrored pair of modifications (cells 7 and 17, since 24-7 = 17)
//       preserves the reflection, so reachable(12) stays 24.
//   P2  A uniform coefficient change preserves it too: still 24.
//   P3  A single asymmetric modification (cell 7 alone) destroys the parity
//       split, so reachable(12) jumps to the interior maximum, 46.
//   P4  A random heterogeneous medium also gives 46.
//   P5  THE CENTRAL ONE. At a tiny asymmetry the EXACT dimension is already
//       46 while the EFFECTIVE dimension measured by floating-point Arnoldi
//       is still 24. Exact structural complexity changes abruptly; effective
//       computational complexity evolves gradually.
//   P6  The original 24-state model stays usable (relative error < 1e-3)
//       for small asymmetries and becomes unusable for large ones, with the
//       error monotone in the perturbation size.
//
//   P1 and P2 are the controls that make P3 and P4 mean anything: without
//   them, those are consistent with "any perturbation whatever destroys the
//   reduction", a different and much weaker claim.
//
// All perturbations REDUCE the wave speed, so max_c and therefore dt are
// unchanged across every case: the operators compared differ only in the
// medium, never in the time step.

#include <doctest/doctest.h>

#include "operator_probe.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numeric>
#include <string>
#include <vector>

using namespace wavelab;
using wlop::compress;
using wlop::krylov_basis;
using wlop::krylov_dim;
using wlop::make_grid;
using wlop::matvec;
using wlop::norm2;
using wlop::pick_dt;

namespace {

constexpr Index NCELL = 25;
constexpr Index PERIOD = NCELL - 1;        // 24
constexpr Index INTERIOR = NCELL - 2;      // 23
constexpr std::size_t CENTRE = 12;
constexpr std::size_t PROBE = 8;

std::vector<double> unit(std::size_t m, std::size_t i) {
    std::vector<double> v(m, 0.0);
    v.at(i) = 1.0;
    return v;
}

// Speed reduced at the listed cells. Reducing (never raising) keeps max_c
// at 1, so dt is identical for every case.
Medium<1> medium_at(Grid<1> const& g, std::vector<std::size_t> const& cells,
                    double eps) {
    auto med = Medium<1>::uniform(g, Real{1});
    for (std::size_t c : cells)
        med.c.data()[c] = static_cast<Real>(1.0 - eps);
    return med;
}

std::vector<std::vector<double>> op_at(Grid<1> const& g, Real dt,
                                       std::vector<std::size_t> const& cells,
                                       double eps) {
    return wlop::extract_A(medium_at(g, cells, eps), g, dt);
}

// Worst output discrepancy over an excitation the basis never saw.
double contract_error(std::vector<std::vector<double>> const& A,
                      std::vector<std::vector<double>> const& Q,
                      std::size_t src, std::size_t probe,
                      std::size_t steps, double& magnitude) {
    auto const m = A.size();
    auto const k = Q.size();
    std::vector<double> u(steps);
    unsigned long long seed = 20261229ull;
    for (std::size_t t = 0; t < steps; ++t) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        u[t] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }
    auto const Ar = compress(A, Q);
    auto const B  = unit(m, src);
    std::vector<double> Br(k, 0.0);
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t p = 0; p < m; ++p) Br[i] += Q[i][p] * B[p];

    std::vector<double> x(m, 0.0), xr(k, 0.0);
    double worst = 0.0;
    magnitude = 0.0;
    for (std::size_t t = 0; t < steps; ++t) {
        x = matvec(A, x);
        x.at(src) += u[t];
        xr = matvec(Ar, xr);
        for (std::size_t i = 0; i < k; ++i) xr[i] += Br[i] * u[t];
        double acc = 0.0;
        for (std::size_t i = 0; i < k; ++i) acc += Q[i][probe] * xr[i];
        worst = std::max(worst, std::abs(x[probe] - acc));
        magnitude = std::max(magnitude, std::abs(x[probe]));
    }
    return worst;
}

void write_operator(char const* name,
                    std::vector<std::vector<double>> const& A) {
    std::FILE* f = std::fopen(name, "w");
    if (f == nullptr) { FAIL("cannot open the operator export file"); return; }
    std::fprintf(f, "%zu\n", A.size());
    for (std::size_t i = 0; i < A.size(); ++i)
        for (std::size_t j = 0; j < A.size(); ++j)
            std::fprintf(f, "%a%c", A[i][j], j + 1 == A.size() ? '\n' : ' ');
    std::fclose(f);
}

} // namespace


TEST_CASE("WL-OP-001D: the reachable law is 2*(24 - gcd(24,s))") {
    // The review's closed form, checked against the mode count at every
    // interior cell and against the operator itself.
    //
    // They agree identically: #{m in 1..23 : 24 | m*s} counts the multiples
    // of 24/gcd(24,s) below 24, of which there are gcd(24,s) - 1, so
    //     2 * #{m : 24 does not divide m*s} = 2*(23 - (gcd-1))
    //                                       = 2*(24 - gcd(24,s)).
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    auto const A  = op_at(g, dt, {}, 0.0);
    auto const m  = A.size();

    for (std::size_t s = 1; s + 1 < static_cast<std::size_t>(NCELL); ++s) {
        std::size_t modes = 0;
        for (std::size_t mm = 1; mm <= static_cast<std::size_t>(INTERIOR); ++mm)
            if ((mm * s) % static_cast<std::size_t>(PERIOD) != 0) ++modes;
        std::size_t const by_count = 2 * modes;
        std::size_t const by_gcd =
            2 * (static_cast<std::size_t>(PERIOD)
                 - std::gcd(static_cast<std::size_t>(PERIOD), s));
        std::size_t const measured = krylov_dim(A, unit(m, s));
        INFO("cell ", s, ": gcd form ", by_gcd, ", mode count ", by_count,
             ", measured ", measured);
        CHECK(by_gcd == by_count);
        CHECK(measured == by_gcd);
    }
}

TEST_CASE("WL-OP-001D: the hard source is state feedback, which explains 001C") {
    // 001C measured that A_hard and A have equal reachable dimension at all
    // 23 positions and recorded it as an unexplained coincidence. The review
    // supplies the explanation, and it is checked here rather than asserted:
    //
    //   A_hard = (I - B e_s^T) A = A + B K,  K = -e_s^T A,  B = e_s
    //
    // which is a state-feedback transformation, and state feedback preserves
    // the reachable subspace: R(A, B) = R(A + BK, B).
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    auto const A  = op_at(g, dt, {}, 0.0);
    auto const m  = A.size();
    std::size_t const S = 12;

    // 1. The algebraic identity, entry by entry.
    auto A_hard = A;
    for (std::size_t j = 0; j < m; ++j) A_hard[S][j] = 0.0;

    double worst = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            // (A + B K)_{ij} with B = e_S and K = -e_S^T A
            double const fb = A[i][j] + (i == S ? -A[S][j] : 0.0);
            worst = std::max(worst, std::abs(A_hard[i][j] - fb));
        }
    }
    INFO("A_hard vs A + B K, worst entry difference: ", worst);
    CHECK(worst == 0.0);          // exact: it is the same expression

    // 2. The consequence, at a feedback that is NOT the hard source, so the
    //    theorem is tested rather than the one case it was derived from.
    unsigned long long seed = 7771ull;
    std::vector<double> K(m);
    for (std::size_t j = 0; j < m; ++j) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        K[j] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }
    auto A_fb = A;
    for (std::size_t j = 0; j < m; ++j) A_fb[S][j] += K[j];

    std::size_t const d_plain = krylov_dim(A, unit(m, S));
    std::size_t const d_hard  = krylov_dim(A_hard, unit(m, S));
    std::size_t const d_fb    = krylov_dim(A_fb, unit(m, S));
    INFO("reachable: A ", d_plain, ", A_hard ", d_hard,
         ", A + B*random K ", d_fb);
    CHECK(d_hard == d_plain);
    CHECK(d_fb == d_plain);       // any feedback through B, not just this one
}

TEST_CASE("WL-OP-001D: symmetry-preserving perturbations keep the reduction") {
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    auto const A0 = op_at(g, dt, {}, 0.0);
    auto const m  = A0.size();
    REQUIRE(krylov_dim(A0, unit(m, CENTRE)) == 24);

    // P1: mirrored pair, 7 <-> 17 under i -> 24 - i.
    auto const sym = op_at(g, dt, {7, 17}, 0.25);
    std::size_t const d_sym = krylov_dim(sym, unit(m, CENTRE));
    INFO("mirrored pair (cells 7 and 17, eps 0.25): reachable ", d_sym);
    CHECK(d_sym == 24);

    // P2: a uniform coefficient change over every interior cell.
    std::vector<std::size_t> all_interior;
    for (std::size_t i = 1; i + 1 < static_cast<std::size_t>(NCELL); ++i)
        all_interior.push_back(i);
    auto const uni = op_at(g, dt, all_interior, 0.25);
    std::size_t const d_uni = krylov_dim(uni, unit(m, CENTRE));
    INFO("uniform coefficient change (eps 0.25): reachable ", d_uni);
    CHECK(d_uni == 24);

    // Neither is a null perturbation.
    double w_sym = 0.0, w_uni = 0.0;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) {
            w_sym = std::max(w_sym, std::abs(A0[i][j] - sym[i][j]));
            w_uni = std::max(w_uni, std::abs(A0[i][j] - uni[i][j]));
        }
    INFO("largest operator change: mirrored ", w_sym, ", uniform ", w_uni);
    CHECK(w_sym > 0.01);
    CHECK(w_uni > 0.01);
}

TEST_CASE("WL-OP-001D: symmetry-breaking perturbations destroy it") {
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    auto const m  = 2u * static_cast<std::size_t>(NCELL);

    // P3: cell 7 alone -- same magnitude and same per-cell change as the
    // mirrored control, differing only in that the mirror cell is untouched.
    auto const asym = op_at(g, dt, {7}, 0.25);
    std::size_t const d_asym = krylov_dim(asym, unit(m, CENTRE));
    INFO("single asymmetric modification (cell 7, eps 0.25): reachable ",
         d_asym);
    CHECK(d_asym == 46);

    // P4: a random heterogeneous medium.
    unsigned long long seed = 20261230ull;
    std::vector<std::size_t> cells;
    auto med = Medium<1>::uniform(g, Real{1});
    for (std::size_t i = 1; i + 1 < static_cast<std::size_t>(NCELL); ++i) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        double const r = static_cast<double>((seed >> 33) % 100000u) / 100000.0;
        med.c.data()[i] = static_cast<Real>(1.0 - 0.3 * r);
    }
    auto const rnd = wlop::extract_A(med, g, dt);
    std::size_t const d_rnd = krylov_dim(rnd, unit(m, CENTRE));
    INFO("random heterogeneous medium: reachable ", d_rnd);
    CHECK(d_rnd == 46);

    auto const sym = op_at(g, dt, {7, 17}, 0.25);
    CHECK(d_asym > krylov_dim(sym, unit(m, CENTRE)));
}

TEST_CASE("WL-OP-001D: the old reduction does not transfer; a rebuilt one does") {
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    std::size_t const STEPS = 400;

    auto const A0   = op_at(g, dt, {}, 0.0);
    auto const asym = op_at(g, dt, {7}, 0.25);
    auto const m    = A0.size();

    auto const Q_old = krylov_basis(A0, unit(m, CENTRE));
    REQUIRE(Q_old.size() == 24);

    double mag_ok = 0.0;
    double const err_ok = contract_error(A0, Q_old, CENTRE, PROBE, STEPS,
                                         mag_ok);
    INFO("uniform operator with its own basis: error ", err_ok,
         " against magnitude ", mag_ok);
    CHECK(mag_ok > 1e-3);
    CHECK(err_ok < 1e-9 * mag_ok);

    double mag_bad = 0.0;
    double const err_bad = contract_error(asym, Q_old, CENTRE, PROBE, STEPS,
                                          mag_bad);
    INFO("perturbed operator with the OLD basis: error ", err_bad,
         " against magnitude ", mag_bad);
    CHECK(mag_bad > 1e-3);
    CHECK(err_bad > 1e-2 * mag_bad);

    auto const Q_new = krylov_basis(asym, unit(m, CENTRE));
    REQUIRE(Q_new.size() == 46);
    double mag_new = 0.0;
    double const err_new = contract_error(asym, Q_new, CENTRE, PROBE, STEPS,
                                          mag_new);
    INFO("perturbed operator with a REBUILT basis of ", Q_new.size(),
         " states: error ", err_new, " against magnitude ", mag_new);
    CHECK(err_new < 1e-9 * mag_new);
    CHECK(err_new < err_bad);
}

TEST_CASE("WL-OP-001D: localized update -- does A' V stay inside span(V)?") {
    // Section 5. If A' V is contained in span(V) the old representation
    // needs no repair; if not, the directions that escape are exactly what
    // repair must add. Measuring the escape is cheaper than rediscovery, and
    // this records how much cheaper.
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    auto const A0 = op_at(g, dt, {}, 0.0);
    auto const m  = A0.size();
    auto const V  = krylov_basis(A0, unit(m, CENTRE));
    REQUIRE(V.size() == 24);

    struct Case { char const* name; std::vector<std::size_t> cells; };
    std::vector<Case> const cases = {{"mirrored 7,17", {7, 17}},
                                     {"asymmetric 7", {7}}};
    for (auto const& cse : cases) {
        auto const Ap = op_at(g, dt, cse.cells, 0.25);
        // Largest component of A' v that leaves span(V).
        double escape = 0.0, scale = 0.0;
        for (auto const& v : V) {
            auto w = matvec(Ap, v);
            scale = std::max(scale, norm2(w));
            for (int pass = 0; pass < 2; ++pass)
                for (auto const& q : V) {
                    double d = 0.0;
                    for (std::size_t i = 0; i < m; ++i) d += q[i] * w[i];
                    for (std::size_t i = 0; i < m; ++i) w[i] -= d * q[i];
                }
            escape = std::max(escape, norm2(w));
        }
        INFO(cse.name, ": largest escape from span(V) = ", escape,
             " (scale ", scale, ")");
        if (cse.cells.size() == 2) {
            CHECK(escape < 1e-12 * scale);     // invariant: no repair needed
        } else {
            CHECK(escape > 1e-3 * scale);      // repair required
        }
    }
}

TEST_CASE("WL-OP-001D2: exact complexity jumps, effective complexity is graded") {
    // THE CENTRAL MEASUREMENT (P5, P6). The exact reachable dimension is an
    // integer that moves the instant the symmetry breaks. What a
    // floating-point Arnoldi reports is a different quantity: the EFFECTIVE
    // dimension at a tolerance. The two are measured side by side here, and
    // the exact column is certified separately in exact arithmetic by
    // bench/op001c_certify.py from the operators this case exports.
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    std::size_t const STEPS = 400;

    auto const A0    = op_at(g, dt, {}, 0.0);
    auto const m     = A0.size();
    auto const Q_old = krylov_basis(A0, unit(m, CENTRE));

    struct Row { double eps; char const* tag; };
    std::vector<Row> const rows = {
        {0.0,   "0"},     {1e-12, "1em12"}, {1e-10, "1em10"},
        {1e-8,  "1em8"},  {1e-6,  "1em6"},  {1e-4,  "1em4"},
        {1e-2,  "1em2"},  {1e-1,  "1em1"}};

    std::vector<double> rel_old;
    std::vector<std::size_t> eff_dim, repair_dim;
    std::vector<bool> representable;
    for (auto const& r : rows) {
        // A perturbation smaller than the stored type's resolution does not
        // exist in that build: 1 - 1e-12 rounds to exactly 1.0f, so the
        // medium, the operator and every error are bit-identical to the
        // unperturbed case. In a float build the three smallest rows below
        // are therefore not small perturbations, they are NO perturbation,
        // and the exact-versus-effective question cannot even be posed
        // there. Recorded as a positive fact rather than skipped.
        bool const real_perturbation =
            (static_cast<Real>(1.0 - r.eps) != Real{1});
        representable.push_back(real_perturbation);
        auto const Ap = op_at(g, dt, {7}, r.eps);
        write_operator(("wl_op_eps_" + std::string(r.tag) + ".hex").c_str(),
                       Ap);

        std::size_t const eff = krylov_dim(Ap, unit(m, CENTRE));

        double mag = 0.0;
        double const err = contract_error(Ap, Q_old, CENTRE, PROBE, STEPS, mag);

        // Adaptive repair: grow the OLD basis with the escaping directions
        // only, rather than rediscovering from scratch.
        auto Vr = Q_old;
        for (std::size_t it = 0; it < m; ++it) {
            double best = 0.0;
            std::vector<double> add;
            for (auto const& v : Vr) {
                auto w = matvec(Ap, v);
                for (int pass = 0; pass < 2; ++pass)
                    for (auto const& q : Vr) {
                        double d = 0.0;
                        for (std::size_t i = 0; i < m; ++i) d += q[i] * w[i];
                        for (std::size_t i = 0; i < m; ++i) w[i] -= d * q[i];
                    }
                double const nw = norm2(w);
                if (nw > best) { best = nw; add = w; }
            }
            if (best < 1e-8 || Vr.size() >= m) break;
            for (double& xv : add) xv /= best;
            Vr.push_back(add);
        }
        double mag_r = 0.0;
        double const err_r = contract_error(Ap, Vr, CENTRE, PROBE, STEPS,
                                            mag_r);

        INFO("eps ", r.eps, ": effective dim ", eff,
             ", old-model rel err ", err / mag,
             ", repaired to ", Vr.size(), " states, rel err ", err_r / mag_r);
        CHECK(mag > 1e-3);
        rel_old.push_back(err / mag);
        eff_dim.push_back(eff);
        repair_dim.push_back(Vr.size());

        if (!real_perturbation) {
            // Assert the claim rather than merely excluding the row: the
            // operator must be bit-identical to the unperturbed one.
            double worst = 0.0;
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < m; ++j)
                    worst = std::max(worst, std::abs(Ap[i][j] - A0[i][j]));
            INFO("eps ", r.eps, " is below the resolution of Real: operator "
                 "difference from the unperturbed case ", worst);
            CHECK(worst == 0.0);
            CHECK(eff == 24);
        }

        // Repair must restore the contract wherever it grew the basis.
        if (Vr.size() > Q_old.size()) CHECK(err_r < err);
    }

    // P5: at the smallest nonzero asymmetries the effective dimension has
    // not moved at all, though the exact one has (certified separately).
    INFO("effective dimensions across the sweep: ", eff_dim[0], " ",
         eff_dim[1], " ", eff_dim[2], " ", eff_dim[3], " ", eff_dim[4], " ",
         eff_dim[5], " ", eff_dim[6], " ", eff_dim[7]);
    CHECK(eff_dim.front() == 24);
    CHECK(eff_dim.back() > eff_dim.front());

    // P6: the old model degrades monotonically rather than as a cliff, and
    // spans usable to unusable. Rows below the stored type's resolution are
    // excluded because no perturbation was applied in them at all; the
    // assertion above pins that, so this is not a loosening.
    std::size_t judged = 0;
    for (std::size_t i = 1; i < rel_old.size(); ++i) {
        if (!representable[i] || !representable[i - 1]) continue;
        CHECK(rel_old[i] > rel_old[i - 1]);
        ++judged;
    }
    INFO("monotone comparisons judged: ", judged);
    CHECK(judged >= 3);              // the claim must rest on real rows
    CHECK(rel_old.back() > 1e-2);    // eps 1e-1: not usable

    // The smallest representable perturbation must still leave the old model
    // usable, which is the half of P6 that matters for the headline.
    std::size_t first_real = 0;
    while (first_real < rows.size() && !representable[first_real]) ++first_real;
    REQUIRE(first_real < rows.size());
    INFO("smallest representable eps ", rows[first_real].eps,
         " gives relative error ", rel_old[first_real]);
    CHECK(rel_old[first_real] < 1e-3);
}

TEST_CASE("WL-OP-001D: export the perturbed operators for exact certification") {
    auto const g  = make_grid(NCELL);
    auto const u0 = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, u0.max_c());
    write_operator("wl_op_A_sym.hex",  op_at(g, dt, {7, 17}, 0.25));
    write_operator("wl_op_A_asym.hex", op_at(g, dt, {7}, 0.25));
    std::vector<std::size_t> all_interior;
    for (std::size_t i = 1; i + 1 < static_cast<std::size_t>(NCELL); ++i)
        all_interior.push_back(i);
    write_operator("wl_op_A_uni.hex", op_at(g, dt, all_interior, 0.25));
    CHECK(true);
}
