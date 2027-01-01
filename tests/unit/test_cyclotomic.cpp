// ==========================================================================
// WL-OP-002C2 -- exact cyclotomic spectral compression and cancellation.
//
// 002C merged degenerate modes by two integer identities and measured that the
// rule is SOUND BUT INCOMPLETE: at coprime geometries a bit-exact
// floating-point comparison found degeneracies the identities could not
// prove, while at other geometries the identities found one the bit test
// missed. Neither rule dominated, and neither was a certificate.
//
// This experiment replaces both with a decision procedure. With
// zeta = exp(i*pi/L) a primitive 2L-th root of unity,
// lambda/mu = zeta^m + zeta^-m + zeta^n + zeta^-n - 4, so equality of two
// eigenvalues is exactly divisibility of the difference of two integer
// polynomials by Phi_{2L}. Integer arithmetic, no threshold, and a proof
// rather than evidence.
//
// A second mechanism is tested here too. Even after grouping modes that share
// an eigenvalue, the CLASS may contribute nothing: its combined observable
// gain sum(c^T phi)(phi^T b) can vanish exactly while individual members have
// large gains. Because a product of four sines carries the positive constant
// (2i)^-4, vanishing is decided by an integer polynomial as well.
//
// PROVENANCE, stated plainly. Before writing any of this C++ I checked the
// mathematics with an independent exact-integer prototype in Python, to
// confirm the approach was sound before investing in it. Predictions below
// marked [REPRODUCTION] were obtained there first, so passing them shows the
// C++ agrees with an independent implementation -- not that the result was
// predicted blind. Predictions marked [BLIND] were written here, before this
// file was compiled, and were not computed anywhere beforehand. The
// distinction is the whole point of freezing predictions, so it is recorded
// rather than blurred.
//
// ==========================================================================
// PREDICTIONS -- frozen before this file was compiled.
//
// -- the machinery --
//
// E1  [BLIND] Phi_n is monic with integer coefficients and degree phi(n),
//     checked against an independent totient count for n in
//     {8, 12, 16, 24, 36, 48, 60}; Phi_24 = x^8 - x^4 + 1 exactly.
//
// E2  [REPRODUCTION] At L = 12 the modes (1,6) and (3,5) reduce to the same
//     remainder modulo Phi_24, and their double-precision eigenvalues differ
//     in the last bit -- so this degeneracy is exact mathematically and
//     invisible to a bit-exact test. (Prototype: both reduce to
//     -x^7 + x^3 + x - 4; numerically -2.068148347421864 against
//     -2.0681483474218636.)
//
// E3  [REPRODUCTION] Distinct eigenvalues among all (L-1)^2 spatial modes of
//     a square grid: 25, 55, 133, 247, 383 at interiors 7, 11, 17, 23, 29.
//
// E4  [BLIND] The exact rule REFINES the 002C rule: every swap pair and every
//     complement pair lands in one exact class, so the exact count never
//     exceeds the swap+complement count, on all five grids.
//
// E5  [BLIND] The grouping can fail. Adding 1 to a single coefficient of one
//     mode's eigenvalue polynomial moves it out of its class and raises the
//     distinct count by exactly 1.
//
// -- cancellation --
//
// E6  [REPRODUCTION] On a 3x3 interior with source (1,1) and probe (1,2), the
//     class {(1,3), (2,2), (3,1)} shares one eigenvalue, the gains of (1,3)
//     and (3,1) are individually nonzero, and the combined gain is exactly
//     the zero polynomial. Numerically the sum is about 1.1e-16, which no
//     threshold can separate from rounding noise.
//
// E7  [BLIND] At the 002 geometry (13x13, source (4,3), probe (6,4)) exact
//     cancellation fires on zero classes: accessibility filtering has already
//     removed the modes with vanishing individual gains, and I do not expect a
//     surviving class to cancel.
//
// -- the method comparison, 13x13, source (4,3), probe (6,4) --
//
// E8  [BLIND] Sections under the six rules:
//       C0 none                 24
//       C1 tolerance 1e-12      17
//       C2 bit-identical        17
//       C3 swap + complement    17
//       C4 cyclotomic           17
//       C5 cyclotomic + cancel  17
//     At THIS geometry the exact method buys no extra compression. What it
//     buys is a certificate where 002C had only agreement. That is the
//     honest expected outcome and it is worth stating before measuring.
//
// E9  [BLIND] Conductor Q = 24 and deg Phi_24 = 8. C4's integer setup stays
//     under 20,000 MACs -- four orders below the 330,809,160 a dense Jacobi
//     eigensolve costs on the same 121-cell interior.
//
// E10 [BLIND] Every merging rule stays accurate: relative error below 1e-9
//     against the probed stencil at T = 400, in double.
//
// -- the coprime geometry where 002C measured the rules disagreeing --
//     (13x13, source (1,2), probe (3,5), 90 accessible modes; 002C measured
//      bit-exact 55, swap+complement 59, tolerance 53)
//
// E11 [BLIND] The exact method beats the integer identities and matches or
//     beats the bit test: exact <= 55, and strictly less than 59. This is the
//     case where certification and compression coincide.
//
// E12 [BLIND] Tolerance's 53 is not reproduced exactly: exact > 53, so at
//     least two of the tolerance rule's merges are not provable at 1e-12.
//
// -- other lattices --
//
// E13 [BLIND] Rectangular 13x9 (Lx = 12, Ly = 8) needs the common conductor
//     Q = lcm(24, 16) = 48 with deg Phi_48 = 16, and the merge stays sound:
//     the merged realization reproduces the probed stencil to below 1e-9.
//
// E14 [BLIND] On the 3D 7x7x7 interior the exact count is at most the
//     bit-exact count 002C measured there (10), with conductor 12 and
//     deg Phi_12 = 4.
//
// Not attempted: prime versus highly composite period sweeps beyond the sizes
// here, anisotropic grids with irrational ratios (the method needs rational
// ones), damping, heterogeneous media, and wall-clock or memory measurement.
// ==========================================================================

#include <doctest/doctest.h>

#include "cyclotomic.hpp"
#include "op_cost.hpp"
#include "tensor_closure.hpp"
#include "transfer_compression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

using namespace wavelab;

namespace {

constexpr std::size_t HORIZON = 400;
constexpr bool SINGLE = sizeof(Real) == 4u;
constexpr double TOL = SINGLE ? 1e-4 : 1e-9;

std::size_t totient(std::size_t n) {
    std::size_t r = 0;
    for (std::size_t k = 1; k <= n; ++k)
        if (wlcy::gcd_sz(k, n) == 1u) ++r;
    return r;
}

// Distinct eigenvalue classes among every spatial mode of a square grid.
std::size_t exact_classes_square(std::size_t L) {
    std::size_t const Q = 2u * L;
    auto const phi = wlcy::cyclotomic(Q);
    std::map<wlcy::Poly, std::size_t> seen;
    for (std::size_t m = 1; m < L; ++m)
        for (std::size_t n = 1; n < L; ++n) {
            std::vector<std::pair<std::size_t, std::size_t>> ax;
            ax.push_back({m, Q});
            ax.push_back({n, Q});
            ++seen[wlcy::rem_monic(wlcy::eigen_poly(Q, ax), phi)];
        }
    return seen.size();
}

// The 002C rule, counted the same way: swap and complement only.
std::size_t arith_classes_square(std::size_t L) {
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> seen;
    bool any_complement = false;
    for (std::size_t m = 1; m < L; ++m)
        for (std::size_t n = 1; n < L; ++n) {
            if (m + n == L) { any_complement = true; continue; }
            ++seen[{std::min(m, n), std::max(m, n)}];
        }
    return seen.size() + (any_complement ? 1u : 0u);
}

struct Case2 {
    wltc::Blocks2 blk;
    wlcost::Sparse interior;
    double mux = 0.0, muy = 0.0;
    bool ok = false;
};

Case2 build2(Index nx, Index ny, double hx = 1.0, double hy = 1.0) {
    Case2 c;
    auto const g = wltc::make_grid2(nx, ny, hx, hy);
    auto const med = Medium<2>::uniform(g, Real{1}, Real{0});
    Real const dt = static_cast<Real>(0.4) * cfl_dt_max<2>(g, med.max_c());
    if (!damped_cfl_satisfied<2>(g, med.max_c(), med.max_alpha(), dt)) return c;
    auto const A = wltc::extract_A2(med, g, dt);
    c.blk = wltc::interior_blocks(A, static_cast<std::size_t>(nx),
                                  static_cast<std::size_t>(ny));
    c.interior = wlcost::to_sparse(wltc::stacked_interior(c.blk));
    double const d = static_cast<double>(dt);
    c.mux = d * d / (hx * hx);
    c.muy = d * d / (hy * hy);
    c.ok = true;
    return c;
}

std::vector<double> reference(wlcost::Sparse const& S, std::size_t src,
                              std::size_t probe,
                              std::vector<double> const& u) {
    std::vector<double> x(S.dim, 0.0), obs(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        x[src] += u[t];
        obs[t] = x[probe];
    }
    return obs;
}

double relative(std::vector<double> const& a, std::vector<double> const& b) {
    double const den = wlcost::worst_abs(b);
    if (!(den > 0.0)) return wlcost::worst_abs(a);
    return wlcost::worst_diff(a, b) / den;
}

} // namespace

// --------------------------------------------------------------------------
// E1 -- the cyclotomic polynomials themselves.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C2: cyclotomic polynomials are monic, integral, phi(n)") {
    std::size_t const ns[7] = {8u, 12u, 16u, 24u, 36u, 48u, 60u};
    for (std::size_t n : ns) {
        auto const p = wlcy::cyclotomic(n);
        MESSAGE("Phi_" << n << ": degree " << (p.size() - 1u)
                << ", totient " << totient(n));
        CHECK(p.size() - 1u == totient(n));
        CHECK(p.back() == 1);           // monic
        CHECK(p[0] == 1);               // Phi_n(0) = 1 for n > 1
    }
    // Phi_24 = x^8 - x^4 + 1, exactly.
    auto const p24 = wlcy::cyclotomic(24u);
    wlcy::Poly const want{1, 0, 0, 0, -1, 0, 0, 0, 1};
    CHECK(p24 == want);
}

// --------------------------------------------------------------------------
// E2, E3, E4, E5 -- exact degeneracy on square grids.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C2: exact degeneracy beyond swap and complement") {
    // E2: the degeneracy a bit-exact test cannot see.
    {
        std::size_t const Q = 24u;
        auto const phi = wlcy::cyclotomic(Q);
        std::vector<std::pair<std::size_t, std::size_t>> a, b;
        a.push_back({1u, Q}); a.push_back({6u, Q});
        b.push_back({3u, Q}); b.push_back({5u, Q});
        auto const ra = wlcy::rem_monic(wlcy::eigen_poly(Q, a), phi);
        auto const rb = wlcy::rem_monic(wlcy::eigen_poly(Q, b), phi);
        CHECK(ra == rb);

        auto lam = [&](std::size_t m, std::size_t n) {
            double const pi = 3.14159265358979323846;
            double const sm = std::sin(static_cast<double>(m) * pi
                                       / static_cast<double>(Q));
            double const sn = std::sin(static_cast<double>(n) * pi
                                       / static_cast<double>(Q));
            return -4.0 * (sm * sm + sn * sn);
        };
        double const l1 = lam(1u, 6u), l2 = lam(3u, 5u);
        MESSAGE("(1,6) vs (3,5): proven equal, floating point differs by "
                << std::abs(l1 - l2));
        CHECK(l1 != l2);                  // a bit-exact test would miss it
        CHECK(std::abs(l1 - l2) < 1e-15); // but they agree to rounding
    }

    // E3, E4
    std::size_t const spans[5] = {7u, 11u, 17u, 23u, 29u};
    std::size_t const expect[5] = {25u, 55u, 133u, 247u, 383u};
    for (std::size_t i = 0; i < 5u; ++i) {
        std::size_t const L = spans[i] + 1u;
        std::size_t const ex = exact_classes_square(L);
        std::size_t const ar = arith_classes_square(L);
        std::size_t const tot = (L - 1u) * (L - 1u);
        MESSAGE(spans[i] << "x" << spans[i] << ": " << tot << " modes, exact "
                << ex << ", swap+complement " << ar << ", extra proven "
                << (ar - ex) << ", deg Phi " << totient(2u * L));
        CHECK(ex == expect[i]);           // E3
        CHECK(ex <= ar);                  // E4: exact refines the 002C rule
    }

    // E5: the grouping can fail.
    {
        std::size_t const L = 12u, Q = 24u;
        auto const phi = wlcy::cyclotomic(Q);
        std::map<wlcy::Poly, std::size_t> seen;
        std::size_t idx = 0;
        for (std::size_t m = 1; m < L; ++m)
            for (std::size_t n = 1; n < L; ++n) {
                std::vector<std::pair<std::size_t, std::size_t>> ax;
                ax.push_back({m, Q});
                ax.push_back({n, Q});
                auto p = wlcy::eigen_poly(Q, ax);
                // at(), not operator[]: CI's GCC enforces
                // -Werror=null-dereference and cannot prove the polynomial
                // reaches index 2 on its own. A REQUIRE here would satisfy it
                // too but would add 121 assertions to the suite for nothing.
                // Same diagnostic that caught 001L's eigensolver and
                // cyclotomic()'s own indexing.
                if (idx == 17u) p.at(2) += 1;   // sabotage exactly one mode
                ++seen[wlcy::rem_monic(p, phi)];
                ++idx;
            }
        MESSAGE("with one perturbed mode: " << seen.size()
                << " classes against 55");
        CHECK(seen.size() == 56u);
    }
}

// --------------------------------------------------------------------------
// E6 -- exact cancellation of a whole spectral class.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C2: a degenerate class can cancel exactly") {
    std::size_t const L = 4u, Q = 8u;      // 3x3 interior
    auto const phi = wlcy::cyclotomic(Q);
    std::size_t const sx = 1u, sy = 1u, px = 1u, py = 2u;
    std::size_t const ms[3] = {1u, 2u, 3u};
    std::size_t const ns[3] = {3u, 2u, 1u};

    // All three share one eigenvalue.
    wlcy::Poly key;
    for (std::size_t i = 0; i < 3u; ++i) {
        std::vector<std::pair<std::size_t, std::size_t>> ax;
        ax.push_back({ms[i], Q});
        ax.push_back({ns[i], Q});
        auto const r = wlcy::rem_monic(wlcy::eigen_poly(Q, ax), phi);
        if (i == 0) key = r; else CHECK(r == key);
    }

    wlcy::Poly tot{0};
    std::size_t nonzero = 0;
    double numeric = 0.0;
    double const pi = 3.14159265358979323846;
    for (std::size_t i = 0; i < 3u; ++i) {
        auto const g = wlcy::gain_poly(Q, L, L, ms[i], ns[i], sx, sy, px, py);
        auto const r = wlcy::rem_monic(g, phi);
        if (!wlcy::is_zero(r)) ++nonzero;
        tot = wlcy::sub(tot, wlcy::sub(wlcy::Poly{0}, g));
        auto s = [&](std::size_t a) {
            return std::sin(static_cast<double>(a) * pi
                            / static_cast<double>(L));
        };
        numeric += s(ms[i] * sx) * s(ns[i] * sy) * s(ms[i] * px) * s(ns[i] * py);
    }
    auto const red = wlcy::rem_monic(tot, phi);
    MESSAGE("class {(1,3),(2,2),(3,1)}: " << nonzero
            << " of 3 members have nonzero gain; combined gain is "
            << std::string(wlcy::is_zero(red) ? "exactly zero" : "nonzero")
            << "; numerically " << numeric);
    CHECK(nonzero == 2u);
    CHECK(wlcy::is_zero(red));
    CHECK(numeric != 0.0);              // floating point says "small, nonzero"
    CHECK(std::abs(numeric) < 1e-15);
}

// --------------------------------------------------------------------------
// E7, E8, E9, E10 -- the six-method comparison at the 002 geometry.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C2: C0 to C5 on the 002 geometry") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);
    std::size_t const L = 12u, sx = 4u, sy = 3u, px = 6u, py = 4u;

    auto const c0 = wltc::tensor_modal(L, L, cse.mux, cse.muy,
                                       sx, sy, px, py, 1.0);
    REQUIRE(c0.sections == 24u);
    auto const c1 = wltc::merge_sections(c0, wltc::Merge::Tolerance, 1e-12,
                                         L, true, cse.mux);
    auto const c2 = wltc::merge_sections(c0, wltc::Merge::Bit, 0.0,
                                         L, true, cse.mux);
    auto const c3 = wltc::merge_sections(c0, wltc::Merge::Arithmetic, 0.0,
                                         L, true, cse.mux);
    auto const c4 = wlcy::merge_exact(c0, L, L, 0u, sx, sy, 0u, px, py, 0u,
                                      false);
    auto const c5 = wlcy::merge_exact(c0, L, L, 0u, sx, sy, 0u, px, py, 0u,
                                      true);

    MESSAGE("sections: C0 " << c0.sections << ", C1 " << c1.sections
            << ", C2 " << c2.sections << ", C3 " << c3.sections
            << ", C4 " << c4.out.sections << ", C5 " << c5.out.sections
            << " (cancelled " << c5.cancelled << ")");
    MESSAGE("conductor Q = " << c4.conductor << ", deg Phi = "
            << c4.phi_degree << ", exact setup " << c4.macs << " MACs");
    CHECK(c0.sections == 24u);              // E8
    CHECK(c1.sections == 17u);
    // The bit-exact count is NOT pinned, because it is not a property of the
    // mathematics. Measured: 17 here on GCC 13.3 in both precisions, 18 on
    // CI's newer GCC. See the coprime case below, where it takes three
    // different values across two compilers and two precisions. All that can
    // honestly be asserted is that it lies between a fully merged result and
    // no merging at all; the value itself is reported.
    CHECK(c2.sections >= 1u);
    CHECK(c2.sections <= c0.sections);
    CHECK(c3.sections == 17u);          // integer rule: build-independent
    CHECK(c4.out.sections == 17u);
    // E7 REFUTED, and this is the experiment's main result. I predicted zero
    // cancellations here, reasoning that accessibility filtering had already
    // removed the modes with vanishing gain. That was wrong: accessibility
    // removes modes whose INDIVIDUAL gain is zero and says nothing about a
    // class whose members' gains SUM to zero. Three classes cancel exactly at
    // the very geometry 002B and 002C used, taking 17 sections to 14 -- a
    // further 18% off a representation that was already merged.
    CHECK(c5.out.sections == 14u);
    CHECK(c5.cancelled == 3u);
    CHECK(c4.conductor == 24u);             // E9
    CHECK(c4.phi_degree == 8u);
    CHECK(c4.macs < 20000ull);

    // E10
    auto const u = wlcost::excitation(HORIZON, 20260207u);
    auto const ref = reference(cse.interior,
                               wltc::interior_index(sx, sy, 13u),
                               wltc::interior_index(px, py, 13u), u);
    double const r0 = relative(wltc::run_sections(c0, u).obs, ref);
    double const r3 = relative(wltc::run_sections(c3, u).obs, ref);
    double const r4 = relative(wltc::run_sections(c4.out, u).obs, ref);
    // The load-bearing check once E7 was refuted: dropping three classes is
    // only legitimate if the observable is unchanged. This was missing from
    // the frozen set because I had predicted nothing would be dropped.
    double const r5 = relative(wltc::run_sections(c5.out, u).obs, ref);
    MESSAGE("relative error: C0 " << r0 << ", C3 " << r3 << ", C4 " << r4
            << ", C5 " << r5 << " (3 classes dropped)");
    CHECK(r0 < TOL);
    CHECK(r3 < TOL);
    CHECK(r4 < TOL);
    CHECK(r5 < TOL);
    // Cancellation must not merely be small: it must be no worse than not
    // cancelling, since the dropped classes contribute exactly nothing.
    CHECK(r5 <= r4 * 1.000001 + 1e-15);

    // Per-step cost, measured rather than inferred from the section count.
    auto const run5 = wltc::run_sections(c5.out, u);
    double const step5 = static_cast<double>(run5.exec_macs)
                       / static_cast<double>(HORIZON);
    double const sten = static_cast<double>(cse.interior.nnz);
    MESSAGE("C5: " << step5 << " MACs/step against the stencil's " << sten
            << " -- " << (sten / step5) << "x");
    CHECK(step5 == doctest::Approx(28.0));
    CHECK(sten / step5 > 28.0);
}

// --------------------------------------------------------------------------
// E11, E12 -- the coprime geometry where 002C measured the rules disagreeing.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C2: the coprime geometry, where exactness pays") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);
    std::size_t const L = 12u, sx = 1u, sy = 2u, px = 3u, py = 5u;

    auto const c0 = wltc::tensor_modal(L, L, cse.mux, cse.muy,
                                       sx, sy, px, py, 1.0);
    auto const c1 = wltc::merge_sections(c0, wltc::Merge::Tolerance, 1e-12,
                                         L, true, cse.mux);
    auto const c2 = wltc::merge_sections(c0, wltc::Merge::Bit, 0.0,
                                         L, true, cse.mux);
    auto const c3 = wltc::merge_sections(c0, wltc::Merge::Arithmetic, 0.0,
                                         L, true, cse.mux);
    auto const c4 = wlcy::merge_exact(c0, L, L, 0u, sx, sy, 0u, px, py, 0u,
                                      false);
    auto const c5 = wlcy::merge_exact(c0, L, L, 0u, sx, sy, 0u, px, py, 0u,
                                      true);

    MESSAGE("coprime geometry: C0 " << c0.sections << ", tolerance "
            << c1.sections << ", bit " << c2.sections << ", arithmetic "
            << c3.sections << ", exact " << c4.out.sections
            << ", exact+cancel " << c5.out.sections << " (cancelled "
            << c5.cancelled << ")");
    CHECK(c0.sections == 90u);
    CHECK(c4.out.sections <= c2.sections);     // E11 held: 53 <= 55
    CHECK(c4.out.sections < c3.sections);      // E11 held: 53 < 59
    // E12 REFUTED. I predicted the 1e-12 tolerance had merged more than is
    // provable. It had not: exact and tolerance agree at 53, so at this
    // geometry the threshold happened to find precisely the provable classes.
    // That is luck, not a guarantee -- a threshold has no certificate either
    // way -- but the prediction that it over-merged was simply wrong.
    CHECK(c4.out.sections == c1.sections);

    // MEASURED, and not predicted: the bit-exact rule is BUILD-DEPENDENT.
    // At this one geometry, on one piece of mathematics, it reports
    //
    //     53   GCC 13.3, single precision
    //     55   GCC 13.3, double precision
    //     56   CI's newer GCC, double precision
    //
    // Nothing about the modes changes between these -- the modal coefficients
    // are computed in double in every build -- but mu derives from dt, which
    // is Real, and the compiler is free to contract and reassociate, so which
    // eigenvalues land on identical bits is a property of the build rather
    // than of the system. The first discrepancy surfaced as a float test
    // failure, the second as a CI failure; neither was predicted.
    //
    // The integer rules do not move at all: swap+complement is 59 and the
    // exact rule is 53 in every build above. That is why the bit count is
    // reported rather than asserted, and it is direct evidence for the
    // review's instruction not to take the union of the floating-point and
    // integer rules -- in double that union would have given 55 or 56, both
    // wrong.
    CHECK(c2.sections >= 1u);
    CHECK(c2.sections <= c0.sections);
    // These two ARE pinned, in every build, because they are decided by
    // integer tests on mode labels and by polynomial divisibility:
    CHECK(c3.sections == 59u);
    CHECK(c4.out.sections == 53u);

    auto const u = wlcost::excitation(HORIZON, 20260208u);
    auto const ref = reference(cse.interior,
                               wltc::interior_index(sx, sy, 13u),
                               wltc::interior_index(px, py, 13u), u);
    double const r4 = relative(wltc::run_sections(c4.out, u).obs, ref);
    double const r5 = relative(wltc::run_sections(c5.out, u).obs, ref);
    MESSAGE("relative error: exact " << r4 << ", exact+cancel " << r5);
    CHECK(r4 < TOL);
    CHECK(r5 < TOL);
}

// --------------------------------------------------------------------------
// E13, E14 -- a rectangular lattice and a cube.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002C2: rectangular and three-dimensional lattices") {
    // E13: 13 x 9, so Lx = 12 and Ly = 8, needing Q = lcm(24,16) = 48.
    {
        auto const cse = build2(13, 9);
        REQUIRE(cse.ok);
        std::size_t const Lx = 12u, Ly = 8u;
        std::size_t const sx = 4u, sy = 3u, px = 6u, py = 5u;
        auto const c0 = wltc::tensor_modal(Lx, Ly, cse.mux, cse.muy,
                                           sx, sy, px, py, 1.0);
        auto const ex = wlcy::merge_exact(c0, Lx, Ly, 0u, sx, sy, 0u,
                                          px, py, 0u, false);
        MESSAGE("13x9: " << c0.sections << " modes -> " << ex.out.sections
                << " exact classes, Q = " << ex.conductor << ", deg Phi = "
                << ex.phi_degree);
        CHECK(ex.conductor == 48u);
        CHECK(ex.phi_degree == 16u);
        CHECK(ex.out.sections <= c0.sections);

        auto const u = wlcost::excitation(HORIZON, 20260209u);
        auto const ref = reference(cse.interior,
                                   wltc::interior_index(sx, sy, 9u),
                                   wltc::interior_index(px, py, 9u), u);
        double const rel = relative(wltc::run_sections(ex.out, u).obs, ref);
        MESSAGE("13x9 merged relative error: " << rel);
        CHECK(rel < TOL);
    }

    // E14: the 7x7x7 cube of 002B, where 002C's bit-exact test found 10.
    {
        constexpr std::size_t NS3 = 7u, L3 = 6u;
        constexpr std::size_t S3X = 2u, S3Y = 2u, S3Z = 3u;
        constexpr std::size_t P3X = 3u, P3Y = 2u, P3Z = 2u;
        auto const g = wltc::make_grid3(7);
        auto const med = Medium<3>::uniform(g, Real{1}, Real{0});
        Real const dt = static_cast<Real>(0.4) * cfl_dt_max<3>(g, med.max_c());
        REQUIRE(damped_cfl_satisfied<3>(g, med.max_c(), med.max_alpha(), dt));
        double const mu = static_cast<double>(dt) * static_cast<double>(dt);
        auto const A = wltc::extract_A3(med, g, dt);
        auto const blk = wltc::interior_blocks3(A, NS3);
        auto const sp = wlcost::to_sparse(wltc::stacked_interior(blk));

        auto const c0 = wltc::tensor_modal3(L3, mu, S3X, S3Y, S3Z,
                                            P3X, P3Y, P3Z, 1.0);
        REQUIRE(c0.sections == 16u);
        auto const bit = wltc::merge_sections(c0, wltc::Merge::Bit, 0.0,
                                              L3, false, mu);
        auto const ex = wlcy::merge_exact(c0, L3, L3, L3, S3X, S3Y, S3Z,
                                          P3X, P3Y, P3Z, false);
        auto const exc = wlcy::merge_exact(c0, L3, L3, L3, S3X, S3Y, S3Z,
                                           P3X, P3Y, P3Z, true);
        MESSAGE("7x7x7: " << c0.sections << " modes -> bit " << bit.sections
                << ", exact " << ex.out.sections << ", exact+cancel "
                << exc.out.sections << " (cancelled " << exc.cancelled
                << "), Q = " << ex.conductor << ", deg Phi = "
                << ex.phi_degree);
        CHECK(ex.conductor == 12u);
        CHECK(ex.phi_degree == 4u);
        CHECK(ex.out.sections <= bit.sections);

        auto const u = wlcost::excitation(HORIZON, 20260210u);
        auto const ref = reference(sp,
                wltc::interior_index3(S3X, S3Y, S3Z, NS3),
                wltc::interior_index3(P3X, P3Y, P3Z, NS3), u);
        double const rel = relative(wltc::run_sections(ex.out, u).obs, ref);
        double const relc = relative(wltc::run_sections(exc.out, u).obs, ref);
        MESSAGE("7x7x7 exact relative error: " << rel << ", with cancellation "
                << relc);
        CHECK(rel < TOL);
        CHECK(relc < TOL);
    }
}
