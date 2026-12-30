// WL-OP-001L: finite-horizon transfer-function compression.
//
// WL-OP-001J ended with exactly one method standing. Of the seven it priced,
// only the cached impulse response (J6) beat the native stencil, and its only
// limit was arithmetic rather than structural: direct convolution costs
// T(T+1)/2 multiply-accumulates, so it wins only while T < 2*nnz(A) - 1. The
// sweep confirmed that law across five system sizes rather than fitting it.
//
// This experiment attacks that one limit. Two compressions of the cached
// response can lift it:
//
//   L2  FFT convolution: replaces the quadratic convolution with two
//       transforms of length N >= 2T, costing O(T log T) instead of O(T^2).
//       This RAISES the ceiling; it cannot remove it, because the stencil's
//       own cost is linear in T and T log T eventually exceeds it.
//
//   L3  the linear recurrence the impulse response satisfies. If the transfer
//       function is rational of degree r, the output obeys an order-r
//       recurrence costing 2r per step WHATEVER the horizon. That removes the
//       ceiling rather than raising it -- if the recurrence is numerically
//       usable, which is the question this experiment exists to settle.
//
// The configuration is 001J's, unchanged: 49 cells, a zero-speed barrier at
// cell 24, sources at cells 7 and 29, probe at cell 33, nnz(A) = 235.
//
// ===========================================================================
// PREDICTIONS, FROZEN BEFORE THE FIRST RUN
// ===========================================================================
//
//   P1. The Hankel matrix of the impulse response has rank exactly 42, and
//       that number is predictable in advance from 001C's gcd law rather than
//       discovered by measurement. The barrier at cell 24 is bit-exact, so the
//       probe at cell 33 sees only the right region: a Dirichlet chain of 23
//       interior cells (25..47) between the barrier and the pinned end. The
//       source at cell 29 sits at offset 5 from the barrier, the probe at
//       offset 9. A sine mode m is invisible to the probe when
//       sin(9 m pi / 24) = 0, i.e. when m is a multiple of 24/gcd(24,9) = 8,
//       giving m = 8 and m = 16: that is gcd(24,9) - 1 = 2 modes lost. Each
//       surviving mode contributes a conjugate pair of poles, so
//           r = 2 * (23 - 2) = 42.
//
//   P2. The source at cell 7 contributes NOTHING to the probe at cell 33. The
//       observable is bit-identical when that source is removed. The 46
//       reachable dimensions 001J certified are therefore not all observable
//       from this probe, and the rational degree is smaller than the state
//       dimension.
//
//   P3. L3 costs 2r = 84 multiply-accumulates per step against the stencil's
//       nnz = 235: a 2.80x saving at EVERY horizon. L3 therefore removes
//       001J's ceiling instead of raising it.
//
//   P4. L2 raises the ceiling but does not remove it. Direct convolution
//       crosses the stencil at T = 2*nnz - 1 = 469; FFT convolution crosses it
//       between T = 1e5 and T = 1e6 (my estimate from the charge model is
//       ~2e5). That is a gain of two to three orders of magnitude and a
//       qualitative difference from L3.
//
//   P5. The fitted recurrence is only marginally stable. The true poles lie on
//       the unit circle, so fitted poles land slightly off it and the error
//       grows with t rather than staying flat. Predicted relative error at
//       T = 400 is between 1e-10 and 1e-2, and the error over the last quarter
//       of the trace exceeds the error over the first quarter.
//
//   P6. The Hankel least-squares system is ill-conditioned: the condition
//       estimate from its QR exceeds 1e6.
//
//   P7. Unlike 001J's stacked-Krylov truncation -- where EVERY truncation
//       diverged, the worst by 34 orders of magnitude -- truncating the
//       recurrence order below r degrades gracefully. At order r - 2 the error
//       stays bounded (below 10x the signal) rather than exploding.
//
//   P8. L3's setup is dominated by the least-squares solve, predicted between
//       1e6 and 1e7 multiply-accumulates, giving a break-even against the
//       stencil of between 10 and 100 queries at T = 400.
//
// ===========================================================================
// SECOND ROUND, FROZEN AFTER THE COMPANION FORM WAS MEASURED AND BEFORE THE
// MODAL REALIZATION WAS RUN
// ===========================================================================
//
// The first round measured P1-P8 on the companion form: the recurrence whose
// coefficients are fitted to the measured impulse response. P5 came out worse
// than its worst case, so a second realization of the SAME rational model was
// added, and its predictions frozen before it ran. The predictions above are
// left exactly as they were written.
//
//   P9.  The spatial operator restricted to the observable region (cells
//        25..47) is exactly symmetric, and 21 of its 23 modes have nonzero
//        amplitude at both the source and the probe. That confirms P1's count
//        of 2 * 21 = 42 by an operator-side route with none of the
//        ill-conditioning that defeats the data-side Hankel measurement.
//
//   P10. The parallel second-order realization costs 3 multiply-accumulates
//        per retained mode per step -- 63 against the stencil's 235, a 3.73x
//        saving at every horizon -- and is numerically usable where the
//        companion form is not: relative error below 1e-10 at T = 400 and
//        below 1e-8 at T = 4000, because each section's pole pair comes from
//        the operator's own eigenvalue instead of being recovered from a
//        degree-42 polynomial's coefficients.
//
//   P11. Gating modes by their gain |o_m w_m| gives the usable accuracy/cost
//        frontier the companion form does not: the error falls as modes are
//        admitted, and admitting all 21 is exact to round-off.
//
//   P12. The modal realization is NOT general. It works here because the
//        bit-exact barrier closes the observable region, leaving a symmetric
//        restricted operator; over the whole grid K is not symmetric, because
//        the barrier's row is zero while its column is not. Let the barrier
//        leak (c = 1e-4) and the region stops being closed, so a modal model
//        built from the same restriction loses accuracy by many orders of
//        magnitude: predicted relative error between 1e-10 and 1e-2, against
//        1e-13 for the closed case.
//
// ===========================================================================
// MEASURED OUTCOME
// ===========================================================================
//
//   P1  HELD, but only from the operator side. The two invisible modes are
//       measured at m = 8 (gain 2.14e-16) and m = 16 (2.74e-17), leaving 21
//       observable modes and a rational degree of 42, exactly as the gcd law
//       says. The DATA side cannot resolve it: the Hankel singular values come
//       from the eigenvalues of H^T H, and squaring destroys everything below
//       about 7e-9 of the leading value. The counted rank is not even stable
//       between precisions -- 41 in double, 50 in float -- because the tail
//       clamps to exact zeros in one build and sits at the floor in the other.
//       The sweep confirms the law at five sizes (8, 16, 32, 64, 128 modes),
//       with the two largest over-counting at the tightest gate only.
//
//   P2  HELD, bit-exactly. Removing the source at cell 7 changes neither the
//       observable nor the impulse response by a single bit. The travel time
//       from cell 29 to cell 33 appears as a pure 4-step delay.
//
//   P3  HELD. 79.6 multiply-accumulates per step against the stencil's 235,
//       the shortfall from 2r = 84 being the first r steps, where the
//       recurrence has fewer terms to sum.
//
//   P4  HELD. Direct convolution crosses the stencil at exactly 2*nnz - 1 =
//       469, where both cost a measured 110,215; FFT convolution is still
//       2.35x ahead at 4,096 and still ahead at 65,536 in the sweep. The
//       numeric estimate of ~2e5 for its own crossover was never reached, so
//       it stands untested. Unpredicted and more consequential: the FFT's
//       per-query cost does not depend on the system size at all, so it
//       overtakes the modal realization near 97 cells.
//
//   P5  REFUTED, and on the wrong side by eight orders of magnitude. The
//       relative error at T = 400 is 2.64 -- larger than the signal, so the
//       companion form carries no usable information at all, and 15.1 at
//       T = 4000. The growth prediction held in shape (1.20 over the first
//       quarter of the trace, 66.3 over the last) but the level makes that
//       academic.
//
//   P6  HELD. Condition estimate 3.69e10, which in double precision leaves
//       roughly six digits in the coefficients of a degree-42 polynomial whose
//       every root sits on the unit circle. That is the cause of P5.
//
//   P7  HELD in the sense it was written and useless in practice. Nothing
//       explodes the way 001J's stacked-Krylov truncation did, but every
//       order lands within a factor of a few of the signal and the error does
//       not fall as the order rises. The numbers move between precisions
//       (worst case 1.36 double, 4.50 float), which is what one expects of a
//       quantity set by round-off. There is no accuracy frontier here, only a
//       cost ladder.
//
//   P8  HELD. Setup 1,388,583 MACs, break-even 23 queries.
//
//   P9  HELD exactly. Restricted operator asymmetry 0.0; 2 of 23 modes
//       invisible, at m = 8 and m = 16; 21 observable, degree 42. Over the
//       whole grid the same operator has asymmetry 0.16, so the symmetry is a
//       property of the restriction, not of the operator.
//
//   P10 HELD. 63 MACs per step, 3.73x cheaper than the stencil at every
//       horizon, relative error 1.85e-13 at T = 400 and 7.64e-13 at T = 4000.
//       Setup is one 23x23 symmetric eigensolve, 558,256 MACs, and no impulse
//       response is built at all.
//
//   P11 HELD and monotone. 17 modes -> 2.86e-2, 19 -> 9.61e-3, 21 -> 1.85e-13.
//
//   P12 HELD. A barrier leaking at c = 1e-4 moves the modal error from
//       1.85e-13 to 7.80e-07: 4.2 million times worse, from a perturbation in
//       the medium's fourth decimal place. The realization is exact only while
//       the region is closed, and nothing in its construction detects that it
//       is not.
//
//   The result in one line: the compression that works is the one that never
//   forms the characteristic polynomial. Both realizations describe the same
//   degree-42 transfer function and cost the same order of arithmetic; one is
//   accurate to 1e-13 and the other is wrong by more than the signal. And with
//   either compression available, the native stencil wins nothing: across 30
//   sweep cells it is never the cheapest option, where in 001J it took every
//   single-query cell and every horizon from 10,000 up.
//

#include <doctest/doctest.h>

#include "op_cost.hpp"
#include "transfer_compression.hpp"

#include "score/spectral.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace wavelab;
using wlcost::g_macs;
using wlcost::Sparse;
using wlcost::worst_abs;
using wlcost::worst_diff;
using wlop::extract_A;
using wlop::make_grid;
using wlop::pick_dt;

namespace {

constexpr Index NCELL   = 49;
constexpr Index BARRIER = 24;
constexpr std::size_t NS = static_cast<std::size_t>(NCELL);
constexpr std::size_t AMBIENT = 2u * NS;
constexpr std::size_t SRC_L = 7, SRC_R = 29, PROBE = 33;
constexpr std::size_t HORIZON = 400;
constexpr std::size_t LONG_HORIZON = 4000;

// Derived in P1 before any run; named here so the assertions read as the
// prediction rather than as a magic number.
constexpr std::size_t PREDICTED_ORDER = 42;

Medium<1> two_region(Grid<1> const& g, double c_barrier) {
    auto med = Medium<1>::uniform(g, Real{1});
    med.c.data()[static_cast<std::size_t>(BARRIER)] =
        static_cast<Real>(c_barrier);
    return med;
}

struct Fixture {
    std::vector<std::vector<double>> A;
    Sparse S;
    bool ok = false;
};

Fixture setup(double leak = 0.0) {
    Fixture f;
    auto const g = make_grid(NCELL);
    auto const med = two_region(g, leak);
    auto const dt = pick_dt(g, Medium<1>::uniform(g, Real{1}).max_c());
    f.A = extract_A(med, g, dt);
    // Compared against the KNOWN size rather than merely against zero, which
    // is what lets a newer GCC's -Werror=null-dereference see these vectors
    // are non-empty. Not a reachable branch.
    if (f.A.size() != AMBIENT) return f;
    f.S = wlcost::to_sparse(f.A);
    f.ok = true;
    return f;
}

// L0: the stencil itself, the reference every other method is measured
// against. `both` selects whether the left-hand source is injected at all,
// which is what P2 is about.
struct Full {
    std::vector<double> obs;
    unsigned long long exec_macs = 0;
};

Full run_full(Sparse const& S, std::vector<double> const& u, bool both) {
    Full r;
    unsigned long long const t0 = g_macs;
    std::vector<double> x(S.dim, 0.0);
    r.obs.resize(u.size());
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        if (both) x.at(SRC_L) += u[t];        // adds, not MACs
        x.at(SRC_R) += u[t];
        r.obs[t] = x[PROBE];                  // a lookup, free
    }
    r.exec_macs = g_macs - t0;
    return r;
}

// The cached impulse response: h_j = c^T A^j B, built by one unit excitation.
struct Impulse {
    std::vector<double> h;
    unsigned long long setup_macs = 0;
};

Impulse build_impulse(Sparse const& S, std::size_t T, bool both) {
    Impulse im;
    unsigned long long const t0 = g_macs;
    std::vector<double> w(S.dim, 0.0);
    if (both) w.at(SRC_L) = 1.0;
    w.at(SRC_R) = 1.0;
    im.h.resize(T);
    for (std::size_t j = 0; j < T; ++j) {
        im.h[j] = w[PROBE];
        if (j + 1 == T) break;
        w = wlcost::sparse_apply(S, w);
    }
    im.setup_macs = g_macs - t0;
    return im;
}

double relative(std::vector<double> const& got,
                std::vector<double> const& ref) {
    double const scale = worst_abs(ref);
    return scale > 0.0 ? worst_diff(got, ref) / scale : worst_diff(got, ref);
}

// Worst deviation over a half-open window of the trace.
double window_diff(std::vector<double> const& a, std::vector<double> const& b,
                   std::size_t lo, std::size_t hi) {
    double w = 0.0;
    for (std::size_t i = lo; i < hi && i < a.size() && i < b.size(); ++i)
        w = std::max(w, std::abs(a[i] - b[i]));
    return w;
}

std::size_t rank_at(std::vector<double> const& sv, double rel) {
    if (sv.empty()) return 0;
    double const top = sv.front();
    std::size_t n = 0;
    for (double s : sv)
        if (s > rel * top) ++n;
    return n;
}

// The spatial operator restricted to the region the probe can actually see.
// A's top-left block is M = 2I + K; the barrier at cell 24 is bit-exact, so
// cells 25..47 form a closed Dirichlet chain and K restricted to them is the
// operator that generates everything the probe observes.
std::vector<std::vector<double>> right_region_K(
        std::vector<std::vector<double>> const& A) {
    std::size_t const lo = static_cast<std::size_t>(BARRIER) + 1u;  // 25
    std::size_t const hi = NS - 2u;                                  // 47
    std::size_t const m = hi - lo + 1u;
    std::vector<std::vector<double>> K(m, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j)
            K[i][j] = A[lo + i][lo + j] - ((i == j) ? 2.0 : 0.0);
    return K;
}

} // namespace

// ===========================================================================
TEST_CASE("WL-OP-001L: the transform is certified independently") {
    // Our own FFT exists so its cost can be instrumented. Its correctness is
    // not taken on trust. Three independent checks: against the DEFINITION of
    // the discrete transform computed naively, against the PocketFFT-backed
    // power spectrum wavelab already ships, and against the direct
    // convolution it is meant to replace.
    //
    // PocketFFT's header is not included here directly: instantiating its
    // templates in this translation unit trips -Werror=null-dereference on
    // the project's warning settings. The library is reached through
    // wavelab's own compiled spectral entry point instead, which keeps the
    // cross-check against the real library without suppressing a warning.
    std::size_t const n = 256;
    std::vector<double> real_in(n);
    for (std::size_t i = 0; i < n; ++i)
        real_in[i] = std::sin(0.37 * static_cast<double>(i))
                   + 0.4 * std::cos(2.11 * static_cast<double>(i));

    std::vector<wltf::Cpx> mine(n, wltf::Cpx{});
    for (std::size_t i = 0; i < n; ++i) mine[i].re = real_in[i];
    wltf::fft_inplace(mine, false);

    // 1. The definition, X_k = sum_j x_j exp(-2 pi i j k / N), computed
    //    directly. This checks phase as well as magnitude.
    double const two_pi = 6.283185307179586476925286766559;
    double worst_def = 0.0;
    for (std::size_t k = 0; k <= n / 2; ++k) {
        double re = 0.0, im = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            double const ang = -two_pi * static_cast<double>(j)
                             * static_cast<double>(k) / static_cast<double>(n);
            re += real_in[j] * std::cos(ang);
            im += real_in[j] * std::sin(ang);
        }
        worst_def = std::max(worst_def, std::abs(mine[k].re - re));
        worst_def = std::max(worst_def, std::abs(mine[k].im - im));
    }
    MESSAGE("forward transform vs the naive definition, worst bin deviation "
            << worst_def);
    CHECK(worst_def < 1e-10);

    // 2. The library wavelab already uses, through its compiled entry point.
    std::vector<Real> series(n);
    for (std::size_t i = 0; i < n; ++i) series[i] = static_cast<Real>(real_in[i]);
    auto const power = compute_power_spectrum(series);
    REQUIRE(power.size() == n / 2 + 1);
    double top = 0.0;
    for (Real pw : power) top = std::max(top, static_cast<double>(pw));
    double worst_lib = 0.0;
    for (std::size_t k = 0; k < power.size(); ++k) {
        double const mag = mine[k].re * mine[k].re + mine[k].im * mine[k].im;
        worst_lib = std::max(worst_lib,
                             std::abs(mag - static_cast<double>(power[k])));
    }
    MESSAGE("power spectrum vs wavelab's PocketFFT path, worst deviation "
            << worst_lib << " against a peak of " << top);
    CHECK(worst_lib < 1e-4 * top);

    // 3. Round trip, which is what the convolution actually relies on.
    std::vector<wltf::Cpx> rt(n, wltf::Cpx{});
    for (std::size_t i = 0; i < n; ++i) rt[i].re = real_in[i];
    wltf::fft_inplace(rt, false);
    wltf::fft_inplace(rt, true);
    double rtw = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        rtw = std::max(rtw, std::abs(rt[i].re - real_in[i]));
    MESSAGE("round trip worst deviation " << rtw);
    CHECK(rtw < 1e-12);

    // 4. And the convolution it is used for agrees with the direct one on a
    //    short random pair, independently of any wave physics.
    auto const hh = wlcost::excitation(40, 11ull);
    auto const uu = wlcost::excitation(40, 22ull);
    auto const direct = wltf::conv_direct(hh, uu);
    auto const kern = wltf::fft_kernel(hh, 40);
    auto const viafft = wltf::conv_fft(kern, uu);
    MESSAGE("FFT vs direct convolution, worst deviation "
            << worst_diff(viafft.obs, direct.obs));
    CHECK(worst_diff(viafft.obs, direct.obs) < 1e-12);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P2, the far source is invisible to the probe") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const both = run_full(f.S, u, true);
    auto const one  = run_full(f.S, u, false);

    // The zero-speed barrier at cell 24 is bit-exact, so the right region
    // evolves with no dependence on the left at all. Not "small": identical.
    double const dev = worst_diff(both.obs, one.obs);
    MESSAGE("observable with both sources vs the near source only: "
            << dev << " (signal " << worst_abs(both.obs) << ")");
    CHECK(dev == 0.0);

    auto const h_both = build_impulse(f.S, HORIZON, true);
    auto const h_one  = build_impulse(f.S, HORIZON, false);
    CHECK(worst_diff(h_both.h, h_one.h) == 0.0);

    // The travel time from cell 29 to cell 33 shows up as a pure delay: the
    // response is exactly zero until the wave arrives.
    std::size_t lead = 0;
    while (lead < h_both.h.size() && h_both.h[lead] == 0.0) ++lead;
    MESSAGE("pure delay before first response: " << lead << " steps");
    CHECK(lead >= 1);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P1 and P6, the Hankel spectrum fixes the order") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const im = build_impulse(f.S, HORIZON, true);
    // A block wide enough to expose a rank well above the prediction, so the
    // measurement can refute 42 rather than merely confirm it.
    std::size_t const cols = 64;
    auto const H = wltf::hankel_block(im.h, HORIZON - cols, cols);
    auto const sv = wlop::singular_values(H);
    REQUIRE(sv.size() == cols);

    MESSAGE("Hankel singular values: s0 " << sv[0]
            << ", s41 " << sv[41] << ", s42 " << sv[42]
            << ", s43 " << sv[43] << ", s63 " << sv[63]);
    for (double rel : {1e-4, 1e-6, 1e-8, 1e-10, 1e-12})
        MESSAGE("  numerical rank at " << rel << ": " << rank_at(sv, rel));

    // MEASURED: the data-side rank cannot settle P1 at this precision. The
    // Hankel singular values are obtained from the eigenvalues of H^T H, and
    // squaring costs half the available digits, so everything below about
    // 1e-8 of the leading value is destroyed -- the tail comes back as exact
    // zeros rather than as small numbers. The rank therefore saturates at 41
    // and cannot be distinguished from 42. P1 is tested on the operator side
    // instead, in the P9 case below, where no squaring is involved.
    // The count itself is not even stable between precisions, and not because
    // the physics changes: the trace is accumulated in double either way. In
    // the double build the tail eigenvalues of H^T H come back very slightly
    // negative and are clamped to exact zeros, so the count stops at 41; in
    // the float build they stay very slightly positive and sit AT the floor,
    // around 7e-9 of the leading value, so the same threshold counts 50. Both
    // numbers are the floor, rendered two ways. What is robust, and all that
    // is asserted, is where the floor lies: the spectrum is still meaningful
    // through the low twenties and has collapsed to it by the predicted order.
    MESSAGE("rank counted at 1e-10 (floor-limited, precision-dependent): "
            << rank_at(sv, 1e-10));
    MESSAGE("s41/s0 = " << (sv[41] / sv[0]) << ", s20/s0 = "
            << (sv[20] / sv[0]));
    CHECK(sv[PREDICTED_ORDER - 1u] < 1e-6 * sv[0]);
    CHECK(sv[20] > 1e-6 * sv[0]);

    auto const rec = wltf::fit_recurrence(im.h, PREDICTED_ORDER);
    REQUIRE(rec.ok);
    MESSAGE("least-squares condition estimate " << rec.cond_estimate
            << ", fit residual " << rec.fit_residual);
    CHECK(rec.cond_estimate > 1e6);          // P6
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P3 and P5, the recurrence at its exact order") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const ref = run_full(f.S, u, true);
    auto const im = build_impulse(f.S, HORIZON, true);
    auto const rec = wltf::fit_recurrence(im.h, PREDICTED_ORDER);
    REQUIRE(rec.ok);

    auto const l3 = wltf::run_recurrence(rec, u);
    double const rel = relative(l3.obs, ref.obs);
    MESSAGE("L3 at order " << rec.order << ": relative error " << rel
            << ", setup " << (im.setup_macs + rec.setup_macs)
            << " MACs, per query " << l3.exec_macs << " MACs");

    // P3: the per-step cost is 2r, independent of the horizon.
    double const per_step = static_cast<double>(l3.exec_macs)
                          / static_cast<double>(HORIZON);
    double const stencil_step = static_cast<double>(f.S.nnz);
    MESSAGE("per step: L3 " << per_step << " vs stencil " << stencil_step
            << " -> " << (stencil_step / per_step) << "x");
    CHECK(per_step < stencil_step);
    CHECK(per_step <= 2.0 * static_cast<double>(PREDICTED_ORDER));

    // P5: the error grows along the trace rather than staying flat.
    std::size_t const q = HORIZON / 4;
    double const first = window_diff(l3.obs, ref.obs, 0, q);
    double const last  = window_diff(l3.obs, ref.obs, 3u * q, HORIZON);
    MESSAGE("error over the first quarter " << first
            << ", over the last quarter " << last);
    CHECK(last >= first);

    // MEASURED, and worse than P5's worst case: the relative error EXCEEDS
    // the signal, so the companion form is not merely inaccurate, it carries
    // no usable information at all. The cause is visible in the fit's own
    // condition estimate: a degree-42 polynomial with every root on the unit
    // circle cannot be recovered from 400 samples in double precision. The
    // cost prediction holds and the accuracy prediction is refuted, which is
    // why the same rational model is realized a second way below.
    CHECK(rel > 1.0);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P4, FFT convolution against the stencil") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const ref = run_full(f.S, u, true);
    auto const im = build_impulse(f.S, HORIZON, true);

    auto const l1 = wltf::conv_direct(im.h, u);
    auto const kern = wltf::fft_kernel(im.h, HORIZON);
    auto const l2 = wltf::conv_fft(kern, u);

    MESSAGE("L1 direct: " << l1.exec_macs << " MACs, relative error "
            << relative(l1.obs, ref.obs));
    MESSAGE("L2 FFT (N = " << kern.n << "): setup " << kern.setup_macs
            << ", per query " << l2.exec_macs << " MACs, relative error "
            << relative(l2.obs, ref.obs));
    CHECK(relative(l2.obs, ref.obs) < 1e-10);
    CHECK(l2.exec_macs < l1.exec_macs);

    // Where each convolution crosses the stencil, measured by running both at
    // a ladder of horizons rather than by evaluating a formula.
    MESSAGE("crossover against the stencil (cost per query):");
    std::size_t direct_cross = 0, fft_cross = 0;
    for (std::size_t T : {64u, 128u, 256u, 469u, 512u, 1024u, 4096u}) {
        double const stencil = static_cast<double>(T) * static_cast<double>(f.S.nnz);
        auto const uu = wlcost::excitation(T, 5ull);
        auto const hh = build_impulse(f.S, T, true);
        auto const d = wltf::conv_direct(hh.h, uu);
        auto const kk = wltf::fft_kernel(hh.h, T);
        auto const ff = wltf::conv_fft(kk, uu);
        MESSAGE("  T = " << T << ": stencil " << stencil
                << ", direct " << d.exec_macs << ", fft " << ff.exec_macs);
        if (direct_cross == 0 && static_cast<double>(d.exec_macs) > stencil)
            direct_cross = T;
        if (fft_cross == 0 && static_cast<double>(ff.exec_macs) > stencil)
            fft_cross = T;
    }
    MESSAGE("direct convolution first loses at T = " << direct_cross
            << " (001J's law puts it at 2*nnz-1 = " << (2u * f.S.nnz - 1u)
            << "); FFT convolution still winning at 4096: "
            << (fft_cross == 0 ? 1 : 0));
    CHECK(direct_cross > 0);
    CHECK(fft_cross == 0);          // P4: the ceiling is lifted far past 4096
}

// ===========================================================================
TEST_CASE("WL-OP-001L: the long horizon, where the ceiling used to bite") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(LONG_HORIZON, 7788ull);
    auto const ref = run_full(f.S, u, true);
    auto const im = build_impulse(f.S, LONG_HORIZON, true);

    auto const l1 = wltf::conv_direct(im.h, u);
    auto const kern = wltf::fft_kernel(im.h, LONG_HORIZON);
    auto const l2 = wltf::conv_fft(kern, u);
    auto const rec = wltf::fit_recurrence(im.h, PREDICTED_ORDER);
    REQUIRE(rec.ok);
    auto const l3 = wltf::run_recurrence(rec, u);

    double const stencil = static_cast<double>(ref.exec_macs);
    MESSAGE("at T = " << LONG_HORIZON << ", per query:");
    MESSAGE("  L0 stencil " << ref.exec_macs << " MACs");
    MESSAGE("  L1 direct  " << l1.exec_macs << " MACs ("
            << (static_cast<double>(l1.exec_macs) / stencil) << "x stencil), rel "
            << relative(l1.obs, ref.obs));
    MESSAGE("  L2 fft     " << l2.exec_macs << " MACs ("
            << (static_cast<double>(l2.exec_macs) / stencil) << "x stencil), rel "
            << relative(l2.obs, ref.obs));
    MESSAGE("  L3 order " << rec.order << "  " << l3.exec_macs << " MACs ("
            << (static_cast<double>(l3.exec_macs) / stencil) << "x stencil), rel "
            << relative(l3.obs, ref.obs));

    // The horizon that 001J said direct convolution could not reach.
    CHECK(static_cast<double>(l1.exec_macs) > stencil);
    CHECK(static_cast<double>(l2.exec_macs) < stencil);
    CHECK(static_cast<double>(l3.exec_macs) < stencil);

    // Whether L3 is still ACCURATE at ten times the horizon it was fitted on
    // is the open question P5 raises; it is reported either way.
    MESSAGE("L3 accuracy at the long horizon: " << relative(l3.obs, ref.obs));

    // The same rational model, realized modally instead.
    auto const eig = wltf::jacobi_sym(right_region_K(f.A));
    auto const mod = wltf::build_modal(eig, SRC_R - static_cast<std::size_t>(BARRIER) - 1u,
                                       PROBE - static_cast<std::size_t>(BARRIER) - 1u,
                                       1e-12);
    auto const l3b = wltf::run_modal(mod, u);
    MESSAGE("  L3b modal, " << mod.modes << " modes: " << l3b.exec_macs
            << " MACs (" << (static_cast<double>(l3b.exec_macs) / stencil)
            << "x stencil), rel " << relative(l3b.obs, ref.obs));
    CHECK(static_cast<double>(l3b.exec_macs) < stencil);
    CHECK(relative(l3b.obs, ref.obs) < 1e-8);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P9, the operator side settles the predicted order") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const K = right_region_K(f.A);
    REQUIRE(K.size() == 23u);

    // The symmetry the modal realization depends on is checked, not assumed.
    // Over the whole grid K is NOT symmetric -- the barrier row is zero while
    // its column is not -- so the restriction is what makes this legitimate.
    double asym = 0.0;
    for (std::size_t i = 0; i < K.size(); ++i)
        for (std::size_t j = 0; j < K.size(); ++j)
            asym = std::max(asym, std::abs(K[i][j] - K[j][i]));
    MESSAGE("restricted operator asymmetry: " << asym);
    CHECK(asym == 0.0);

    auto eig = wltf::jacobi_sym(K);
    REQUIRE(eig.values.size() == 23u);

    // Order the modes the way the sine basis does: m = 1 has the eigenvalue
    // closest to zero.
    std::vector<std::size_t> idx(23);
    for (std::size_t i = 0; i < 23u; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&eig](std::size_t a, std::size_t b) {
        return eig.values[a] > eig.values[b];
    });

    std::size_t const si = SRC_R - static_cast<std::size_t>(BARRIER) - 1u;   // 4
    std::size_t const pi = PROBE - static_cast<std::size_t>(BARRIER) - 1u;   // 8
    double top = 0.0;
    for (std::size_t i = 0; i < 23u; ++i)
        top = std::max(top, std::abs(eig.vectors[i][si] * eig.vectors[i][pi]));

    std::vector<std::size_t> dead;
    for (std::size_t m = 0; m < 23u; ++m) {
        double const g = std::abs(eig.vectors[idx[m]][si]
                                * eig.vectors[idx[m]][pi]);
        if (g <= 1e-12 * top) dead.push_back(m + 1u);
    }
    MESSAGE("modes invisible to the probe: " << dead.size() << " of 23");
    for (std::size_t m : dead)
        MESSAGE("  m = " << m << ", gain "
                << std::abs(eig.vectors[idx[m - 1u]][si]
                          * eig.vectors[idx[m - 1u]][pi]));

    // P1's derivation, tested: sin(9 m pi / 24) vanishes exactly for the
    // multiples of 24/gcd(24,9) = 8, that is m = 8 and m = 16, which is
    // gcd(24,9) - 1 = 2 modes. Everything else survives.
    REQUIRE(dead.size() == 2u);
    CHECK(dead[0] == 8u);
    CHECK(dead[1] == 16u);

    std::size_t const live = 23u - dead.size();
    MESSAGE("observable modes " << live << " -> rational degree "
            << (2u * live));
    CHECK(live == 21u);
    CHECK(2u * live == PREDICTED_ORDER);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P10, the modal realization at both horizons") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const eig = wltf::jacobi_sym(right_region_K(f.A));
    std::size_t const si = SRC_R - static_cast<std::size_t>(BARRIER) - 1u;
    std::size_t const pi = PROBE - static_cast<std::size_t>(BARRIER) - 1u;
    auto const mod = wltf::build_modal(eig, si, pi, 1e-12);
    REQUIRE(mod.modes == 21u);

    for (std::size_t T : {HORIZON, LONG_HORIZON}) {
        auto const u = wlcost::excitation(T, 20271230ull);
        auto const ref = run_full(f.S, u, true);
        auto const run = wltf::run_modal(mod, u);
        double const per_step = static_cast<double>(run.exec_macs)
                              / static_cast<double>(T);
        MESSAGE("T = " << T << ": relative error " << relative(run.obs, ref.obs)
                << ", " << per_step << " MACs per step against the stencil's "
                << f.S.nnz << " (" << (static_cast<double>(f.S.nnz) / per_step)
                << "x)");
        CHECK(per_step == 3.0 * static_cast<double>(mod.modes));
        CHECK(relative(run.obs, ref.obs) < 1e-8);
    }

    // Setup, which is one symmetric eigensolve and nothing else: no impulse
    // response has to be built at all, so the cached response L2 needs is not
    // even on L3b's bill.
    MESSAGE("L3b setup: " << (eig.macs + mod.setup_macs)
            << " MACs, all of it the 23x23 symmetric eigensolve");
    CHECK(eig.macs > 0ull);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P11, the modal accuracy/cost frontier") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const ref = run_full(f.S, u, true);
    auto const eig = wltf::jacobi_sym(right_region_K(f.A));
    std::size_t const si = SRC_R - static_cast<std::size_t>(BARRIER) - 1u;
    std::size_t const pi = PROBE - static_cast<std::size_t>(BARRIER) - 1u;

    double prev_rel = -1.0;
    bool monotone = true;
    for (double gate : {3e-1, 1e-1, 3e-2, 1e-2, 1e-3, 1e-6, 1e-12}) {
        auto const mod = wltf::build_modal(eig, si, pi, gate);
        auto const run = wltf::run_modal(mod, u);
        double const rel = relative(run.obs, ref.obs);
        MESSAGE("  gate " << gate << ": " << mod.modes << " modes, "
                << run.exec_macs << " MACs, relative error " << rel);
        if (prev_rel >= 0.0 && rel > prev_rel * 1.0000001) monotone = false;
        prev_rel = rel;
    }
    MESSAGE("error falls monotonically as modes are admitted: "
            << (monotone ? 1 : 0));
    CHECK(monotone);
    CHECK(prev_rel < 1e-8);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P7, the truncation frontier") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const ref = run_full(f.S, u, true);
    auto const im = build_impulse(f.S, HORIZON, true);
    double const sig = worst_abs(ref.obs);

    // 001J's stacked-Krylov truncation diverged at EVERY order below the full
    // dimension, the worst by 34 orders of magnitude. The question is whether
    // truncating a rational approximation behaves differently.
    double worst_rel = 0.0;
    double rel_at_r_minus_2 = 0.0;
    for (std::size_t r : {8u, 16u, 24u, 32u, 40u, 42u, 48u}) {
        auto const rec = wltf::fit_recurrence(im.h, r);
        if (!rec.ok) {
            MESSAGE("  order " << r << ": fit failed");
            continue;
        }
        auto const run = wltf::run_recurrence(rec, u);
        double const rel = relative(run.obs, ref.obs);
        MESSAGE("  order " << r << ": relative error " << rel
                << ", fit residual " << rec.fit_residual
                << ", per query " << run.exec_macs << " MACs");
        if (r < PREDICTED_ORDER) worst_rel = std::max(worst_rel, rel);
        if (r == 40u) rel_at_r_minus_2 = rel;
    }
    MESSAGE("worst relative error below the exact order: " << worst_rel
            << " (signal " << sig << ")");
    // P7 HELD in the narrow sense it was written in: nothing explodes the way
    // 001J's stacked-Krylov truncation did, where the worst truncation missed
    // by 34 orders of magnitude. But the bound it holds at is useless. Every
    // order, truncated or exact, lands within a factor of a few of the signal
    // itself, which a model that always predicted zero would also achieve.
    // There is no accuracy frontier here, only a cost ladder.
    CHECK(worst_rel < 10.0);              // P7: bounded, not explosive
    CHECK(rel_at_r_minus_2 > 0.1);        // and bounded far too loosely to use
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P12, the boundary of the modal result") {
    // Over the whole grid the spatial operator is not symmetric at all, so
    // nothing about the modal realization generalizes for free.
    auto const closed = setup(0.0);
    REQUIRE(closed.ok);
    double full_asym = 0.0;
    for (std::size_t i = 0; i < NS; ++i)
        for (std::size_t j = 0; j < NS; ++j) {
            double const kij = closed.A[i][j] - ((i == j) ? 2.0 : 0.0);
            double const kji = closed.A[j][i] - ((i == j) ? 2.0 : 0.0);
            full_asym = std::max(full_asym, std::abs(kij - kji));
        }
    MESSAGE("whole-grid spatial operator asymmetry: " << full_asym);
    CHECK(full_asym > 0.0);

    // And when the barrier leaks, the region the modal model is built on is no
    // longer closed. The model is built exactly as before; only the medium
    // changed.
    auto const leaky = setup(1e-4);
    REQUIRE(leaky.ok);
    std::size_t const si = SRC_R - static_cast<std::size_t>(BARRIER) - 1u;
    std::size_t const pi = PROBE - static_cast<std::size_t>(BARRIER) - 1u;

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const ref = run_full(leaky.S, u, true);
    auto const eig = wltf::jacobi_sym(right_region_K(leaky.A));
    auto const mod = wltf::build_modal(eig, si, pi, 1e-12);
    auto const run = wltf::run_modal(mod, u);
    double const rel = relative(run.obs, ref.obs);

    auto const eig0 = wltf::jacobi_sym(right_region_K(closed.A));
    auto const mod0 = wltf::build_modal(eig0, si, pi, 1e-12);
    auto const ref0 = run_full(closed.S, u, true);
    double const rel0 = relative(wltf::run_modal(mod0, u).obs, ref0.obs);

    MESSAGE("modal relative error: closed barrier " << rel0
            << ", leaking barrier " << rel
            << " (" << (rel / rel0) << "x worse), modes " << mod.modes);
    CHECK(rel > 1e-10);
    CHECK(rel < 1e-2);
    CHECK(rel > 1000.0 * rel0);
}

// ===========================================================================
TEST_CASE("WL-OP-001L: P8, break-even and what the dispatcher now chooses") {
    auto const f = setup();
    REQUIRE(f.ok);

    auto const u = wlcost::excitation(HORIZON, 20271230ull);
    auto const ref = run_full(f.S, u, true);
    auto const im = build_impulse(f.S, HORIZON, true);
    auto const rec = wltf::fit_recurrence(im.h, PREDICTED_ORDER);
    REQUIRE(rec.ok);
    auto const l3 = wltf::run_recurrence(rec, u);
    auto const kern = wltf::fft_kernel(im.h, HORIZON);
    auto const l2 = wltf::conv_fft(kern, u);
    auto const eig = wltf::jacobi_sym(right_region_K(f.A));
    auto const mod = wltf::build_modal(
        eig, SRC_R - static_cast<std::size_t>(BARRIER) - 1u,
        PROBE - static_cast<std::size_t>(BARRIER) - 1u, 1e-12);
    auto const l3b = wltf::run_modal(mod, u);
    unsigned long long const setup_l3b = eig.macs + mod.setup_macs;

    unsigned long long const setup_l3 = im.setup_macs + rec.setup_macs;
    unsigned long long const setup_l2 = im.setup_macs + kern.setup_macs;
    double const direct_q = static_cast<double>(ref.exec_macs);

    auto break_even = [direct_q](unsigned long long s, unsigned long long q) {
        double const save = direct_q - static_cast<double>(q);
        if (save <= 0.0) return -1.0;
        return std::ceil(static_cast<double>(s) / save);
    };

    double const be3 = break_even(setup_l3, l3.exec_macs);
    double const be2 = break_even(setup_l2, l2.exec_macs);
    MESSAGE("L3 setup " << setup_l3 << " MACs, per query " << l3.exec_macs
            << " -> break-even at " << be3 << " queries");
    MESSAGE("L2 setup " << setup_l2 << " MACs, per query " << l2.exec_macs
            << " -> break-even at " << be2 << " queries");
    double const be3b = break_even(setup_l3b, l3b.exec_macs);
    MESSAGE("L3b setup " << setup_l3b << " MACs, per query " << l3b.exec_macs
            << " -> break-even at " << be3b << " queries");
    MESSAGE("stencil per query " << ref.exec_macs << " MACs");

    CHECK(be3 > 0.0);
    CHECK(be2 > 0.0);
    CHECK(setup_l3 > 1000000ull);        // P8 lower end
    CHECK(setup_l3 < 10000000ull);       // P8 upper end

    // Total cost over a query budget, which is what a dispatcher compares.
    for (std::size_t n : {1u, 10u, 100u, 1000u}) {
        double const c0 = direct_q * static_cast<double>(n);
        double const c2 = static_cast<double>(setup_l2)
                        + static_cast<double>(l2.exec_macs) * static_cast<double>(n);
        double const c3 = static_cast<double>(setup_l3)
                        + static_cast<double>(l3.exec_macs) * static_cast<double>(n);
        double const c3b = static_cast<double>(setup_l3b)
                         + static_cast<double>(l3b.exec_macs) * static_cast<double>(n);
        double best = std::min(std::min(c0, c2), std::min(c3, c3b));
        std::string const win = (best == c0) ? "L0"
                              : ((best == c2) ? "L2"
                              : ((best == c3b) ? "L3b" : "L3"));
        MESSAGE("  " << n << " queries: L0 " << c0 << ", L2 " << c2
                << ", L3 " << c3 << ", L3b " << c3b << " -> " << win);
    }

    // L3b is the only method here that is both cheaper per query than the
    // stencil AND accurate, so whether it wins at one query is purely a
    // question of its setup.
    MESSAGE("L3b break-even " << be3b << " queries against the stencil");
    CHECK(be3b > 0.0);
}
