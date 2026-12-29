// WL-OP-001C -- reachable and observable dimension, and the Hankel rank.
//
// 001A established that wavelab's stepper IS x_{t+1} = A x_t. A reduction
// theory's next question is how much of that state a given excitation can
// reach and a given measurement can see: those two numbers, and the McMillan
// degree they bound, decide whether AV = V A_r is available at all.
//
// GROUND TRUTH, settled on paper before measuring.
//
// The 1D stencil updates i = 1 .. n-2 and PINS un[0] = un[n-1] = 0. The
// dynamics therefore live on n-2 interior cells with homogeneous Dirichlet
// ends, not on an n-cell box. For n = 25 that is 23 interior cells, mode
// shapes sin(m*pi*i/24) for m = 1..23, with distinct frequencies.
//
// A point kick at cell s excites mode m with weight sin(m*pi*s/24) and
// cannot reach a mode having a node at s. Each reached mode contributes two
// state dimensions (the forward and backward eigenvalue of its oscillation),
// so the reachable dimension is
//
//     2 * #{ m in 1..23 : 24 does not divide m*s }
//
//     s = 12 -> sin(m*pi/2), even m vanish          -> 12 modes -> 24
//     s =  6 -> sin(m*pi/4), m = 4,8,12,16,20 go    -> 18 modes -> 36
//     s =  8 -> sin(m*pi/3), m = 3,6,..,21 go       -> 16 modes -> 32
//     s =  4 -> sin(m*pi/6), m = 6,12,18 go         -> 20 modes -> 40
//     s =  5 -> gcd(5,24) = 1, nothing vanishes     -> 23 modes -> 46
//
// Five different answers from ONE operator, differing only in where the
// excitation is applied. A rank routine that returns a constant cannot
// satisfy this -- which is exactly how the first version of this file was
// caught reporting 20 everywhere.

#include <doctest/doctest.h>

#include "operator_probe.hpp"

#include "source/harmonic.hpp"

#include <cmath>
#include <memory>

#include <cstddef>
#include <cstdio>
#include <numeric>
#include <vector>

using namespace wavelab;
using wlop::extract_A;
using wlop::compress;
using wlop::krylov_basis;
using wlop::krylov_dim;
using wlop::make_grid;
using wlop::matvec;
using wlop::pick_dt;
using wlop::rank_mgs;
using wlop::transpose;

namespace {

constexpr Index NCELL = 25;
constexpr Index INTERIOR = NCELL - 2;          // 23 free cells
constexpr Index PERIOD   = NCELL - 1;          // 24

std::vector<double> unit(std::size_t m, std::size_t i) {
    std::vector<double> v(m, 0.0);
    v.at(i) = 1.0;
    return v;
}

// 2 * #{ m in 1..INTERIOR : PERIOD does not divide m*s }
std::size_t predicted_reachable(std::size_t s) {
    std::size_t modes = 0;
    for (std::size_t m = 1; m <= static_cast<std::size_t>(INTERIOR); ++m)
        if ((m * s) % static_cast<std::size_t>(PERIOD) != 0) ++modes;
    return 2 * modes;
}

std::vector<double> markov(std::vector<std::vector<double>> const& A,
                           std::vector<double> const& B, std::size_t r,
                           std::size_t count) {
    std::vector<double> g;
    g.reserve(count);
    auto x = B;
    for (std::size_t j = 0; j < count; ++j) {
        g.push_back(x[r]);
        x = matvec(A, x);
    }
    return g;
}

struct Sys {
    Grid<1> g;
    Medium<1> med;
    Real dt;
    std::vector<std::vector<double>> A;
    std::size_t m;
};

Sys build() {
    auto g = make_grid(NCELL);
    auto med = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, med.max_c());
    auto A = extract_A(med, g, dt);
    auto const m = A.size();
    return Sys{g, std::move(med), dt, std::move(A), m};
}

} // namespace


TEST_CASE("WL-OP-001C: reachable dimension matches the mode-counting law") {
    auto const S = build();
    REQUIRE(S.m == 2u * static_cast<std::size_t>(NCELL));

    for (std::size_t s : {std::size_t{12}, std::size_t{6}, std::size_t{8},
                          std::size_t{4}, std::size_t{5}}) {
        std::size_t const got  = krylov_dim(S.A, unit(S.m, s));
        std::size_t const want = predicted_reachable(s);
        INFO("source cell ", s, ": reachable ", got, ", predicted ", want);
        CHECK(got == want);
    }

    // The law must discriminate, not just fit: these are five distinct
    // values, and the extremes differ by nearly a factor of two.
    CHECK(predicted_reachable(12) == 24);
    CHECK(predicted_reachable(5)  == 46);
    CHECK(krylov_dim(S.A, unit(S.m, 12)) < krylov_dim(S.A, unit(S.m, 5)));
}

TEST_CASE("WL-OP-001C: the pinned boundary cells are unreachable") {
    // un[0] and un[n-1] are forced to zero every step, so four state
    // coordinates can never carry anything. No excitation reaches the full
    // 50: even the most generic cell tops out at 46.
    auto const S = build();
    std::size_t best = 0;
    for (std::size_t s = 1; s + 1 < static_cast<std::size_t>(NCELL); ++s)
        best = std::max(best, krylov_dim(S.A, unit(S.m, s)));
    INFO("largest reachable dimension over all interior cells: ", best,
         " of ", S.m);
    CHECK(best == 46);
    CHECK(best == S.m - 4);
}

TEST_CASE("WL-OP-001C: the Hankel rank is NOT numerically recoverable here") {
    // Recorded as a measured negative, not hidden. In exact arithmetic
    // rank(Hankel) is the McMillan degree and is bounded by the reachable
    // dimension. Numerically it is neither:
    //
    //   alpha  s   reachable   rank(1e-6)  rank(1e-9)  rank(1e-12)
    //   0.00   12      24          26          31          40
    //   0.00    5      46          25          32          40
    //   0.05   12      24          25          31          39
    //   0.20    5      46          23          30          38
    //
    // The estimate slides with the tolerance and the separation margin stays
    // near 1.2-1.8 at every damping level tried, i.e. there is no gap to
    // find. At s = 5 it reads BELOW the reachable dimension and at s = 12
    // ABOVE it -- a rank that is not bounded by reachability is round-off,
    // not structure. The Markov parameters are produced by ~100 applications
    // of an operator with |lambda| ~ 1, which seeds every unreachable
    // direction with round-off.
    //
    // The Krylov route below gets the same quantity in a well-conditioned
    // way. This case pins the negative so that if the conditioning is ever
    // improved, it fails and says so.
    auto const S = build();
    std::vector<double> B(S.m, 0.0);
    B.at(12) = 1.0;
    auto const gm = markov(S.A, B, 12, 2 * S.m);
    std::vector<std::vector<double>> H(S.m, std::vector<double>(S.m, 0.0));
    for (std::size_t i = 0; i < S.m; ++i)
        for (std::size_t j = 0; j < S.m; ++j) H[i][j] = gm[i + j];

    double m9 = 0.0;
    std::size_t const r9 = rank_mgs(H, 1e-9, m9);
    std::size_t const reach = krylov_dim(S.A, B);
    INFO("Hankel rank at 1e-9 = ", r9, " against reachable ", reach,
         ", separation margin ", m9);
    CHECK(m9 < 10.0);          // no usable gap
    CHECK(r9 > reach);         // and not even bounded by reachability
}

TEST_CASE("WL-OP-001C: A V = V A_r holds exactly, and the reduction is exact") {
    // The payoff. At Arnoldi breakdown the Krylov space is A-invariant, so
    // the reduction relation of the equivalence calculus holds with no
    // residual, and the compressed system reproduces the input-output
    // behaviour of the full one.
    auto const S = build();
    for (std::size_t s : {std::size_t{12}, std::size_t{8}}) {
        std::vector<double> B(S.m, 0.0);
        B.at(s) = 1.0;

        auto const Q  = krylov_basis(S.A, B);
        auto const Ar = compress(S.A, Q);
        auto const k  = Q.size();
        REQUIRE(k == predicted_reachable(s));
        REQUIRE(k < S.m);

        // 1. A V = V A_r, to machine precision.
        double worst = 0.0, scale = 0.0;
        for (std::size_t j = 0; j < k; ++j) {
            auto const AQj = matvec(S.A, Q[j]);
            for (std::size_t p = 0; p < S.m; ++p) {
                double acc = 0.0;
                for (std::size_t i = 0; i < k; ++i) acc += Q[i][p] * Ar[i][j];
                worst = std::max(worst, std::abs(AQj[p] - acc));
                scale = std::max(scale, std::abs(AQj[p]));
            }
        }
        INFO("source ", s, ": reduced to ", k, " of ", S.m,
             " states; worst |AV - V A_r| = ", worst, " (scale ", scale, ")");
        CHECK(worst < 1e-12 * std::max(scale, 1.0));

        // 2. The reduced system reproduces every Markov parameter.
        std::vector<double> Br(k, 0.0);
        for (std::size_t i = 0; i < k; ++i) {
            double acc = 0.0;
            for (std::size_t p = 0; p < S.m; ++p) acc += Q[i][p] * B[p];
            Br[i] = acc;
        }
        auto const full = markov(S.A, B, s, 200);
        std::vector<double> red;
        red.reserve(200);
        auto xr = Br;
        for (std::size_t j = 0; j < 200; ++j) {
            double acc = 0.0;               // C_r x_r, with C = e_s^T
            for (std::size_t i = 0; i < k; ++i) acc += Q[i][s] * xr[i];
            red.push_back(acc);
            xr = matvec(Ar, xr);
        }
        double gap = 0.0, mag = 0.0;
        for (std::size_t j = 0; j < full.size(); ++j) {
            gap = std::max(gap, std::abs(full[j] - red[j]));
            mag = std::max(mag, std::abs(full[j]));
        }
        INFO("source ", s, ": 200 Markov parameters, worst gap ", gap,
             " against magnitude ", mag);
        CHECK(mag > 1e-6);
        CHECK(gap < 1e-9 * mag);
    }
}

TEST_CASE("WL-OP-001C: a symmetric excitation halves what any reduction needs") {
    auto const S = build();
    auto const At = transpose(S.A);

    std::size_t const reach_sym = krylov_dim(S.A, unit(S.m, 12));
    std::size_t const reach_gen = krylov_dim(S.A, unit(S.m, 5));
    std::size_t const obs_sym   = krylov_dim(At,  unit(S.m, 12));

    INFO("symmetric excitation reaches ", reach_sym, " of ", S.m,
         "; generic reaches ", reach_gen, "; symmetric observation sees ",
         obs_sym);

    // Half the achievable dynamics is invisible to a centred interrogation.
    CHECK(reach_sym * 2 == reach_gen + 2);   // 24 vs 46
    CHECK(obs_sym == reach_sym);
    // An exact reduction to the reachable subspace exists here: it is a
    // property of the operator and the excitation, not an approximation.
    CHECK(reach_sym < S.m);
}


TEST_CASE("WL-OP-001C: the HARD source gives a different operator, verified") {
    // Both wavecli source forms are hard: inject_sources_ runs after the
    // stencil and sets u_next(loc) = value, so the source row of A is
    // REPLACED, not added to. A source-free A with B as an additive state
    // kick is a different system, and the earlier cases in this file model
    // that different system. Here the actual one is built and checked
    // against the real stepper.
    auto const g   = make_grid(NCELL);
    auto const med = Medium<1>::uniform(g, Real{1});
    Real const dt  = pick_dt(g, med.max_c());
    auto const A   = extract_A(med, g, dt);
    auto const m   = A.size();
    std::size_t const SRC = 12;

    // A_hard: the source row carries no state dependence at all.
    auto A_hard = A;
    for (std::size_t j = 0; j < m; ++j) A_hard[SRC][j] = 0.0;

    // Verify against the implementation, with a real source attached.
    Real const freq = static_cast<Real>(0.05);
    std::vector<double> x(m, 0.0);
    for (std::size_t i = 0; i < m; ++i)
        x[i] = std::sin(0.7 * static_cast<double>(i) + 0.3);

    auto const n = static_cast<std::size_t>(NCELL);
    FdtdCpuOmp<1> sim(g, med, dt);
    for (std::size_t i = 0; i < n; ++i) {
        sim.current_mut().data()[i]  = static_cast<Real>(x[i]);
        sim.previous_mut().data()[i] = static_cast<Real>(x[n + i]);
    }
    IVec<1> loc{static_cast<Index>(SRC)};
    sim.add_source(std::make_shared<HarmonicSource<1>>(loc, Real{1}, freq));
    sim.step();

    // Predicted: A_hard x + B u, with B = e_SRC and u the injected value at
    // t = dt (the step+1 convention established in 001A).
    auto pred = matvec(A_hard, x);
    double const pi = 3.14159265358979323846;
    double const u_in = std::sin(2.0 * pi * static_cast<double>(freq)
                                 * static_cast<double>(dt));
    pred.at(SRC) += u_in;

    double worst = 0.0, scale = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        double const got = static_cast<double>(sim.current().data()[i]);
        worst = std::max(worst, std::abs(got - pred[i]));
        scale = std::max(scale, std::abs(got));
    }
    // Tolerance follows the precision of the stepper, as in 001A: the
    // comparison is only ever as sharp as the arithmetic that produced the
    // left-hand side.
    double const tol = (sizeof(Real) == 4) ? 1e-6 : 1e-12;
    INFO("hard-source operator vs the real stepper: worst ", worst,
         " against scale ", scale, ", injected ", u_in, ", tol ", tol);
    CHECK(scale > 0.1);
    CHECK(worst < tol * scale);

    // Does the overwrite change the DIMENSION? Two guesses of mine were
    // refuted here in sequence, so this records only what was measured.
    //
    // Guess 1: hard and soft reachable dimensions simply differ. Wrong --
    //          both are 24 at the centre.
    // Guess 2: clamping cell s cuts the interior into independent halves of
    //          s-1 and 23-s cells, giving 2(s-1) + 2(23-s) + 2 = 46 away
    //          from the centre. Wrong -- s = 8 measures 32, not 46.
    //
    // What is actually true, swept over EVERY interior cell: the hard-source
    // operator has the same reachable dimension as the additive-kick one,
    // and both follow the mode-counting law. The operators are genuinely
    // different -- the check above pins A_hard to the stepper at 2e-16 while
    // A_hard != A -- but that difference does not move the dimension at any
    // source position. Worth stating plainly because section 4 is right that
    // the two must not be ASSUMED equal; they turn out to agree on this
    // particular invariant, which is a measurement, not a theorem.
    std::size_t differing = 0;
    for (std::size_t s = 1; s + 1 < static_cast<std::size_t>(NCELL); ++s) {
        auto Ah = A;
        for (std::size_t j = 0; j < m; ++j) Ah[s][j] = 0.0;
        std::size_t const hard = krylov_dim(Ah, unit(m, s));
        std::size_t const soft = krylov_dim(A,  unit(m, s));
        std::size_t const law  = predicted_reachable(s);
        INFO("cell ", s, ": hard ", hard, ", additive ", soft, ", law ", law);
        CHECK(hard == law);
        CHECK(soft == law);
        if (hard != soft) ++differing;
    }
    CHECK(differing == 0);

    // The operators themselves are NOT equal, so the agreement above is a
    // statement about one invariant and not about the systems.
    double diff = 0.0;
    for (std::size_t j = 0; j < m; ++j)
        diff = std::max(diff, std::abs(A[SRC][j] - A_hard[SRC][j]));
    INFO("largest entry difference in the replaced row: ", diff);
    CHECK(diff > 0.1);
}

TEST_CASE("WL-OP-001C: the reduction keeps its contract, and corruption breaks it") {
    // Reproducing the Markov parameters is fitting the data the basis was
    // built from. The contract is that the reduced system answers inputs it
    // has never seen, over horizons longer than anything used to build it.
    auto const S = build();
    std::size_t const SRC = 12, PROBE = 8;

    std::vector<double> B(S.m, 0.0);
    B.at(SRC) = 1.0;
    auto const Q  = krylov_basis(S.A, B);
    auto const Ar = compress(S.A, Q);
    auto const k  = Q.size();
    REQUIRE(k == 24);

    std::vector<double> Br(k, 0.0);
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t p = 0; p < S.m; ++p) Br[i] += Q[i][p] * B[p];

    // An excitation the basis never saw: pseudorandom, broadband, 600 steps.
    std::size_t const STEPS = 600;
    std::vector<double> u(STEPS);
    unsigned long long seed = 20261229ull;
    for (std::size_t t = 0; t < STEPS; ++t) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        u[t] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }

    auto run_full = [&](std::vector<std::vector<double>> const& Amat) {
        std::vector<double> x(S.m, 0.0), y;
        y.reserve(STEPS);
        for (std::size_t t = 0; t < STEPS; ++t) {
            x = matvec(Amat, x);
            x.at(SRC) += u[t];      // same additive convention as B
            y.push_back(x[PROBE]);
        }
        return y;
    };
    auto run_red = [&](std::vector<std::vector<double>> const& Arm) {
        std::vector<double> xr(Arm.size(), 0.0), y;
        y.reserve(STEPS);
        for (std::size_t t = 0; t < STEPS; ++t) {
            xr = matvec(Arm, xr);
            for (std::size_t i = 0; i < Arm.size(); ++i) xr[i] += Br[i] * u[t];
            double acc = 0.0;
            for (std::size_t i = 0; i < Arm.size(); ++i) acc += Q[i][PROBE] * xr[i];
            y.push_back(acc);
        }
        return y;
    };

    auto const yf = run_full(S.A);
    auto const yr = run_red(Ar);
    double gap = 0.0, mag = 0.0;
    for (std::size_t t = 0; t < STEPS; ++t) {
        gap = std::max(gap, std::abs(yf[t] - yr[t]));
        mag = std::max(mag, std::abs(yf[t]));
    }
    INFO("unseen 600-step excitation: ", k, " states vs ", S.m,
         ", worst gap ", gap, " against magnitude ", mag);
    CHECK(mag > 1e-3);
    CHECK(gap < 1e-9 * mag);

    // NEGATIVE CONTROL: corrupt one entry of the reduced operator by one
    // part in 10^8. If this still agreed, the comparison would be measuring
    // nothing.
    auto Ar_bad = Ar;
    Ar_bad.at(3).at(7) += 1e-8;
    auto const yb = run_red(Ar_bad);
    double bad_gap = 0.0;
    for (std::size_t t = 0; t < STEPS; ++t)
        bad_gap = std::max(bad_gap, std::abs(yf[t] - yb[t]));
    INFO("corrupted reduced model: worst gap ", bad_gap, " vs clean ", gap);
    CHECK(bad_gap > 1e3 * std::max(gap, 1e-300));
}

TEST_CASE("WL-OP-001C: a dual certificate answers a resolvent query") {
    // Section 6's route: for q = c^T x with (zI - A) x = b, find w solving
    // (zI - A)^T w = c; then q = w^T b, with no need to reconstruct x. The
    // dual residual is checked, not assumed.
    auto const S = build();
    auto const m = S.m;
    std::vector<double> b(m, 0.0), c(m, 0.0);
    b.at(12) = 1.0;
    c.at(8)  = 1.0;

    double const z = 1.37;          // real, off the unit circle: well posed
    std::vector<std::vector<double>> Mz(m, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j)
            Mz[i][j] = (i == j ? z : 0.0) - S.A[i][j];

    auto gauss = [&](std::vector<std::vector<double>> M,
                     std::vector<double> rhs) {
        auto const n = rhs.size();
        for (std::size_t i = 0; i < n; ++i) M[i].push_back(rhs[i]);
        for (std::size_t col = 0; col < n; ++col) {
            std::size_t piv = col;
            for (std::size_t r = col + 1; r < n; ++r)
                if (std::abs(M[r][col]) > std::abs(M[piv][col])) piv = r;
            std::swap(M[col], M[piv]);
            for (std::size_t r = 0; r < n; ++r) {
                if (r == col) continue;
                double const f = M[r][col] / M[col][col];
                if (f == 0.0) continue;
                for (std::size_t kk = col; kk <= n; ++kk)
                    M[r][kk] -= f * M[col][kk];
            }
        }
        std::vector<double> out(n);
        for (std::size_t i = 0; i < n; ++i) out[i] = M[i][n] / M[i][i];
        return out;
    };

    auto const x = gauss(Mz, b);
    auto const w = gauss(transpose(Mz), c);

    double q_primal = 0.0, q_dual = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        q_primal += c[i] * x[i];
        q_dual   += w[i] * b[i];
    }
    // The dual residual, reported rather than taken on trust.
    auto const chk = matvec(transpose(Mz), w);
    double res = 0.0;
    for (std::size_t i = 0; i < m; ++i)
        res = std::max(res, std::abs(chk[i] - c[i]));

    INFO("primal c^T x = ", q_primal, ", dual w^T b = ", q_dual,
         ", dual residual ", res);
    CHECK(std::abs(q_primal) > 1e-6);
    CHECK(res < 1e-10);
    CHECK(std::abs(q_primal - q_dual) < 1e-10 * std::abs(q_primal));
}

TEST_CASE("WL-OP-001C: export the operator for exact certification") {
    // float64 entries are exact dyadic rationals, so %a loses nothing. The
    // exact-arithmetic rank certificate is computed from this file by
    // bench/op001c_certify.py -- floating point cannot settle the Hankel
    // rank, as the case above records.
    auto const S = build();
    std::FILE* f = std::fopen("wl_op_A.hex", "w");
    // REQUIRE does not tell the optimiser f is non-null; a newer GCC than
    // the one here traces that and rejects the build under -Werror.
    if (f == nullptr) { FAIL("cannot open wl_op_A.hex for writing"); return; }
    std::fprintf(f, "%zu\n", S.m);
    for (std::size_t i = 0; i < S.m; ++i) {
        for (std::size_t j = 0; j < S.m; ++j)
            std::fprintf(f, "%a%c", S.A[i][j], j + 1 == S.m ? '\n' : ' ');
    }
    std::fclose(f);
    CHECK(S.m == 50);
}
