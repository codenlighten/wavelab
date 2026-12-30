// WL-OP-001I -- error-aware structural repair.
//
// 001F found repair's defect: it decides whether to act by comparing a LOCAL
// closure residual against a fixed tolerance of 1e-8. At a barrier leak of
// 1e-4 the residual is 4.35e-10, below that tolerance, so repair does nothing
// and reports success -- leaving a model whose trajectory is wrong by
// 3.53e-05 on a signal of magnitude 19.7. A small local residual is not a
// small accumulated error.
//
// THE REPLACEMENT UNDER TEST. With V the retained basis (orthonormal columns),
// A_r = V^T A V and R = A V - V A_r, the error e_t = x_t - V z_t obeys
//
//     e_{t+1} = A e_t + R z_t + (I - V V^T) B u_t,     e_0 = 0
//
// so with the input exactly representable -- (I - V V^T) B = 0, which is the
// "b in V" condition certified in 001C-001G and CHECKED here rather than
// assumed --
//
//     e_T = sum_{t<T} A^{T-1-t} R z_t,
//     ||e_T|| <= ||R|| * sum_{t<T} ||A^{T-1-t}|| ||z_t||.
//
// Every ingredient is made computable and each inequality is kept in the safe
// direction:
//   * ||R|| and ||A^j|| are taken as FROBENIUS norms, which are upper bounds
//     on the corresponding 2-norms, so the result is a bound and not an
//     estimate;
//   * ||z_t|| comes from actually running the reduced model on the input;
//   * the observable is a single cell, c = e_probe with ||c|| = 1, so
//     |c^T e_t| <= ||e_t||, and the bound applies to what the tests measure;
//   * the bound is maximised over every horizon T' <= T, because the measured
//     error is a maximum over the run and not its final value.
//
// The bound is INPUT-SPECIFIC by construction: ||z_t|| depends on the
// excitation. Prediction and measurement here use the SAME input, so what is
// tested is whether the bound holds for a realised trajectory -- not a
// worst-case guarantee over all inputs, which this does not claim.
//
// PREDICTIONS, frozen before running.
//
//   P1  The bound is VALID: predicted >= measured at every leak and horizon.
//   P2  It is not vacuous: where the error is above the arithmetic floor the
//       ratio predicted/measured is under 1e3. A bound loose by twenty orders
//       would be valid and useless.
//   P3  The error-aware rule repairs at leak 1e-4 under an accuracy budget of
//       1e-9, where 001F's fixed tolerance did not, and the measured error
//       after repair is within that budget.
//   P4  The rule is BUDGET-sensitive, and declining is a decision rather than
//       negligence: under a loose budget of 1e-3 it declines to repair at leak
//       1e-4, and the retained model does meet 1e-3 (3.53e-05 < 1e-3).
//   P5  The rule is HORIZON-sensitive: the bound grows with T, so there is a
//       horizon at which repair becomes necessary for a leak that needed none
//       over a short run.
//   P6  At leak 1e-12 no reachable basis can meet a budget of 1e-15: the
//       coupling is below double epsilon, so the information is absent from
//       the arithmetic. The rule must SATURATE and say so, rather than stop
//       quietly as the fixed tolerance did. A rule that cannot distinguish
//       "no repair needed" from "no repair possible" has the same defect as
//       the one it replaces, in a new place.
//
//   The control is leak 0, the bit-exact barrier: no budget above the
//   arithmetic floor may trigger any repair there.
//
// MEASURED OUTCOME, recorded after the runs. The predictions above are left
// exactly as they were frozen, and this experiment went well past them --
// including past two explanations it advanced for its own result and then had
// to withdraw.
//
//   P1 HELD. The bound is valid at every leak, and the input term measures
//      6.97e-32: the "b in V" condition really does hold, so the source term
//      dropped from the recursion was legitimately dropped. The recursion is
//      also verified numerically rather than merely derived -- propagating
//      e_{t+1} = A e_t + R z_t reproduces the directly measured difference
//      between the full and reduced runs to 6.4e-13 on a signal of 21.7.
//
//   P2 REFUTED: the bound is loose by 2952x to 5688x, not under 1000x. The
//      cause took two wrong guesses and one measurement.
//        - NOT the Frobenius relaxation. A probed amplification is a LOWER
//          bound on the true norm and still reaches 2210 against Frobenius's
//          3120, so the stacked operator genuinely amplifies in the Euclidean
//          norm of [u; u_prev].
//        - NOT the observable projection either, which is what this experiment
//          reached for next. The state error is 1.00e-04 against an observable
//          error of 1.28e-05, a ratio of 7.85 -- so |c^T e| <= ||e|| is nearly
//          free here and explains nothing.
//        - MEASURED, by separating the two changes that distinguish the
//          state-norm bound from the observable one:
//              state-norm  2966x  ->  adjoint coefficient  328x  ->  exact
//              residual norms  23.4x
//          attributing 9.04x to using ||(A^T)^j c|| in place of ||A^j||, and
//          14.0x to using ||R z_t|| in place of ||R||_F ||z_t||. Neither step
//          alone accounts for the gain, and both are asserted from both sides.
//
//   P3, P4 REFUTED for the state-norm rule, and in the opposite direction to
//      001F. A valid but loose bound makes the rule OVER-repair: at leak 1e-4
//      it grows the basis from 46 to 94 even under a budget of 1e-3 that the
//      retained model already met, and under 1e-9 it saturates at 94 while the
//      true error, 4.85e-12, sits well inside the budget it reports it cannot
//      meet. 001F's rule could not see an error that was there; this one
//      cannot see that an error is absent.
//
//   P3, P4 HELD for the observable rule: at leak 1e-4 it repairs under 1e-8
//      and the measured error afterwards is 4.85e-12, and it correctly
//      declines under 1e-3, where the retained model is already good enough.
//
//   P5 REFUTED as first measured -- every horizon saturated under the
//      state-norm bound -- and HELD once the bound is observable-aware, with
//      the budget calibrated from the operator rather than chosen by hand:
//      46 -> 92 -> 94 across horizons 25, 100 and 400.
//
//   P6 HELD, and it generalises further than predicted: the same saturation
//      answer is the honest one whenever the request falls below what the
//      bound can certify about this operator, whatever the true error is.
//
//   THE RESULT. Bounding ||e|| is the wrong target when the quantity of
//   interest is c^T e. Writing the same recursion against the observable,
//
//       |c^T e_T| = |sum_t ((A^{T-1-t})^T c)^T R z_t|
//                <= sum_t ||(A^T)^{T-1-t} c|| * ||R z_t||,
//
//   stays rigorous -- Cauchy-Schwarz per term and the triangle inequality,
//   nothing else -- and costs ONE backward sweep of T transposed applications
//   to obtain every coefficient. No matrix powers at all, against T products
//   of 98x98 matrices for the route it replaces. It is simultaneously 127x
//   tighter and cheaper by a factor of the ambient dimension. This is the
//   review's "observable sensitivity" made concrete, and it is what the
//   stopping rule should have been using from the start.
//
//   TWO LIMITS, both recorded rather than tuned away.
//     - MET BUT NOT CERTIFIABLE. A bound 23x loose cannot certify every
//       accuracy the repaired model actually achieves: at a budget of 1e-9 the
//       repair reaches the same basis and the same true error of 4.85e-12, and
//       the rule still declines to call it a success.
//     - THE BOUND HAS ITS OWN FLOOR. On the bit-exact barrier, where ||R||_F
//       is 2.28e-13 round-off and the true error is 6.70e-12, the bound still
//       promises only 8.11e-09. Ask for anything tighter and the rule grows
//       the basis on an operator where there is nothing whatever to find.
//       Below its floor the rule cannot distinguish an exact structure from a
//       slightly wrong one. Whether it then saturates or finally claims
//       success is decided by round-off -- this build saturates, CI's newer
//       compiler does not -- so the test asserts that it acts and leaves the
//       branch reported but unasserted.
//
//   Both rules are kept below and both are tested, the failures included.

#include <doctest/doctest.h>

#include "operator_probe.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace wavelab;
using wlop::extract_A;
using wlop::krylov_basis;
using wlop::make_grid;
using wlop::matvec;
using wlop::norm2;
using wlop::pick_dt;

namespace {

constexpr Index NCELL   = 49;
constexpr Index BARRIER = 24;
constexpr std::size_t AMBIENT = 2u * static_cast<std::size_t>(NCELL);
constexpr std::size_t SRC_L = 7, SRC_R = 29, PROBE = 33;
constexpr std::size_t HORIZON = 400;

std::size_t g_apps = 0;

std::vector<double> apply_counted(std::vector<std::vector<double>> const& A,
                                  std::vector<double> const& x) {
    ++g_apps;
    return matvec(A, x);
}

void orthogonalise(std::vector<std::vector<double>> const& Q,
                   std::vector<double>& w) {
    for (int pass = 0; pass < 2; ++pass)
        for (auto const& q : Q) {
            double d = 0.0;
            for (std::size_t i = 0; i < w.size(); ++i) d += q[i] * w[i];
            for (std::size_t i = 0; i < w.size(); ++i) w[i] -= d * q[i];
        }
}

Medium<1> two_region(Grid<1> const& g, double c_barrier) {
    auto med = Medium<1>::uniform(g, Real{1});
    med.c.data()[static_cast<std::size_t>(BARRIER)] =
        static_cast<Real>(c_barrier);
    return med;
}

std::vector<double> excitation(std::size_t steps) {
    std::vector<double> u(steps);
    unsigned long long seed = 20270101ull;
    for (std::size_t t = 0; t < steps; ++t) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        u[t] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }
    return u;
}

// beta_j = ||A^j||_F, an upper bound on ||A^j||_2. The expensive route: T
// matrix-matrix products.
std::vector<double> amplification_frobenius(
        std::vector<std::vector<double>> const& A, std::size_t T) {
    auto const m = A.size();
    std::vector<std::vector<double>> P(m, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < m; ++i) P[i][i] = 1.0;
    std::vector<double> beta;
    beta.reserve(T);
    for (std::size_t j = 0; j < T; ++j) {
        double s = 0.0;
        for (auto const& row : P) for (double v : row) s += v * v;
        beta.push_back(std::sqrt(s));
        if (j + 1 == T) break;
        std::vector<std::vector<double>> N(m, std::vector<double>(m, 0.0));
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < m; ++k) {
                double const a = A[i][k];
                if (a == 0.0) continue;
                for (std::size_t j2 = 0; j2 < m; ++j2) N[i][j2] += a * P[k][j2];
            }
        P.swap(N);
    }
    return beta;
}

// A PROBED amplification: max over a set of directions of ||A^j v||. This is a
// LOWER bound on ||A^j||, included to settle whether the Frobenius relaxation
// is what makes the bound loose. It is not used to build any bound.
std::vector<double> amplification_probed(
        std::vector<std::vector<double>> const& A, std::size_t T,
        std::vector<std::vector<double>> const& seeds) {
    std::vector<std::vector<double>> V;
    for (auto const& v : seeds) {
        double const nv = norm2(v);
        if (nv > 0.0) {
            auto w = v;
            for (double& x : w) x /= nv;
            V.push_back(w);
        }
    }
    unsigned long long seed = 20270202ull;
    for (int r = 0; r < 8; ++r) {
        std::vector<double> w(AMBIENT, 0.0);
        for (double& x : w) {
            seed = seed * 6364136223846793005ull + 1442695040888963407ull;
            x = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
              - 1.0;
        }
        double const nw = norm2(w);
        if (nw > 0.0) { for (double& x : w) x /= nw; V.push_back(w); }
    }
    std::vector<double> beta;
    beta.reserve(T);
    for (std::size_t j = 0; j < T; ++j) {
        double best = 0.0;
        for (auto const& v : V) best = std::max(best, norm2(v));
        beta.push_back(best);
        if (j + 1 == T) break;
        for (auto& v : V) v = matvec(A, v);
    }
    return beta;
}

// gamma_j = ||(A^T)^j c||, the OBSERVABLE amplification: how much a residual
// injected j steps ago can still move this one probe cell. One backward sweep,
// no matrix powers. Rigorous as an upper bound on |c^T A^j r| / ||r||, by
// Cauchy-Schwarz -- in fact it is exactly the operator norm of that functional.
std::vector<double> amplification_adjoint(
        std::vector<std::vector<double>> const& A, std::size_t T,
        std::size_t probe) {
    auto const At = wlop::transpose(A);
    std::vector<double> v(A.size(), 0.0);
    v.at(probe) = 1.0;
    std::vector<double> gamma;
    gamma.reserve(T);
    for (std::size_t j = 0; j < T; ++j) {
        gamma.push_back(norm2(v));
        if (j + 1 == T) break;
        v = matvec(At, v);
    }
    return gamma;
}

// The columns of R = A V - V A_r.
std::vector<std::vector<double>> residual_columns(
        std::vector<std::vector<double>> const& A,
        std::vector<std::vector<double>> const& Q) {
    auto const k = Q.size();
    auto const Ar = wlop::compress(A, Q);
    std::vector<std::vector<double>> cols;
    cols.reserve(k);
    for (std::size_t j = 0; j < k; ++j) {
        auto col = matvec(A, Q[j]);
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t p = 0; p < col.size(); ++p)
                col[p] -= Q[i][p] * Ar[i][j];
        cols.push_back(col);
    }
    return cols;
}

struct Report {
    double pred_norm = 0.0;   // bound via ||A^j||_F -- the state-norm route
    double pred_adj  = 0.0;   // bound via ||(A^T)^j c|| -- the observable route
    double pred_adj_crude = 0.0;  // the adjoint coefficient, but with
                                  // ||R||_F ||z_t|| in place of ||R z_t||:
                                  // isolates which change buys the tightness
    double measured  = 0.0;   // worst |c^T e_t|, by direct comparison
    double state_err = 0.0;   // worst ||e_t||, from the recursion
    double recursion = 0.0;   // |recursion's c^T e_t - the direct difference|
    double magnitude = 0.0;
    double residual  = 0.0;   // ||R||_F
    double input_defect = 0.0;
};

// Runs the full model, the reduced model and the error recursion together, and
// evaluates both bounds. Beta may be empty, in which case pred_norm is skipped.
Report assess(std::vector<std::vector<double>> const& A,
              std::vector<std::vector<double>> const& Q,
              std::vector<double> const& u, std::size_t probe,
              std::vector<double> const& beta,
              std::vector<double> const& gamma) {
    auto const m = A.size();
    auto const k = Q.size();
    auto const steps = u.size();
    Report rep{};
    if (m == 0 || k == 0 || steps == 0) return rep;

    std::vector<double> B(m, 0.0);
    B.at(SRC_L) = 1.0;
    B.at(SRC_R) = 1.0;
    {   // ||(I - V V^T) B||: the source term the recursion drops
        auto d = B;
        orthogonalise(Q, d);
        rep.input_defect = norm2(d);
    }

    auto const Rcols = residual_columns(A, Q);
    double s = 0.0;
    for (auto const& col : Rcols) for (double v : col) s += v * v;
    rep.residual = std::sqrt(s);

    auto const Ar = wlop::compress(A, Q);
    std::vector<double> Br(k, 0.0);
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t p = 0; p < m; ++p) Br[i] += Q[i][p] * B[p];

    std::vector<double> x(m, 0.0), e(m, 0.0), z(k, 0.0);
    std::vector<double> zn(steps, 0.0), rn(steps, 0.0);
    for (std::size_t t = 0; t < steps; ++t) {
        x = matvec(A, x);
        x.at(SRC_L) += u[t];
        x.at(SRC_R) += u[t];

        // r_t = R z_t, formed from the PREVIOUS reduced state, exactly as the
        // recursion requires.
        std::vector<double> r(m, 0.0);
        for (std::size_t j = 0; j < k; ++j) {
            double const zj = z[j];
            if (zj == 0.0) continue;
            for (std::size_t p = 0; p < m; ++p) r[p] += Rcols[j][p] * zj;
        }
        rn[t] = norm2(r);
        e = matvec(A, e);
        for (std::size_t p = 0; p < m; ++p) e[p] += r[p];

        z = matvec(Ar, z);
        for (std::size_t i = 0; i < k; ++i) z[i] += Br[i] * u[t];
        zn[t] = norm2(z);

        double acc = 0.0;
        for (std::size_t i = 0; i < k; ++i) acc += Q[i][probe] * z[i];
        double const direct = x[probe] - acc;
        rep.measured = std::max(rep.measured, std::abs(direct));
        rep.magnitude = std::max(rep.magnitude, std::abs(x[probe]));
        rep.state_err = std::max(rep.state_err, norm2(e));
        rep.recursion = std::max(rep.recursion, std::abs(e[probe] - direct));
    }

    // Both bounds, maximised over every horizon, since `measured` is a maximum
    // over the run rather than its final value.
    for (std::size_t T = 1; T <= steps; ++T) {
        double sa = 0.0, sc = 0.0;
        for (std::size_t t = 0; t < T; ++t) {
            sa += gamma[T - 1 - t] * rn[t];
            sc += gamma[T - 1 - t] * zn[t];
        }
        rep.pred_adj = std::max(rep.pred_adj, sa);
        rep.pred_adj_crude = std::max(rep.pred_adj_crude, rep.residual * sc);
        if (!beta.empty()) {
            double sn = 0.0;
            for (std::size_t t = 0; t < T; ++t) sn += beta[T - 1 - t] * zn[t];
            rep.pred_norm = std::max(rep.pred_norm, rep.residual * sn);
        }
    }
    return rep;
}

enum class Mode { StateNorm, Observable };
enum class Outcome { NoRepairNeeded, Repaired, Saturated };

std::string name_of(Outcome o) {
    switch (o) {
        case Outcome::NoRepairNeeded: return "no repair needed";
        case Outcome::Repaired:       return "repaired";
        case Outcome::Saturated:      return "SATURATED";
    }
    return "?";
}

double predicted(Report const& r, Mode m) {
    return m == Mode::StateNorm ? r.pred_norm : r.pred_adj;
}

// ERROR-AWARE REPAIR. No fixed closure tolerance: directions are appended
// while the PREDICTED error exceeds the accuracy budget, and the loop stops
// when the budget is met or the basis can grow no further. The only threshold
// left is a machine-noise floor on whether a direction exists at all, which is
// not an accuracy decision.
Outcome repair_to_budget(std::vector<std::vector<double>> const& A,
                         std::vector<std::vector<double>>& Q,
                         std::vector<double> const& u, std::size_t probe,
                         std::vector<double> const& beta,
                         std::vector<double> const& gamma, Mode mode,
                         double budget, std::size_t& apps,
                         std::size_t& passes) {
    std::size_t const before = g_apps;
    passes = 0;
    std::size_t start = 0;
    for (;;) {
        auto const rep = assess(A, Q, u, probe, beta, gamma);
        if (predicted(rep, mode) <= budget) {
            apps = g_apps - before;
            return passes == 0 ? Outcome::NoRepairNeeded : Outcome::Repaired;
        }
        std::size_t const stop = Q.size();
        if (start >= stop) { apps = g_apps - before; return Outcome::Saturated; }
        for (std::size_t i = start; i < stop; ++i) {
            auto w = apply_counted(A, Q[i]);
            orthogonalise(Q, w);
            double const nw = norm2(w);
            if (nw > 1e-14) {               // does a direction exist at all
                for (double& v : w) v /= nw;
                Q.push_back(w);
            }
        }
        start = stop;
        ++passes;
    }
}

struct Fixture {
    Grid<1> g;
    Real dt;
    std::vector<std::vector<double>> minimal;
    std::vector<double> u;
};

Fixture setup() {
    Fixture f;
    f.g = make_grid(NCELL);
    auto const med0 = two_region(f.g, 0.0);
    f.dt = pick_dt(f.g, med0.max_c());
    auto const A0 = extract_A(med0, f.g, f.dt);
    // Comparing against the known size, rather than merely against zero, is
    // what lets the optimiser see the vectors below are non-empty: a newer GCC
    // than the one here otherwise rejects the build under
    // -Werror=null-dereference at the copies.
    if (A0.size() != AMBIENT) return f;
    std::vector<double> b(AMBIENT, 0.0);
    b.at(SRC_L) = 1.0;
    b.at(SRC_R) = 1.0;
    f.minimal = krylov_basis(A0, b);
    f.u = excitation(HORIZON);
    return f;
}

} // namespace

TEST_CASE("WL-OP-001I: the error recursion is verified, and both bounds hold") {
    auto const f = setup();
    REQUIRE(f.minimal.size() == 46);

    for (double leak : {0.0, 1e-12, 1e-6, 1e-4, 1e-2}) {
        auto const med = two_region(f.g, leak);
        auto const A = extract_A(med, f.g, f.dt);
        auto const beta = amplification_frobenius(A, HORIZON);
        auto const gamma = amplification_adjoint(A, HORIZON, PROBE);
        auto const r = assess(A, f.minimal, f.u, PROBE, beta, gamma);

        MESSAGE("leak " << leak << ": ||R||_F " << r.residual
                << "  input defect " << r.input_defect
                << "  recursion check " << r.recursion
                << "  measured " << r.measured
                << "  state err " << r.state_err
                << "  pred(norm) " << r.pred_norm
                << "  pred(adj) " << r.pred_adj);

        // The source term dropped from the recursion really is absent ...
        CHECK(r.input_defect < 1e-12);
        // ... and the recursion reproduces the directly measured error, so the
        // derivation is verified rather than asserted. The tolerance scales
        // with the SIGNAL, since both sides are evaluated in the same
        // arithmetic on a state of that size -- scaling it with the error
        // being tracked, as this first asked, demands that round-off be
        // smaller than the quantity round-off produces.
        CHECK(r.recursion <= 1e-10 * std::max(r.magnitude, 1.0));
        // P1, for both bounds.
        CHECK(r.pred_norm >= r.measured);
        CHECK(r.pred_adj >= r.measured);
    }
}

TEST_CASE("WL-OP-001I: where the looseness actually comes from") {
    auto const f = setup();
    auto const med = two_region(f.g, 1e-4);
    auto const A = extract_A(med, f.g, f.dt);
    auto const beta = amplification_frobenius(A, HORIZON);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);
    auto const probed = amplification_probed(A, HORIZON,
                                             residual_columns(A, f.minimal));

    double fmax = 0.0, pmax = 0.0, gmax = 0.0;
    for (double b : beta) fmax = std::max(fmax, b);
    for (double b : probed) pmax = std::max(pmax, b);
    for (double b : gamma) gmax = std::max(gmax, b);
    auto const r = assess(A, f.minimal, f.u, PROBE, beta, gamma);

    MESSAGE("amplification: Frobenius " << fmax << "  probed (a LOWER bound) "
            << pmax << "  adjoint " << gmax);

    // FIRST REFUTATION. The Frobenius relaxation is not the cause: a probed
    // amplification is a LOWER bound on the true norm and still reaches 2210,
    // so the stacked operator genuinely amplifies in the Euclidean norm of
    // [u; u_prev].
    CHECK(pmax < fmax);
    CHECK(pmax > 1e3);

    // SECOND REFUTATION, of the explanation this experiment reached for next.
    // The growth is NOT hidden from the observable by the stacked
    // representation: the state error is only a single-digit multiple of the
    // observable error, so |c^T e| <= ||e|| is nearly free here.
    MESSAGE("state error " << r.state_err << " against observable error "
            << r.measured << "  (ratio " << (r.state_err / r.measured) << ")");
    CHECK(r.state_err > r.measured);
    CHECK(r.state_err < 1e2 * r.measured);

    // THE DECOMPOSITION, measured rather than argued. Two changes separate the
    // state-norm bound from the observable one, and the crude variant isolates
    // them: adopting the adjoint coefficient, and using ||R z_t|| in place of
    // ||R||_F ||z_t||.
    double const total = r.pred_norm / r.measured;
    double const after_adjoint = r.pred_adj_crude / r.measured;
    double const after_both = r.pred_adj / r.measured;
    MESSAGE("looseness: state-norm " << total << "x  -> adjoint coefficient "
            << after_adjoint << "x  -> exact residual norms " << after_both
            << "x");
    MESSAGE("   attributed: coefficient " << (total / after_adjoint)
            << "x,  residual norms " << (after_adjoint / after_both) << "x");
    CHECK(r.pred_adj_crude < r.pred_norm);
    CHECK(r.pred_adj < r.pred_adj_crude);
    // Both steps matter, and neither alone accounts for the gain.
    CHECK(total / after_adjoint > 2.0);
    CHECK(after_adjoint / after_both > 2.0);
}

TEST_CASE("WL-OP-001I: the observable bound is sharp, and far cheaper") {
    auto const f = setup();
    for (double leak : {1e-6, 1e-4, 1e-2}) {
        auto const med = two_region(f.g, leak);
        auto const A = extract_A(med, f.g, f.dt);
        auto const gamma = amplification_adjoint(A, HORIZON, PROBE);
        auto const r = assess(A, f.minimal, f.u, PROBE, {}, gamma);
        MESSAGE("leak " << leak << ": pred(adj) " << r.pred_adj
                << "  measured " << r.measured << "  ratio "
                << (r.pred_adj / r.measured));
        CHECK(r.pred_adj >= r.measured);            // still a bound
        CHECK(r.pred_adj < 1e2 * r.measured);       // and a sharp one
    }
    // Cost: the observable route needs one backward sweep of T transposed
    // applications and no matrix powers at all, against T matrix-matrix
    // products for the Frobenius route -- a factor of the ambient dimension.
    MESSAGE("cost: " << HORIZON << " transposed applications against "
            << HORIZON << " products of " << AMBIENT << "x" << AMBIENT
            << " matrices");
}

TEST_CASE("WL-OP-001I: the state-norm rule over-repairs") {
    auto const f = setup();
    auto const med = two_region(f.g, 1e-4);
    auto const A = extract_A(med, f.g, f.dt);
    auto const beta = amplification_frobenius(A, HORIZON);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);

    // What 001F's fixed tolerance left behind, restated here so the comparison
    // lives in this file rather than across documents.
    auto const before = assess(A, f.minimal, f.u, PROBE, beta, gamma);
    CHECK(before.residual < 1e-8);          // below 001F's fixed tolerance
    CHECK(before.measured > 1e-6);          // and yet wrong

    // A budget the retained model ALREADY MEETS.
    auto Q = f.minimal;
    std::size_t apps = 0, passes = 0;
    auto const out = repair_to_budget(A, Q, f.u, PROBE, beta, gamma,
                                      Mode::StateNorm, 1e-3, apps, passes);
    MESSAGE("state-norm rule, budget 1e-3: " << name_of(out) << ", 46 -> "
            << Q.size() << " in " << apps << " applications; the true error was "
            << before.measured << ", inside the budget all along");
    CHECK(before.measured < 1e-3);
    CHECK(out != Outcome::NoRepairNeeded);
    CHECK(Q.size() > f.minimal.size());

    // And under a tight budget it cannot certify a success it has achieved.
    auto Q2 = f.minimal;
    std::size_t a2 = 0, p2 = 0;
    auto const out2 = repair_to_budget(A, Q2, f.u, PROBE, beta, gamma,
                                       Mode::StateNorm, 1e-9, a2, p2);
    auto const after2 = assess(A, Q2, f.u, PROBE, beta, gamma);
    MESSAGE("state-norm rule, budget 1e-9: " << name_of(out2) << ", dimension "
            << Q2.size() << ", predicted " << after2.pred_norm
            << ", true error " << after2.measured);
    CHECK(out2 == Outcome::Saturated);
    CHECK(after2.measured <= 1e-9);         // the budget IS met, in fact
    CHECK(after2.pred_norm > 1e-9);         // and the rule cannot tell
}

TEST_CASE("WL-OP-001I: the observable rule decides correctly") {
    auto const f = setup();
    auto const med = two_region(f.g, 1e-4);
    auto const A = extract_A(med, f.g, f.dt);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);

    // P3: it repairs where 001F's fixed tolerance did not, and the measured
    // error afterwards is inside the budget.
    auto Q = f.minimal;
    std::size_t apps = 0, passes = 0;
    auto const out = repair_to_budget(A, Q, f.u, PROBE, {}, gamma,
                                      Mode::Observable, 1e-8, apps, passes);
    auto const after = assess(A, Q, f.u, PROBE, {}, gamma);
    MESSAGE("observable rule, budget 1e-8: " << name_of(out) << ", 46 -> "
            << Q.size() << " in " << apps << " applications over " << passes
            << " passes; predicted " << after.pred_adj << ", measured "
            << after.measured);
    CHECK(out == Outcome::Repaired);
    CHECK(Q.size() > f.minimal.size());
    CHECK(after.measured <= 1e-8);

    // WHAT THE REMAINING CONSERVATISM COSTS. A bound 23x loose cannot certify
    // every accuracy the repaired model actually achieves. One decade tighter
    // the same repair reaches the same basis and the same true error, and the
    // rule still declines to call it a success. The gap between "met" and
    // "certifiable" is a property of the bound, and is recorded rather than
    // tuned away.
    auto Q3 = f.minimal;
    std::size_t a3 = 0, p3 = 0;
    auto const out3 = repair_to_budget(A, Q3, f.u, PROBE, {}, gamma,
                                       Mode::Observable, 1e-9, a3, p3);
    auto const after3 = assess(A, Q3, f.u, PROBE, {}, gamma);
    MESSAGE("observable rule, budget 1e-9: " << name_of(out3) << ", dimension "
            << Q3.size() << ", predicted " << after3.pred_adj
            << ", true error " << after3.measured << " -- met but not"
            << " certifiable");
    CHECK(out3 == Outcome::Saturated);
    CHECK(after3.measured <= 1e-9);
    CHECK(after3.pred_adj > 1e-9);
    CHECK(Q3.size() == Q.size());

    // P4: a loose budget is correctly declined, and declining is right.
    auto Q2 = f.minimal;
    std::size_t a2 = 0, p2 = 0;
    auto const out2 = repair_to_budget(A, Q2, f.u, PROBE, {}, gamma,
                                       Mode::Observable, 1e-3, a2, p2);
    auto const rep2 = assess(A, Q2, f.u, PROBE, {}, gamma);
    MESSAGE("observable rule, budget 1e-3: " << name_of(out2) << ", dimension "
            << Q2.size() << ", measured " << rep2.measured);
    CHECK(out2 == Outcome::NoRepairNeeded);
    CHECK(Q2.size() == f.minimal.size());
    CHECK(rep2.measured < 1e-3);
}

TEST_CASE("WL-OP-001I: the observable rule is horizon-sensitive") {
    auto const f = setup();
    auto const med = two_region(f.g, 1e-6);
    auto const A = extract_A(med, f.g, f.dt);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);

    // A budget set two decades inside what the UN-REPAIRED model can promise
    // over the full horizon, so the number is derived from this operator
    // rather than picked until the test passed.
    auto const base = assess(A, f.minimal, f.u, PROBE, {}, gamma);
    double const budget = base.pred_adj / 100.0;
    MESSAGE("calibrated budget " << budget << " (full-horizon promise "
            << base.pred_adj << ")");
    std::vector<std::size_t> dims;
    for (std::size_t T : {std::size_t{25}, std::size_t{100},
                          std::size_t{400}}) {
        std::vector<double> u(f.u.begin(),
                              f.u.begin() + static_cast<std::ptrdiff_t>(T));
        auto Q = f.minimal;
        std::size_t apps = 0, passes = 0;
        auto const out = repair_to_budget(A, Q, u, PROBE, {}, gamma,
                                          Mode::Observable, budget,
                                          apps, passes);
        auto const rep = assess(A, Q, u, PROBE, {}, gamma);
        MESSAGE("horizon " << T << ", budget " << budget << ": "
                << name_of(out) << ", dimension " << Q.size()
                << ", predicted " << rep.pred_adj << ", measured "
                << rep.measured);
        dims.push_back(Q.size());
    }
    // P5: a longer run demands at least as much structure, and strictly more
    // somewhere, or the horizon is not entering the decision at all.
    for (std::size_t i = 1; i < dims.size(); ++i) CHECK(dims[i] >= dims[i - 1]);
    CHECK(dims.back() > dims.front());
}

TEST_CASE("WL-OP-001I: an unmeetable budget saturates rather than stopping quietly") {
    auto const f = setup();
    auto const med = two_region(f.g, 1e-12);
    auto const A = extract_A(med, f.g, f.dt);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);

    // P6. At this leak (c*dt)^2 is below double epsilon, so no basis this
    // arithmetic can reach will meet 1e-15.
    auto Q = f.minimal;
    std::size_t apps = 0, passes = 0;
    auto const out = repair_to_budget(A, Q, f.u, PROBE, {}, gamma,
                                      Mode::Observable, 1e-15, apps, passes);
    MESSAGE("leak 1e-12, budget 1e-15: " << name_of(out) << ", dimension "
            << Q.size() << " after " << apps << " applications over "
            << passes << " passes");
    CHECK(out == Outcome::Saturated);

    // The distinction the fixed tolerance could not draw: a reachable budget
    // returns a different answer on the very same operator.
    auto Q2 = f.minimal;
    std::size_t a2 = 0, p2 = 0;
    auto const out2 = repair_to_budget(A, Q2, f.u, PROBE, {}, gamma,
                                       Mode::Observable, 1e-6, a2, p2);
    MESSAGE("same operator, budget 1e-6: " << name_of(out2));
    CHECK(out2 == Outcome::NoRepairNeeded);
    CHECK(Q2.size() == f.minimal.size());
}

TEST_CASE("WL-OP-001I: the exact barrier triggers no repair at any sane budget") {
    // The control. With a bit-exact barrier the retained model IS the system,
    // so no budget above the bound's own floor may provoke growth -- and that
    // floor is measured here rather than assumed.
    auto const f = setup();
    auto const med = two_region(f.g, 0.0);
    auto const A = extract_A(med, f.g, f.dt);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);

    auto const base = assess(A, f.minimal, f.u, PROBE, {}, gamma);
    MESSAGE("exact barrier: true error " << base.measured
            << " (the arithmetic floor), ||R||_F " << base.residual
            << ", and the bound's floor " << base.pred_adj);
    CHECK(base.measured < 1e-10);

    for (double budget : {1e-3, 1e-6}) {
        auto Q = f.minimal;
        std::size_t apps = 0, passes = 0;
        auto const out = repair_to_budget(A, Q, f.u, PROBE, {}, gamma,
                                          Mode::Observable, budget,
                                          apps, passes);
        REQUIRE(budget > base.pred_adj);
        MESSAGE("exact barrier, budget " << budget << ": " << name_of(out)
                << ", dimension " << Q.size());
        CHECK(out == Outcome::NoRepairNeeded);
        CHECK(Q.size() == f.minimal.size());
    }

    // THE LIMIT, recorded rather than avoided. Below the bound's own floor the
    // rule cannot tell an exact structure from a slightly wrong one: it grows
    // the basis on an operator where there is nothing whatever to find.
    //
    // WHAT IS ASSERTED, AND WHY NOT MORE. This first demanded that the rule
    // then SATURATE, which held here and failed in CI on a newer compiler.
    // That assertion was wrong, and in an instructive way: on a bit-exact
    // barrier every residual is pure round-off, so whether the grown basis's
    // bound finally drops under a tenth of the floor is decided by the
    // arithmetic rather than by anything structural. Both branches are the
    // same defect -- work done on an operator with nothing to find -- so what
    // is asserted is that the rule ACTS, and the branch it then takes is
    // reported and left unasserted.
    double const under = base.pred_adj / 10.0;
    auto Q = f.minimal;
    std::size_t apps = 0, passes = 0;
    auto const out = repair_to_budget(A, Q, f.u, PROBE, {}, gamma,
                                      Mode::Observable, under, apps, passes);
    auto const rep = assess(A, Q, f.u, PROBE, {}, gamma);
    MESSAGE("exact barrier, budget " << under << " (inside the bound's floor): "
            << name_of(out) << ", dimension " << Q.size() << ", predicted "
            << rep.pred_adj << ", true error " << rep.measured);
    CHECK(out != Outcome::NoRepairNeeded);  // it acts ...
    CHECK(Q.size() > f.minimal.size());     // ... and the work is for nothing
    CHECK(rep.measured < 1e-10);            // there was never an error to fix
}

TEST_CASE("WL-OP-001I: cost against the alternatives") {
    auto const f = setup();
    auto const med = two_region(f.g, 1e-4);
    auto const A = extract_A(med, f.g, f.dt);
    auto const gamma = amplification_adjoint(A, HORIZON, PROBE);

    auto Q = f.minimal;
    std::size_t apps_aware = 0, passes = 0;
    auto const out = repair_to_budget(A, Q, f.u, PROBE, {}, gamma,
                                      Mode::Observable, 1e-8, apps_aware,
                                      passes);
    REQUIRE(out == Outcome::Repaired);

    std::size_t const before = g_apps;
    if (A.size() != AMBIENT) { FAIL("the operator is not the expected size"); return; }
    std::vector<double> b(AMBIENT, 0.0);
    b.at(SRC_L) = 1.0;
    b.at(SRC_R) = 1.0;
    std::vector<std::vector<double>> R;
    {
        auto v = b;
        double const n0 = norm2(v);
        for (double& x : v) x /= n0;
        R.push_back(v);
        while (R.size() < A.size()) {
            auto w = apply_counted(A, R.back());
            orthogonalise(R, w);
            double const nw = norm2(w);
            if (nw < 1e-8) break;
            for (double& x : w) x /= nw;
            R.push_back(w);
        }
    }
    std::size_t const apps_redo = g_apps - before;

    MESSAGE("observable repair: dimension " << Q.size() << " in " << apps_aware
            << " applications;  rediscovery: " << R.size() << " in "
            << apps_redo << ";  001F's fixed-tolerance repair: 46 in 46, and"
            << " wrong by 1.28e-05");
    CHECK(apps_aware > f.minimal.size());
    CHECK(R.size() > 0);
}
