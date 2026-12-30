// WL-OP-001F -- incremental repair of a certified reduction under a new
// interaction.
//
// 001E composed two independently certified reductions of two regions
// separated by a bit-exact barrier. This asks the next question: when a NEW
// INTERACTION appears -- the barrier starts to leak -- can the existing
// reduction be REPAIRED incrementally, by extending its basis until the new
// operator closes on it, instead of being rediscovered from nothing? And does
// repair cost less than rediscovery?
//
// REPAIR, as implemented here, is block Arnoldi seeded with the whole old
// basis: apply A to every basis vector, orthogonalise, append whatever
// survives the tolerance, and repeat until nothing new appears. That is the
// cheapest construction that can restore invariance while keeping the old
// basis, and it is the one the roadmap's "incremental repair rather than
// rediscovery" describes.
//
// COST is counted, not estimated: every application of the operator to a
// vector increments a counter, for repair and for rediscovery alike, so the
// comparison is in the same unit rather than in wall time on a shared machine.
//
// PREDICTIONS, frozen before running.
//
//   P1  Repair always restores validity. Every repaired basis is invariant to
//       < 1e-12 * scale and reproduces the full operator's output on a
//       400-step excitation it never saw to < 1e-9 * magnitude.
//   P2  Repair from the 92-dimensional COMPOSED basis of 001E closes ABOVE
//       84, the exact reachable dimension certified in 001E. Composition's
//       non-minimality is inherited by repair and not cured by it: repair
//       cannot shrink what it starts from.
//   P3  Repair from the 46-dimensional MINIMAL basis closes at 84, the exact
//       dimension -- the old basis sits inside the new reachable space.
//   P4  THE DEFLATING ONE. Repair is NOT asymptotically cheaper than
//       rediscovery. Verifying invariance already costs one operator
//       application per basis vector, so repair costs at least dim(Q), while
//       rediscovery costs about the final dimension. For the composed basis
//       the ratio is therefore above 1: repair is more expensive than
//       starting again.
//   P5  Repair applied repeatedly along a sequence of interactions is
//       monotone non-decreasing in dimension and ends at or above what a
//       single rediscovery finds at the last stage. Incrementality
//       accumulates dimension it can never give back.
//   P6  The rediscovered space is contained in the repaired space. Repair
//       over-covers rather than mis-covers: it is wasteful, not wrong.
//
//   P1 and P6 are the controls. Without them "repair is expensive" would be
//   uninteresting, because a cheap repair that produced a wrong answer would
//   be worthless anyway.
//
// A WARNING THIS FILE MUST CARRY. 001E found that floating-point Arnoldi can
// over-state a dimension as well as under-state it, by ten dimensions, once
// round-off clears the breakdown tolerance. Every dimension reported here is
// measured by the same means and inherits that doubt. The exact anchors are
// the 46 and the 84 certified over Q in 001E, for the same operators; the
// repaired dimensions are compared against those, and are not themselves
// exactly certified. Where a claim needs exactness it says so.
//
// MEASURED OUTCOME, recorded after the run. The predictions above are left
// exactly as they were frozen. THREE OF THEM ARE WRONG, and the experiment is
// more interesting for it.
//
//   P1 REFUTED. Repair does not always restore validity. At delta = 1e-4 it
//      adds no dimensions at all and reports itself finished, leaving a model
//      whose output is wrong by 3.53e-05 on a signal of magnitude 19.7 --
//      1.8e-6 relative -- and whose escape, 4.35e-10, is not invariance by any
//      reading. Repair cannot see an interaction whose effect sits below its
//      own breakdown tolerance of 1e-8, and it does not report that it cannot.
//
//   P3 REFUTED. Repair from the minimal basis does not land on 84 at
//      delta = 1e-4; it stays at 46, for the reason above.
//
//   P4 REFUTED, and in the opposite direction. Repair is CHEAPER than
//      rediscovery, not dearer: 46 or 92 applications against 94, and 214
//      against 272 over the three-stage sequence. But the cheapness at
//      delta = 1e-4 is bought entirely by stopping early and getting the wrong
//      answer, so it is not a saving.
//
//   P2 HELD, in the regime where repair acts: from the 92-dimensional
//      composed basis it closes above 84 and can never shrink.
//   P5 HELD: 46 -> 46 -> 84 -> 84, monotone.
//   P6 REFUTED as written and confirmed inverted: the rediscovered space is
//      not inside the repaired one, the repaired space is inside the
//      REDISCOVERED one. Rediscovery over-covers.
//
//   THE RESULT WORTH HAVING, which no prediction anticipated: once the
//   interaction is large enough to see (delta = 1e-2), repair lands on 84 --
//   the dimension certified over Q in 001E -- while rediscovery from the input
//   alone reports 94. Seeding with the old basis suppresses the round-off
//   directions that rediscovery mistakes for structure. Incremental repair is
//   not merely cheaper here; it is more accurate than starting again.
//
//   So repair has two regimes and no way of telling which it is in: below its
//   tolerance it silently under-repairs, above it, it outperforms
//   rediscovery. The assertions below pin both, including the failure.

#include <doctest/doctest.h>

#include "operator_probe.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

using namespace wavelab;
using wlop::compress;
using wlop::extract_A;
using wlop::krylov_basis;
using wlop::make_grid;
using wlop::norm2;
using wlop::pick_dt;

namespace {

constexpr Index NCELL   = 49;
constexpr Index BARRIER = 24;
constexpr Index SUBCELL = 25;
constexpr std::size_t OFF_L = 7;
constexpr std::size_t OFF_R = 5;

// Exact dimensions certified over Q in WL-OP-001E, for these same operators.
constexpr std::size_t EXACT_BARRIER = 46;   // delta = 0, two driven cells
constexpr std::size_t EXACT_LEAKY   = 84;   // delta > 0, two driven cells

// Every application of the operator to a vector passes through here.
std::size_t g_apps = 0;

std::vector<double> apply_counted(std::vector<std::vector<double>> const& A,
                                  std::vector<double> const& x) {
    ++g_apps;
    std::vector<double> y(A.size(), 0.0);
    for (std::size_t i = 0; i < A.size(); ++i) {
        double s = 0.0;
        for (std::size_t j = 0; j < x.size(); ++j) s += A[i][j] * x[j];
        y[i] = s;
    }
    return y;
}

void orthogonalise(std::vector<std::vector<double>> const& Q,
                   std::vector<double>& w) {
    for (int pass = 0; pass < 2; ++pass) {      // twice, against cancellation
        for (auto const& q : Q) {
            double d = 0.0;
            for (std::size_t i = 0; i < w.size(); ++i) d += q[i] * w[i];
            for (std::size_t i = 0; i < w.size(); ++i) w[i] -= d * q[i];
        }
    }
}

std::vector<double> unit(std::size_t m, std::size_t i) {
    std::vector<double> v(m, 0.0);
    v.at(i) = 1.0;
    return v;
}

std::size_t cell_left(std::size_t off)  { return off; }
std::size_t cell_right(std::size_t off) {
    return static_cast<std::size_t>(BARRIER) + off;
}

Medium<1> two_region(Grid<1> const& g, double c_right, double c_barrier) {
    auto med = Medium<1>::uniform(g, Real{1});
    for (Index i = BARRIER + 1; i < NCELL; ++i)
        med.c.data()[static_cast<std::size_t>(i)] = static_cast<Real>(c_right);
    med.c.data()[static_cast<std::size_t>(BARRIER)] =
        static_cast<Real>(c_barrier);
    return med;
}

std::vector<double> embed(std::vector<double> const& v, std::size_t base) {
    auto const n  = static_cast<std::size_t>(NCELL);
    auto const sn = static_cast<std::size_t>(SUBCELL);
    std::vector<double> out(2u * n, 0.0);
    for (std::size_t i = 0; i < sn; ++i) {
        out.at(base + i)     = v.at(i);
        out.at(n + base + i) = v.at(sn + i);
    }
    return out;
}

// REPAIR. Extend Q until A closes on it. Returns the operator applications
// spent, which includes the ones spent merely proving the old vectors are
// still fine -- that is the cost P4 is about.
std::size_t repair(std::vector<std::vector<double>> const& A,
                   std::vector<std::vector<double>>& Q, double tol = 1e-8) {
    std::size_t const before = g_apps;
    std::size_t start = 0;
    while (start < Q.size()) {
        std::size_t const stop = Q.size();
        for (std::size_t i = start; i < stop; ++i) {
            auto w = apply_counted(A, Q[i]);
            orthogonalise(Q, w);
            double const nw = norm2(w);
            if (nw > tol) {
                for (double& x : w) x /= nw;
                Q.push_back(w);
            }
        }
        start = stop;
    }
    return g_apps - before;
}

// REDISCOVERY, in the same counted unit: Krylov from the input alone.
std::vector<std::vector<double>> rediscover(
        std::vector<std::vector<double>> const& A,
        std::vector<double> b, std::size_t& apps, double tol = 1e-8) {
    std::size_t const before = g_apps;
    std::vector<std::vector<double>> Q;
    double const n0 = norm2(b);
    if (n0 > 0.0) {
        for (double& x : b) x /= n0;
        Q.push_back(b);
        while (Q.size() < A.size()) {
            auto w = apply_counted(A, Q.back());
            orthogonalise(Q, w);
            double const nw = norm2(w);
            if (nw < tol) break;
            for (double& x : w) x /= nw;
            Q.push_back(w);
        }
    }
    apps = g_apps - before;
    return Q;
}

double escape(std::vector<std::vector<double>> const& A,
              std::vector<std::vector<double>> const& Q, double& scale_out) {
    double worst = 0.0;
    scale_out = 0.0;
    for (auto const& v : Q) {
        auto w = apply_counted(A, v);
        scale_out = std::max(scale_out, norm2(w));
        orthogonalise(Q, w);
        worst = std::max(worst, norm2(w));
    }
    return worst;
}

// Largest residual of a vector of X after projection onto span(Q): zero means
// span(X) is contained in span(Q).
double containment(std::vector<std::vector<double>> const& X,
                   std::vector<std::vector<double>> const& Q) {
    double worst = 0.0;
    for (auto v : X) {
        orthogonalise(Q, v);
        worst = std::max(worst, norm2(v));
    }
    return worst;
}

double contract_error(std::vector<std::vector<double>> const& A,
                      std::vector<std::vector<double>> const& Q,
                      std::vector<std::size_t> const& srcs,
                      std::size_t probe, std::size_t steps,
                      double& magnitude) {
    auto const m = A.size();
    auto const k = Q.size();
    std::vector<double> u(steps);
    unsigned long long seed = 20261231ull;
    for (std::size_t t = 0; t < steps; ++t) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        u[t] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }
    auto const Ar = compress(A, Q);
    std::vector<double> B(m, 0.0);
    for (std::size_t s : srcs) B.at(s) = 1.0;
    std::vector<double> Br(k, 0.0);
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t p = 0; p < m; ++p) Br[i] += Q[i][p] * B[p];

    std::vector<double> x(m, 0.0), xr(k, 0.0);
    double worst = 0.0;
    magnitude = 0.0;
    for (std::size_t t = 0; t < steps; ++t) {
        x = wlop::matvec(A, x);
        for (std::size_t s : srcs) x.at(s) += u[t];
        xr = wlop::matvec(Ar, xr);
        for (std::size_t i = 0; i < k; ++i) xr[i] += Br[i] * u[t];
        double acc = 0.0;
        for (std::size_t i = 0; i < k; ++i) acc += Q[i][probe] * xr[i];
        worst = std::max(worst, std::abs(x[probe] - acc));
        magnitude = std::max(magnitude, std::abs(x[probe]));
    }
    return worst;
}

// The two starting points of 001E, rebuilt here.
struct Starts {
    Grid<1> g;
    Real dt;
    std::vector<std::vector<double>> minimal;   // 46, from the barrier system
    std::vector<std::vector<double>> composed;  // 92, direct sum of the halves
    std::vector<std::size_t> srcs;
};

Starts build_starts() {
    Starts s;
    s.g = make_grid(NCELL);
    auto const med0 = two_region(s.g, 1.0, 0.0);
    s.dt = pick_dt(s.g, med0.max_c());
    s.srcs = {cell_left(OFF_L), cell_right(OFF_R)};

    auto const A0 = extract_A(med0, s.g, s.dt);
    std::vector<double> b(A0.size(), 0.0);
    for (std::size_t c : s.srcs) b.at(c) = 1.0;
    s.minimal = krylov_basis(A0, b);

    auto const gs = make_grid(SUBCELL);
    auto const meds = Medium<1>::uniform(gs, Real{1});
    auto const As = extract_A(meds, gs, pick_dt(gs, meds.max_c()));
    for (auto const& v : krylov_basis(As, unit(As.size(), OFF_L)))
        s.composed.push_back(embed(v, 0));
    for (auto const& v : krylov_basis(As, unit(As.size(), OFF_R)))
        s.composed.push_back(embed(v, static_cast<std::size_t>(BARRIER)));
    return s;
}

} // namespace

TEST_CASE("WL-OP-001F: the starting points are the certified ones") {
    auto const s = build_starts();
    // These are the two bases 001E certified at 46 and composed at 92; if
    // either has drifted, every comparison below is against the wrong thing.
    CHECK(s.minimal.size() == EXACT_BARRIER);
    CHECK(s.composed.size() == 92);

    auto const med0 = two_region(s.g, 1.0, 0.0);
    auto const A0 = extract_A(med0, s.g, s.dt);
    // The scale must be read AFTER the call: writing `escape(...) < 1e-12 * sc`
    // leaves the threshold at zero, because the right operand of `<` may be
    // evaluated before the call that fills sc. That cost one run here.
    double sc = 0.0;
    double const e_min = escape(A0, s.minimal, sc);
    MESSAGE("minimal basis escape " << e_min << " / " << sc);
    CHECK(e_min < 1e-12 * sc);

    double sc2 = 0.0;
    double const e_cmp = escape(A0, s.composed, sc2);
    MESSAGE("composed basis escape " << e_cmp << " / " << sc2);
    CHECK(e_cmp < 1e-12 * sc2);
}

TEST_CASE("WL-OP-001F: an interaction under repair's own tolerance is invisible") {
    auto const s = build_starts();
    auto const med = two_region(s.g, 1.0, 1e-4);     // the barrier now leaks
    auto const A = extract_A(med, s.g, s.dt);

    auto Q = s.minimal;
    std::size_t const apps_repair = repair(A, Q);

    std::size_t apps_redo = 0;
    std::vector<double> b(A.size(), 0.0);
    for (std::size_t c : s.srcs) b.at(c) = 1.0;
    auto const R = rediscover(A, b, apps_redo);

    MESSAGE("repair 46 -> " << Q.size() << " in " << apps_repair
            << " applications;  rediscovery -> " << R.size() << " in "
            << apps_redo << ";  exact dimension (001E, over Q) "
            << EXACT_LEAKY);

    // MEASURED: repair adds nothing at all, though the exact dimension has
    // already gone to 84. P3 predicted it would land on 84; it does not.
    CHECK(Q.size() == s.minimal.size());
    CHECK(Q.size() < EXACT_LEAKY);

    // The mechanism, pinned rather than asserted in prose: the escape repair
    // would have had to notice is below the tolerance repair judges by.
    double scale = 0.0;
    double const esc = escape(A, Q, scale);
    MESSAGE("escape repair had to judge: " << esc << " against tolerance 1e-8");
    CHECK(esc < 1e-8);
    CHECK(esc > 0.0);

    // AND THE MODEL IS WRONG. This is the finding: repair reports success,
    // having done nothing, while the retained model's output is off by 3.5e-5
    // on a signal of magnitude 20. Pinned as a measured defect so that an
    // improvement to repair would break this test rather than pass silently.
    double mag = 0.0;
    double const err = contract_error(A, Q, s.srcs, cell_right(9), 400, mag);
    MESSAGE("retained model: output error " << err << " / " << mag
            << "  (relative " << (err / mag) << ")");
    CHECK(mag > 0.1);
    CHECK(err / mag > 1e-7);          // materially wrong, not round-off
    CHECK(esc > 1e-12 * scale);       // and not invariant either

    // Rediscovery, which does not start from an answer, disagrees.
    CHECK(R.size() > Q.size());
}

TEST_CASE("WL-OP-001F: the composed basis is equally blind, and no dearer") {
    auto const s = build_starts();
    auto const med = two_region(s.g, 1.0, 1e-4);
    auto const A = extract_A(med, s.g, s.dt);

    auto Q = s.composed;
    std::size_t const apps_repair = repair(A, Q);

    std::size_t apps_redo = 0;
    std::vector<double> b(A.size(), 0.0);
    for (std::size_t c : s.srcs) b.at(c) = 1.0;
    auto const R = rediscover(A, b, apps_redo);

    double const ratio = static_cast<double>(apps_repair)
                       / static_cast<double>(apps_redo);
    MESSAGE("repair 92 -> " << Q.size() << " in " << apps_repair
            << " applications;  rediscovery -> " << R.size() << " in "
            << apps_redo << ";  ratio " << ratio);

    // Same blindness, from a basis twice the size.
    CHECK(Q.size() == s.composed.size());

    double mag = 0.0;
    double const err = contract_error(A, Q, s.srcs, cell_right(9), 400, mag);
    MESSAGE("retained composed model: output error " << err << " / " << mag);
    CHECK(err / mag > 1e-7);

    // MEASURED, against P4: repair is CHEAPER than rediscovery, not dearer --
    // precisely because it stops early. Cheapness bought by under-repairing
    // is not a saving, and this pins the arithmetic of it.
    CHECK(apps_repair == s.composed.size());
    CHECK(ratio < 1.0);
}

TEST_CASE("WL-OP-001F: when the interaction is visible, repair beats rediscovery") {
    auto const s = build_starts();
    auto const med = two_region(s.g, 1.0, 1e-2);     // a leak repair can see
    auto const A = extract_A(med, s.g, s.dt);

    auto Q = s.minimal;
    std::size_t const apps_repair = repair(A, Q);

    std::size_t apps_redo = 0;
    std::vector<double> b(A.size(), 0.0);
    for (std::size_t c : s.srcs) b.at(c) = 1.0;
    auto const R = rediscover(A, b, apps_redo);

    MESSAGE("delta 1e-2: repair 46 -> " << Q.size() << " in " << apps_repair
            << " applications;  rediscovery -> " << R.size() << " in "
            << apps_redo << ";  exact (001E, over Q) " << EXACT_LEAKY);

    // THE RESULT WORTH HAVING. Repair lands on the dimension certified over Q,
    // while rediscovery from the input alone over-states it -- the same
    // over-statement 001E caught. Seeding with the old basis suppresses the
    // round-off directions that rediscovery mistakes for structure.
    CHECK(Q.size() == EXACT_LEAKY);
    CHECK(R.size() > EXACT_LEAKY);

    // Validity, now genuinely restored.
    double scale = 0.0;
    double const esc = escape(A, Q, scale);
    double mag = 0.0;
    double const err = contract_error(A, Q, s.srcs, cell_right(9), 400, mag);
    MESSAGE("repaired basis: escape " << esc << " / " << scale
            << "   output error " << err << " / " << mag);
    CHECK(esc < 1e-12 * scale);
    CHECK(mag > 0.1);
    CHECK(err < 1e-9 * mag);

    // The repaired space sits inside the rediscovered one: rediscovery
    // over-covers. P6 was written the other way round and is refuted in that
    // direction, confirmed in this one.
    double const cont = containment(Q, R);
    MESSAGE("repaired space inside the rediscovered space, residual " << cont);
    CHECK(cont < 1e-10);

    // And repair from the COMPOSED basis still cannot shrink: P2, in the
    // regime where repair actually acts.
    auto Qc = s.composed;
    std::size_t const apps_c = repair(A, Qc);
    MESSAGE("composed basis under the same interaction: 92 -> " << Qc.size()
            << " in " << apps_c << " applications");
    CHECK(Qc.size() >= s.composed.size());
    CHECK(Qc.size() > EXACT_LEAKY);
    double scale_c = 0.0;
    double const esc_c = escape(A, Qc, scale_c);
    CHECK(esc_c < 1e-12 * scale_c);
}

TEST_CASE("WL-OP-001F: repeated repair accumulates dimension") {
    auto const s = build_starts();
    std::vector<double> const stages{1e-4, 1e-2, 1e-1};

    auto Q = s.minimal;
    std::vector<double> b(2u * static_cast<std::size_t>(NCELL), 0.0);
    for (std::size_t c : s.srcs) b.at(c) = 1.0;

    std::vector<std::size_t> incr, fresh, incr_cost, fresh_cost;
    std::size_t prev = Q.size();
    for (double d : stages) {
        auto const med = two_region(s.g, 1.0, d);
        auto const A = extract_A(med, s.g, s.dt);

        std::size_t const c_rep = repair(A, Q);
        std::size_t c_new = 0;
        auto const R = rediscover(A, b, c_new);

        MESSAGE("stage delta " << d << ": incremental " << prev << " -> "
                << Q.size() << " (" << c_rep << " applications)   fresh "
                << R.size() << " (" << c_new << ")");

        // P5: monotone. Repair can never give a dimension back.
        CHECK(Q.size() >= prev);

        incr.push_back(Q.size());
        fresh.push_back(R.size());
        incr_cost.push_back(c_rep);
        fresh_cost.push_back(c_new);
        prev = Q.size();
    }

    // The sequence must actually have grown somewhere, or P5 is vacuous.
    CHECK(incr.back() > s.minimal.size());
    // It ends on the certified exact dimension, and so does a fresh
    // rediscovery at the last stage -- but not at the earlier ones.
    CHECK(incr.back() == EXACT_LEAKY);
    CHECK(fresh.front() > EXACT_LEAKY);

    std::size_t ti = 0, tf = 0;
    for (std::size_t i = 0; i < incr.size(); ++i) {
        ti += incr_cost[i];
        tf += fresh_cost[i];
    }
    MESSAGE("total applications: incremental " << ti << "  fresh " << tf
            << "  final dimensions " << incr.back() << " vs " << fresh.back());
    CHECK(ti < tf);                   // staying incremental is cheaper overall
    CHECK(ti > 0);
}

TEST_CASE("WL-OP-001F: repair does nothing when there is no new interaction") {
    // The control. Repairing against the operator the basis was built for must
    // add no dimensions at all -- otherwise every growth reported above could
    // be an artefact of the repair procedure rather than of the interaction.
    auto const s = build_starts();
    auto const med0 = two_region(s.g, 1.0, 0.0);
    auto const A0 = extract_A(med0, s.g, s.dt);

    auto Qm = s.minimal;
    std::size_t const am = repair(A0, Qm);
    auto Qc = s.composed;
    std::size_t const ac = repair(A0, Qc);

    MESSAGE("no-interaction repair: minimal " << s.minimal.size() << " -> "
            << Qm.size() << " (" << am << " applications), composed "
            << s.composed.size() << " -> " << Qc.size() << " (" << ac << ")");
    CHECK(Qm.size() == s.minimal.size());
    CHECK(Qc.size() == s.composed.size());
    // It still costs one application per vector to establish that.
    CHECK(am == s.minimal.size());
    CHECK(ac == s.composed.size());
}

TEST_CASE("WL-OP-001F: a leak below the arithmetic floor needs no repair") {
    // 001E measured the floor: at delta <= 1e-8 the coupling (c*dt)^2 is at or
    // under double epsilon. Repair adds nothing, and here that is the right
    // answer rather than a failure -- the retained model's error is at the
    // floor too. Contrast with delta = 1e-4 above, where repair also adds
    // nothing and the model is wrong at 1.8e-6: the two cases are
    // indistinguishable to repair and completely different in consequence.
    auto const s = build_starts();
    auto const med = two_region(s.g, 1.0, 1e-12);
    auto const A = extract_A(med, s.g, s.dt);

    auto Q = s.minimal;
    std::size_t const apps = repair(A, Q);
    double mag = 0.0;
    double const err = contract_error(A, Q, s.srcs, cell_right(9), 400, mag);
    MESSAGE("delta 1e-12: repair " << s.minimal.size() << " -> " << Q.size()
            << " in " << apps << " applications; retained model error "
            << err << " / " << mag << "; exact dimension is " << EXACT_LEAKY
            << " (001E, over Q)");

    // The floor is MEASURED here, as the same quantity at delta = 0, not a
    // constant chosen to fit: doing nothing was correct exactly insofar as the
    // retained model is indistinguishable from the unperturbed one.
    auto const med0 = two_region(s.g, 1.0, 0.0);
    auto const A0 = extract_A(med0, s.g, s.dt);
    auto Q0 = s.minimal;
    double mag0 = 0.0;
    double const err0 = contract_error(A0, Q0, s.srcs, cell_right(9), 400, mag0);
    MESSAGE("delta 0 floor for the same probe: " << err0 << " / " << mag0);

    CHECK(Q.size() == s.minimal.size());
    CHECK(err / mag < 2.0 * (err0 / mag0));   // indistinguishable from no leak
    // And the gap this leaves is the whole point of 001D and 001E: the exact
    // dimension at this delta is 84, certified over Q, while repair sees
    // nothing to do.
    CHECK(Q.size() < EXACT_LEAKY);
}

TEST_CASE("WL-OP-001F: export small systems and their float bases") {
    // For bench/op_basis_closure.py, which asks what a FLOATING-POINT basis is
    // when taken literally as a subspace over Q. Small on purpose: the exact
    // closure of a 26-dimensional ambient space is affordable, a
    // 98-dimensional one is not.
    //
    // TWO sources, and the difference between them is the whole point. On a
    // 13-cell grid the interior is 11 cells, so the stacked interior is a
    // 22-dimensional COORDINATE subspace.
    //
    //   offset 5: gcd(12,5) = 1, so r = 2*(12-1) = 22 -- the reachable space
    //     IS that coordinate subspace. Floating-point arithmetic can never
    //     introduce a nonzero entry on the pinned cells, so a float basis of
    //     it lies in it exactly, and asking whether it is invariant over Q
    //     cannot return no. This is the CONTROL, and the first version of this
    //     export shipped only this case -- a test that could not fail.
    //
    //   offset 6: gcd(12,6) = 6, so r = 2*(12-6) = 12 -- a proper subspace of
    //     the interior, not aligned with any coordinates. This is the case
    //     that can answer the question.
    constexpr Index SMALL = 13;
    auto const g = make_grid(SMALL);
    auto const med = Medium<1>::uniform(g, Real{1});
    Real const dt = pick_dt(g, med.max_c());
    auto const A = extract_A(med, g, dt);
    auto const m = A.size();
    CHECK(m == 26);

    struct Case { std::size_t src; std::size_t dim; char const* tag; };
    std::vector<Case> const cases{{5, 22, "5"}, {6, 12, "6"}};

    for (auto const& c : cases) {
        auto const V = krylov_basis(A, unit(m, c.src));
        MESSAGE("small system, source " << c.src << ": ambient " << m
                << "  float Krylov dimension " << V.size()
                << "  (expected " << c.dim << ")");
        CHECK(V.size() == c.dim);

        double sc = 0.0;
        double const esc = escape(A, V, sc);
        MESSAGE("  float basis escape " << esc << " / " << sc);
        CHECK(esc < 1e-12 * sc);      // invariant, to floating point

        // The control case must really be the coordinate subspace, or the
        // contrast drawn above is not the contrast being tested.
        double worst_pinned = 0.0;
        for (auto const& v : V) {
            worst_pinned = std::max(worst_pinned, std::abs(v.at(0)));
            worst_pinned = std::max(worst_pinned,
                                    std::abs(v.at(static_cast<std::size_t>(SMALL) - 1)));
        }
        MESSAGE("  largest entry on a pinned cell: " << worst_pinned);
        CHECK(worst_pinned == 0.0);

        std::string an = std::string("wl_op_small_A") + c.tag + ".hex";
        std::FILE* f = std::fopen(an.c_str(), "w");
        if (f == nullptr) { FAIL("cannot write the operator export"); return; }
        std::fprintf(f, "%zu 1\n%zu\n", m, c.src);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j)
                std::fprintf(f, "%a%c", A[i][j], j + 1 == m ? '\n' : ' ');
        std::fclose(f);

        std::string vn = std::string("wl_op_small_V") + c.tag + ".hex";
        std::FILE* fv = std::fopen(vn.c_str(), "w");
        if (fv == nullptr) { FAIL("cannot write the basis export"); return; }
        std::fprintf(fv, "%zu %zu\n", V.size(), m);
        for (auto const& v : V)
            for (std::size_t j = 0; j < m; ++j)
                std::fprintf(fv, "%a%c", v[j], j + 1 == m ? '\n' : ' ');
        std::fclose(fv);
    }
}
