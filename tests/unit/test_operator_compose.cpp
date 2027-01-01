// WL-OP-001E / 001E2 -- composing independently certified reduced systems.
//
// 001C and 001D certified reductions of ONE system. The question here is
// whether certificates COMPOSE: given two subsystems whose reductions are each
// verified, is the reduction of the composed system the direct sum, and is its
// dimension the sum of the parts?
//
// THE CONSTRUCTION. The 1D stepper updates cells 1..n-2 as
//     un[i] = (2 - a dt) uc[i] - (1 - a dt) up[i] + (c[i] dt)^2 * lap[i]
// and pins un[0] = un[n-1] = 0. With alpha = 0 and c[i] = 0 the cell becomes
//     un[i] = 2 uc[i] - up[i]
// which, started from zero, stays EXACTLY zero forever, and which contributes
// nothing to either neighbour's Laplacian because that reads uc[i] = 0. So a
// single zero-speed cell is an exact barrier -- not an approximate one -- and
// a 49-cell grid with c = 0 at cell 24 contains two independent copies of the
// 23-interior-cell Dirichlet system of 001C, each with period 24.
//
// This matters because the two subsystems are then obtained from the REAL
// stepper rather than assembled by hand: the composition under test is
// physical, not an algebraic construction of the test file's own making.
//
// PREDICTIONS, frozen before running.
//
//   P1  c = 0 at cell 24 decouples EXACTLY. With the state confined to the
//       left region, every right-region and barrier component of the operator
//       and of the stepper's own field is bit-exactly 0.0 -- not small.
//   P2  Each isolated region obeys the 001C law r(s) = 2(24 - gcd(24,s)) on
//       its own offset, measured both in isolation and inside the composition.
//   P3  THE CENTRAL ONE. Two identical regions, ONE input driving a cell in
//       each (offsets 7 and 5, each 46-dimensional alone), give a reachable
//       dimension of 46 -- NOT 92. The blocks share a spectrum, and a single
//       input cannot excite two directions per eigenvalue. Certified
//       dimensions do not add.
//   P4  Separating the spectra restores addition: slowing the right region to
//       c = 0.5 gives 92 = 46 + 46, the whole live dimension.
//   P5  The direct sum V_L (+) V_R of two independently certified reductions
//       is invariant for the composed operator (escape < 1e-12 * scale) and
//       reproduces its output on a 400-step excitation it never saw, in BOTH
//       cases. Composition preserves VALIDITY.
//       In the shared-spectrum case that certificate is 92-dimensional for a
//       46-dimensional reachable space: validity WITHOUT minimality, and the
//       excess is exactly the shared spectrum.
//   P6  With the barrier leaking (c = delta > 0) the exact reachable dimension
//       jumps to 94 at the smallest representable delta, while the error of
//       the decoupled 46-state model grows as delta^2 -- quadratically, since
//       the coupling enters through (c dt)^2 and not through c dt.
//
//   P1 and P2 are the controls. Without P1 the barrier might merely be small,
//   and every later number would be a statement about a tolerance. Without P2
//   the composed dimensions could not be compared with anything.
//
// The barrier and the right-region slowing both REDUCE c, so max_c stays 1
// and dt is identical for every operator compared here.
//
// MEASURED OUTCOME, recorded after the run. The predictions above are left
// exactly as they were frozen.
//
//   P1-P5 held. P6 held in its substance and was WRONG in its number: the
//   exact reachable dimension of the leaking chain is 84, not the 94 this
//   file predicted, and it is 84 at EVERY delta certified -- 1e-12, 1e-4 and
//   1e-1 alike (bench/op_compose_certify.py, invariance and source
//   containment verified over Q, three mod-p cross-checks agreeing).
//
//   So the floating-point readings of 94 at delta = 1e-4 and 1e-2 are the
//   artefacts, and the 84 at delta = 1e-1 was right. Arnoldi with a breakdown
//   tolerance can OVER-state a dimension as well as under-state it: once
//   round-off injects components outside the true invariant subspace that
//   exceed the tolerance, the iteration keeps appending spurious directions.
//   001C found the under-stating failure; this is the other one.
//
//   Nothing is asserted here about 94 -- the dimension column of the sweep is
//   reported, not checked -- so no assertion in this file was tuned after the
//   fact. The mechanism setting 84 rather than 94 is NOT established.

#include <doctest/doctest.h>

#include "operator_probe.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numeric>
#include <string>
#include <vector>

using namespace wavelab;
using wlop::compress;
using wlop::extract_A;
using wlop::krylov_basis;
using wlop::krylov_dim;
using wlop::make_grid;
using wlop::matvec;
using wlop::norm2;
using wlop::pick_dt;

namespace {

// The composed grid: 49 cells, pinned at 0 and 48, barrier at 24.
constexpr Index NCELL   = 49;
constexpr Index BARRIER = 24;
// Each region: cells 1..23 and 25..47, so 23 live cells with period 24.
constexpr Index SUBCELL = 25;          // the isolated system of 001C
constexpr Index PERIOD  = 24;

// Offsets of the two driven cells within their own region.
constexpr std::size_t OFF_L = 7;
constexpr std::size_t OFF_R = 5;

std::size_t gcd_of(std::size_t a, std::size_t b) {
    while (b != 0) { std::size_t const t = a % b; a = b; b = t; }
    return a;
}

// The 001C law, on a region of 23 live cells.
std::size_t law(std::size_t offset) {
    return 2u * (static_cast<std::size_t>(PERIOD)
                 - gcd_of(static_cast<std::size_t>(PERIOD), offset));
}

std::vector<double> unit(std::size_t m, std::size_t i) {
    std::vector<double> v(m, 0.0);
    v.at(i) = 1.0;
    return v;
}

// Absolute cell index of a region-local offset.
std::size_t cell_left(std::size_t off)  { return off; }
std::size_t cell_right(std::size_t off) {
    return static_cast<std::size_t>(BARRIER) + off;
}

// Two regions separated by a barrier of speed `c_barrier`; the right region
// runs at `c_right`. Both are <= 1, so max_c and therefore dt never change.
Medium<1> two_region(Grid<1> const& g, double c_right, double c_barrier) {
    auto med = Medium<1>::uniform(g, Real{1});
    for (Index i = BARRIER + 1; i < NCELL; ++i)
        med.c.data()[static_cast<std::size_t>(i)] = static_cast<Real>(c_right);
    med.c.data()[static_cast<std::size_t>(BARRIER)] =
        static_cast<Real>(c_barrier);
    return med;
}

bool in_right(std::size_t i, std::size_t m) {
    std::size_t const n = static_cast<std::size_t>(NCELL);
    std::size_t const cell = (i < n) ? i : i - n;
    (void)m;
    return cell > static_cast<std::size_t>(BARRIER);
}

bool is_barrier(std::size_t i) {
    std::size_t const n = static_cast<std::size_t>(NCELL);
    std::size_t const cell = (i < n) ? i : i - n;
    return cell == static_cast<std::size_t>(BARRIER);
}

// Embed a stacked state of the isolated SUBCELL system into the composed
// 2*NCELL space. `base` is the absolute cell index of the subsystem's cell 0.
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

// Worst output discrepancy of a reduced model against the full operator, over
// an excitation the basis never saw, with the input entering at several cells
// at once.
double contract_error(std::vector<std::vector<double>> const& A,
                      std::vector<std::vector<double>> const& Q,
                      std::vector<std::size_t> const& srcs,
                      std::size_t probe, std::size_t steps,
                      double& magnitude) {
    auto const m = A.size();
    auto const k = Q.size();
    std::vector<double> u(steps);
    unsigned long long seed = 20261230ull;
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
        x = matvec(A, x);
        for (std::size_t s : srcs) x.at(s) += u[t];
        xr = matvec(Ar, xr);
        for (std::size_t i = 0; i < k; ++i) xr[i] += Br[i] * u[t];
        double acc = 0.0;
        for (std::size_t i = 0; i < k; ++i) acc += Q[i][probe] * xr[i];
        worst = std::max(worst, std::abs(x[probe] - acc));
        magnitude = std::max(magnitude, std::abs(x[probe]));
    }
    return worst;
}

// Largest component of A v leaving span(Q), over the rows of Q.
double escape(std::vector<std::vector<double>> const& A,
              std::vector<std::vector<double>> const& Q, double& scale_out) {
    double worst = 0.0;
    scale_out = 0.0;
    for (auto const& v : Q) {
        auto w = matvec(A, v);
        scale_out = std::max(scale_out, norm2(w));
        for (auto const& q : Q) {
            double d = 0.0;
            for (std::size_t i = 0; i < w.size(); ++i) d += q[i] * w[i];
            for (std::size_t i = 0; i < w.size(); ++i) w[i] -= d * q[i];
        }
        worst = std::max(worst, norm2(w));
    }
    return worst;
}

void write_operator(char const* name,
                    std::vector<std::vector<double>> const& A,
                    std::vector<std::size_t> const& srcs) {
    std::FILE* f = std::fopen(name, "w");
    if (f == nullptr) { FAIL("cannot open the operator export file"); return; }
    std::fprintf(f, "%zu %zu\n", A.size(), srcs.size());
    for (std::size_t s : srcs) std::fprintf(f, "%zu ", s);
    std::fprintf(f, "\n");
    for (std::size_t i = 0; i < A.size(); ++i)
        for (std::size_t j = 0; j < A.size(); ++j)
            std::fprintf(f, "%a%c", A[i][j], j + 1 == A.size() ? '\n' : ' ');
    std::fclose(f);
}

} // namespace

TEST_CASE("WL-OP-001E: a zero-speed cell is an exact barrier in the stepper") {
    auto const g  = make_grid(NCELL);
    auto const med = two_region(g, 1.0, 0.0);
    Real const dt = pick_dt(g, med.max_c());
    auto const m  = 2u * static_cast<std::size_t>(NCELL);

    // P1, on the operator. Nothing crosses the barrier, in either direction,
    // and the crossing entries are 0.0 exactly rather than merely small.
    auto const A = extract_A(med, g, dt);
    double worst_cross = 0.0;
    std::size_t crossings = 0;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            bool const ri = in_right(i, m), rj = in_right(j, m);
            bool const bi = is_barrier(i),  bj = is_barrier(j);
            if (bi || bj) continue;              // barrier row/col below
            if (ri != rj) {
                worst_cross = std::max(worst_cross, std::abs(A[i][j]));
                ++crossings;
            }
        }
    }
    MESSAGE("crossing entries: " << crossings
            << "  worst magnitude: " << worst_cross);
    CHECK(crossings > 0);                  // the check must have something to see
    CHECK(worst_cross == 0.0);             // exact, not small

    // The barrier cell integrates its own history and reads nobody.
    std::size_t const n = static_cast<std::size_t>(NCELL);
    std::size_t const b = static_cast<std::size_t>(BARRIER);
    CHECK(A[b][b] == 2.0);
    CHECK(A[b][n + b] == -1.0);
    double worst_brow = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
        if (j == b || j == n + b) continue;
        worst_brow = std::max(worst_brow, std::abs(A[b][j]));
    }
    CHECK(worst_brow == 0.0);

    // P1, on the stepper itself rather than on the extracted operator: an
    // impulse in the left region leaves the right region bit-exactly zero for
    // as long as we care to run.
    FdtdCpuOmp<1> sim(g, med, dt);
    sim.current_mut().data()[cell_left(OFF_L)] = Real{1};
    bool clean = true;
    double peak_left = 0.0;
    for (int t = 0; t < 400; ++t) {
        sim.step();
        for (std::size_t i = b; i < n; ++i)
            if (sim.current().data()[i] != Real{0}) clean = false;
        for (std::size_t i = 1; i < b; ++i)
            peak_left = std::max(peak_left,
                std::abs(static_cast<double>(sim.current().data()[i])));
    }
    CHECK(clean);
    // ... and the left region is not quietly zero too, which would make the
    // statement above vacuous.
    MESSAGE("peak left-region amplitude over 400 steps: " << peak_left);
    CHECK(peak_left > 0.1);
}

TEST_CASE("WL-OP-001E: each region obeys the 001C law, isolated and composed") {
    auto const gc = make_grid(NCELL);
    auto const medc = two_region(gc, 1.0, 0.0);
    Real const dtc = pick_dt(gc, medc.max_c());
    auto const Ac = extract_A(medc, gc, dtc);
    auto const mc = Ac.size();

    // The isolated 25-cell system, at the same dx and the same dt.
    auto const gs = make_grid(SUBCELL);
    auto const meds = Medium<1>::uniform(gs, Real{1});
    Real const dts = pick_dt(gs, meds.max_c());
    CHECK(dts == dtc);                     // same dx, same c, same rule
    auto const As = extract_A(meds, gs, dts);
    auto const ms = As.size();

    // P2 at several offsets, including one the law makes small.
    for (std::size_t off : {std::size_t{7}, std::size_t{5}, std::size_t{12},
                            std::size_t{8}, std::size_t{6}}) {
        std::size_t const expect = law(off);
        std::size_t const iso = krylov_dim(As, unit(ms, off));
        std::size_t const dl  = krylov_dim(Ac, unit(mc, cell_left(off)));
        std::size_t const dr  = krylov_dim(Ac, unit(mc, cell_right(off)));
        MESSAGE("offset " << off << ": law " << expect << "  isolated " << iso
                << "  composed-left " << dl << "  composed-right " << dr);
        CHECK(iso == expect);
        CHECK(dl == expect);
        CHECK(dr == expect);
    }
}

TEST_CASE("WL-OP-001E: shared spectra do not add -- one input, two regions") {
    auto const g = make_grid(NCELL);
    auto const med = two_region(g, 1.0, 0.0);
    Real const dt = pick_dt(g, med.max_c());
    auto const A = extract_A(med, g, dt);
    auto const m = A.size();

    std::size_t const dl = krylov_dim(A, unit(m, cell_left(OFF_L)));
    std::size_t const dr = krylov_dim(A, unit(m, cell_right(OFF_R)));
    CHECK(dl == law(OFF_L));
    CHECK(dr == law(OFF_R));

    // One input, driving a cell in each region.
    std::vector<double> b(m, 0.0);
    b.at(cell_left(OFF_L))  = 1.0;
    b.at(cell_right(OFF_R)) = 1.0;
    std::size_t const both = krylov_dim(A, b);

    MESSAGE("left alone " << dl << "  right alone " << dr
            << "  sum " << (dl + dr) << "  composed " << both);

    // P3: the dimension of the pair is NOT the sum.
    CHECK(both == law(OFF_L));
    CHECK(both < dl + dr);
    CHECK(dl + dr == 92);

    // The input really does reach both regions -- otherwise the collapse
    // would just mean the right region was never excited.
    FdtdCpuOmp<1> sim(g, med, dt);
    sim.current_mut().data()[cell_left(OFF_L)]  = Real{1};
    sim.current_mut().data()[cell_right(OFF_R)] = Real{1};
    double peak_r = 0.0;
    for (int t = 0; t < 200; ++t) {
        sim.step();
        for (Index i = BARRIER + 1; i < NCELL - 1; ++i)
            peak_r = std::max(peak_r, std::abs(static_cast<double>(
                sim.current().data()[static_cast<std::size_t>(i)])));
    }
    MESSAGE("peak right-region amplitude: " << peak_r);
    CHECK(peak_r > 0.1);
}

TEST_CASE("WL-OP-001E: separated spectra do add") {
    auto const g = make_grid(NCELL);
    auto const med = two_region(g, 0.5, 0.0);   // right region slowed
    Real const dt = pick_dt(g, med.max_c());
    auto const A = extract_A(med, g, dt);
    auto const m = A.size();

    std::size_t const dl = krylov_dim(A, unit(m, cell_left(OFF_L)));
    std::size_t const dr = krylov_dim(A, unit(m, cell_right(OFF_R)));

    std::vector<double> b(m, 0.0);
    b.at(cell_left(OFF_L))  = 1.0;
    b.at(cell_right(OFF_R)) = 1.0;
    std::size_t const both = krylov_dim(A, b);

    MESSAGE("slowed right: left " << dl << "  right " << dr
            << "  sum " << (dl + dr) << "  composed " << both);

    // P4. 92 is also the whole live dimension: 46 live cells, stacked.
    CHECK(dl == law(OFF_L));
    CHECK(dr == law(OFF_R));
    CHECK(both == dl + dr);
    CHECK(both == 92);
}

TEST_CASE("WL-OP-001E: the direct sum of two certified reductions is valid") {
    auto const gs = make_grid(SUBCELL);
    auto const meds = Medium<1>::uniform(gs, Real{1});
    Real const dts = pick_dt(gs, meds.max_c());
    auto const As = extract_A(meds, gs, dts);
    auto const ms = As.size();

    // Two reductions, each certified on its OWN system, with no knowledge of
    // the other and none of the composition.
    auto const VL = krylov_basis(As, unit(ms, OFF_L));
    auto const VR = krylov_basis(As, unit(ms, OFF_R));
    CHECK(VL.size() == law(OFF_L));
    CHECK(VR.size() == law(OFF_R));

    // Each is a reduction of its own system before anything is composed.
    double sl = 0.0, sr = 0.0;
    double const el = escape(As, VL, sl);
    double const er = escape(As, VR, sr);
    CHECK(el < 1e-12 * sl);
    CHECK(er < 1e-12 * sr);

    std::vector<std::vector<double>> V;
    for (auto const& v : VL) V.push_back(embed(v, 0));
    for (auto const& v : VR) V.push_back(embed(v, static_cast<std::size_t>(BARRIER)));
    CHECK(V.size() == 92);

    // The two embeddings overlap only at the barrier cell, where both are
    // exactly zero -- so the direct sum really is orthonormal.
    double worst_gram = 0.0, worst_barrier = 0.0;
    auto const n = static_cast<std::size_t>(NCELL);
    auto const bcell = static_cast<std::size_t>(BARRIER);
    for (auto const& v : V) {
        worst_barrier = std::max(worst_barrier, std::abs(v.at(bcell)));
        worst_barrier = std::max(worst_barrier, std::abs(v.at(n + bcell)));
    }
    for (std::size_t i = 0; i < V.size(); ++i) {
        for (std::size_t j = i; j < V.size(); ++j) {
            double d = 0.0;
            for (std::size_t p = 0; p < V[i].size(); ++p) d += V[i][p] * V[j][p];
            worst_gram = std::max(worst_gram, std::abs(d - (i == j ? 1.0 : 0.0)));
        }
    }
    MESSAGE("barrier leakage in the embedded basis: " << worst_barrier
            << "   worst Gram deviation: " << worst_gram);
    CHECK(worst_barrier == 0.0);
    CHECK(worst_gram < 1e-12);

    std::vector<std::size_t> const srcs{cell_left(OFF_L), cell_right(OFF_R)};
    std::size_t const probe_l = cell_left(11);
    std::size_t const probe_r = cell_right(9);

    // P5, in both regimes.
    for (double c_right : {1.0, 0.5}) {
        auto const g = make_grid(NCELL);
        auto const med = two_region(g, c_right, 0.0);
        Real const dt = pick_dt(g, med.max_c());
        REQUIRE(dt == dts);
        auto const A = extract_A(med, g, dt);

        double scale = 0.0;
        double const esc = escape(A, V, scale);
        double magl = 0.0, magr = 0.0;
        double const errl = contract_error(A, V, srcs, probe_l, 400, magl);
        double const errr = contract_error(A, V, srcs, probe_r, 400, magr);
        MESSAGE("c_right " << c_right << ": escape " << esc << " / " << scale
                << "   left-probe err " << errl << " / " << magl
                << "   right-probe err " << errr << " / " << magr);
        CHECK(esc < 1e-12 * scale);
        CHECK(magl > 0.1);
        CHECK(magr > 0.1);
        CHECK(errl < 1e-9 * magl);
        CHECK(errr < 1e-9 * magr);
    }
}

TEST_CASE("WL-OP-001E: validity without minimality") {
    auto const g = make_grid(NCELL);
    auto const med = two_region(g, 1.0, 0.0);
    Real const dt = pick_dt(g, med.max_c());
    auto const A = extract_A(med, g, dt);
    auto const m = A.size();

    std::vector<double> b(m, 0.0);
    b.at(cell_left(OFF_L))  = 1.0;
    b.at(cell_right(OFF_R)) = 1.0;

    // The reduction discovered on the COMPOSED system, for the same input.
    auto const Vmin = krylov_basis(A, b);
    CHECK(Vmin.size() == 46);

    std::vector<std::size_t> const srcs{cell_left(OFF_L), cell_right(OFF_R)};
    double scale = 0.0;
    double const esc = escape(A, Vmin, scale);
    double magl = 0.0, magr = 0.0;
    double const errl = contract_error(A, Vmin, srcs, cell_left(11), 400, magl);
    double const errr = contract_error(A, Vmin, srcs, cell_right(9), 400, magr);
    MESSAGE("minimal reduction: dim " << Vmin.size() << "  escape " << esc
            << " / " << scale << "  errors " << errl << ", " << errr);
    CHECK(esc < 1e-12 * scale);
    CHECK(errl < 1e-9 * magl);
    CHECK(errr < 1e-9 * magr);

    // Both certificates are valid for the same system and the same input; the
    // composed one is twice the size. Composition preserved validity and lost
    // minimality.
    CHECK(Vmin.size() * 2 == 92);
}

TEST_CASE("WL-OP-001E2: a leaky barrier -- exact jump, quadratic error") {
    auto const gs = make_grid(SUBCELL);
    auto const meds = Medium<1>::uniform(gs, Real{1});
    Real const dts = pick_dt(gs, meds.max_c());
    auto const As = extract_A(meds, gs, dts);
    auto const ms = As.size();
    auto const VL = krylov_basis(As, unit(ms, OFF_L));
    auto const VR = krylov_basis(As, unit(ms, OFF_R));
    std::vector<std::vector<double>> V;
    for (auto const& v : VL) V.push_back(embed(v, 0));
    for (auto const& v : VR) V.push_back(embed(v, static_cast<std::size_t>(BARRIER)));

    auto const g = make_grid(NCELL);
    std::vector<std::size_t> const srcs{cell_left(OFF_L), cell_right(OFF_R)};

    std::vector<double> const deltas{0.0, 1e-12, 1e-10, 1e-8,
                                     1e-6, 1e-4, 1e-2, 1e-1};
    std::vector<double> errs;
    std::vector<std::size_t> dims;
    std::vector<bool> real_delta;

    for (double d : deltas) {
        auto const med = two_region(g, 1.0, d);
        Real const dt = pick_dt(g, med.max_c());
        auto const A = extract_A(med, g, dt);
        auto const m = A.size();

        std::vector<double> b(m, 0.0);
        for (std::size_t s : srcs) b.at(s) = 1.0;
        std::size_t const eff = krylov_dim(A, b);

        double mag = 0.0;
        double const err = contract_error(A, V, srcs, cell_right(9), 400, mag);
        double const rel = (mag > 0.0) ? err / mag : 0.0;

        // A barrier speed below the stored type's resolution is not a barrier
        // speed at all; recorded as a fact rather than skipped.
        bool const representable = (static_cast<Real>(d) != Real{0});
        real_delta.push_back(representable);
        dims.push_back(eff);
        errs.push_back(rel);

        char tag[64];
        std::snprintf(tag, sizeof tag, "wl_op_cmp_d%g.hex", d);
        write_operator(tag, A, srcs);

        MESSAGE("delta " << d << "  representable " << representable
                << "  effective dim " << eff
                << "  decoupled-model rel err " << rel);
    }

    // delta = 0 is the exact barrier: the decoupled model is the system.
    CHECK(dims.front() == 46);
    CHECK(errs.front() < 1e-12);

    // P6, the quadratic law. Coupling enters as (c dt)^2, so each factor of
    // 100 in delta should cost a factor of 10^4 in error.
    //
    // The floor against which a row counts as measurable is the delta = 0 row
    // itself -- an arithmetic floor that was MEASURED here rather than a
    // constant invented to make the rows pass. Below it a leak is not small,
    // it is absent: delta^2 for delta <= 1e-8 is at or under double epsilon,
    // so the coupled and uncoupled operators agree to the last bit of the
    // reduced model's output. Recorded as a positive fact, not skipped.
    double const floor_rel = errs.front();
    std::size_t judged = 0, at_floor = 0;
    for (std::size_t i = 1; i < deltas.size(); ++i) {
        if (!real_delta[i] || errs[i] <= 0.0) continue;
        if (errs[i] > 0.5) continue;                // saturated, not a slope
        double const ratio = errs[i] / (deltas[i] * deltas[i]);
        MESSAGE("delta " << deltas[i] << "  err/delta^2 = " << ratio
                << "  (floor " << floor_rel << ")");
        if (errs[i] > 10.0 * floor_rel) {
            CHECK(ratio > 1e-3);
            CHECK(ratio < 1e3);
            ++judged;
        } else {
            // Indistinguishable from no leak at all.
            CHECK(errs[i] < 2.0 * floor_rel);
            CHECK(deltas[i] * deltas[i] < 1e-15);
            ++at_floor;
        }
    }
    MESSAGE("rows judged against the quadratic law: " << judged
            << "   rows at the arithmetic floor: " << at_floor);
    CHECK(judged >= 3);
    CHECK(at_floor >= 1);

    // And the largest leak must actually break the decoupled model, or the
    // agreement above says nothing.
    CHECK(errs.back() > 1e-3);
}

TEST_CASE("WL-OP-001E: operator export for exact certification") {
    auto const g = make_grid(NCELL);
    std::vector<std::size_t> const srcs{cell_left(OFF_L), cell_right(OFF_R)};
    std::vector<std::size_t> const one{cell_left(OFF_L)};

    auto const med_same = two_region(g, 1.0, 0.0);
    Real const dt = pick_dt(g, med_same.max_c());
    write_operator("wl_op_cmp_shared.hex", extract_A(med_same, g, dt), srcs);
    write_operator("wl_op_cmp_left.hex", extract_A(med_same, g, dt), one);

    auto const med_split = two_region(g, 0.5, 0.0);
    write_operator("wl_op_cmp_split.hex", extract_A(med_split, g, dt), srcs);

    std::FILE* f = std::fopen("wl_op_cmp_shared.hex", "r");
    if (f == nullptr) { FAIL("export did not appear"); return; }
    std::size_t m = 0, k = 0;
    CHECK(std::fscanf(f, "%zu %zu", &m, &k) == 2);
    std::fclose(f);
    CHECK(m == 98);
    CHECK(k == 2);
}
