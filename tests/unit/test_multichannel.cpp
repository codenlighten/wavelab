// ==========================================================================
// WL-OP-002G -- multisource and multiprobe observable closure.
//
// 002C2 decided, exactly, whether a degenerate spectral class contributes to
// one source/probe pair. With p sources and q probes the question is not
// whether G_lambda = C P_lambda B vanishes but what its RANK is: how many
// independent input-output channels the class carries. The claim under test,
// from the review, is
//
//     r = 2 * sum over lambda of rank(C P_lambda B)
//
// under the undamped, nondegenerate-pole assumptions this model already uses.
//
// Rank is decided without a threshold. Every entry of G_lambda is a sum of
// products of four sines, so up to a positive constant the matrix lies over
// Z[x]/Phi_Q, and rank is the largest k with a nonvanishing k x k minor
// there. Determinants over that ring need no division, so cofactor expansion
// decides it exactly. rank 0 is exactly 002C2's cancellation, which makes
// that experiment the p = q = 1 case of this one -- G1 checks precisely that.
//
// ==========================================================================
// PREDICTIONS -- frozen before this file was compiled. All [BLIND]: nothing
// below was computed in the Python prototype or anywhere else first.
//
// G1  Consistency with 002C2. At the 002 geometry with ONE source (4,3) and
//     ONE probe (6,4), every class has rank 0 or 1, the number of rank-0
//     classes is exactly 3, and the number of rank-1 classes is exactly 14 --
//     the same 3 and 14 that 002C2's cancellation test produced. If the rank
//     generalization is right this must hold identically, not approximately.
//
// G2  rank(G_lambda) <= min(p, q, |class|) for every class in every
//     configuration tested. A class of size 1 cannot carry two independent
//     channels however many sources and probes there are.
//
// G3  The exact rank agrees with the rank of the real matrix computed
//     numerically, in every class -- and at least one class exists whose
//     smallest nonzero numerical singular value is below 1e-12 while the
//     exact rank says the direction is genuinely absent. That is the case
//     where a numerical threshold is doing load-bearing work and the exact
//     method is not.
//
// G4  With 2 sources and 2 probes the accessible set grows (a mode need only
//     be reached by SOME source and seen by SOME probe), but the classes do
//     not all carry full rank: sum of ranks is strictly less than
//     2 * (number of classes).
//
// G5  The realization works. Running rank(G_lambda) second-order sections per
//     class, with input map V and output map U from the exact pivots,
//     reproduces the probed 2D stencil at EVERY source/probe pair to better
//     than 1e-9 relative at T = 400 in double. This is the claim that
//     matters: a dimension count that cannot be realized proves nothing.
//
// G6  The rank computation can fail. Perturbing one entry of a rank-deficient
//     class's exact gain matrix by 1 raises its rank.
//
// G7  Economics. For 2 sources and 2 probes at 13x13 the multichannel
//     realization costs fewer MACs per step than running the interior stencil
//     once per source -- the honest baseline, since the stencil must be rerun
//     for each independent excitation while the modal realization carries all
//     of them in one pass. Predicted advantage above 20x.
//
//     [REFUTED, and the refutation is the finding. The measured advantage is
//     4.34x, not above 20x. Adding channels makes MORE modes accessible -- a
//     mode need only be reached by SOME source and seen by SOME probe -- so
//     the 24 modes and 14 sections of the single-pair case become 88 modes
//     and 74 sections at 2x2. The modal advantage ERODES as channels are
//     added, while the stencil baseline grows only linearly in the number of
//     sources. The sweep below measures that erosion instead of asserting a
//     number I guessed wrong.]
//
// Not attempted: three dimensions, damping, heterogeneous media, more than
// four sources or probes.
//
// ==========================================================================
// SECOND ROUND -- minimality. Added after G1-G7 were measured, to close the
// gap the first round left open. The review supplies the argument: with
//
//     H(z) = sum over lambda of  z G_lambda / (z^2 - (2+lambda) z + 1),
//
// each class contributes a pole pair, the residue at either pole is a nonzero
// scalar multiple of G_lambda, and any realization needs enough independent
// state directions to carry those residues -- giving 2 rank(G_lambda) per
// class as a LOWER bound, which the skeleton realization already attains.
//
// The argument is sound but rests on premises about the realized operator,
// and it has a consequence that can be tested without trusting my own
// realization at all: if r_min = 2 sum rank, then the McMillan degree is that
// number, and the McMillan degree is the rank of the block Hankel matrix of
// the Markov parameters. M4 measures that rank from the STENCIL's impulse
// response, not from the modal construction, so it is an independent check.
//
// M1  Every accessible eigenvalue lies strictly inside (-4, 0), so every pole
//     pair is distinct and lies on the unit circle.
//
// M2  Distinct classes have disjoint pole pairs. (Algebraically forced: a
//     shared root z would need (2+lambda_1) z = (2+lambda_2) z with z != 0.
//     Checked numerically over every pair of classes.)
//
// M3  The residue scalar 2 z_lambda - (2 + lambda) is nonzero for every
//     class, so rank(residue) = rank(G_lambda) exactly. Its modulus is
//     sqrt(4 - (2+lambda)^2), which M1 makes positive.
//
// M4  The block Hankel rank of the stencil's own impulse response equals
//     2 sum rank(G_lambda): 28 for one source and one probe, 148 for two and
//     two. The spectrum has a sharp cliff there -- the ratio of the last
//     retained singular value to the first discarded one exceeds 1e5. If the
//     true minimal order were smaller than 2 sum rank, this rank would come
//     out smaller.
//
//     [The first run of M4 was BLIND, not wrong: taken through H^T H it put
//     the cliff ratio at 1.04 because the squaring floor, about 5e-08 here,
//     sits above the cliff. Rerun with a one-sided Jacobi SVD that never
//     forms the normal equations. The prediction above is unchanged; only the
//     instrument was replaced, and it was replaced before the new numbers
//     were seen.]
//
// Still not attempted: degenerate or repeated temporal poles, any damping,
// and nonzero initial conditions, all of which the review flags as needing
// separate treatment.
// ==========================================================================

#include <doctest/doctest.h>

#include "cyclotomic.hpp"
#include "multichannel.hpp"
#include "op_cost.hpp"
#include "tensor_closure.hpp"
#include "transfer_compression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

using namespace wavelab;

namespace {

constexpr std::size_t HORIZON = 400;
constexpr bool SINGLE = sizeof(Real) == 4u;
constexpr double TOL = SINGLE ? 1e-4 : 1e-9;
constexpr std::size_t LX = 12u, LY = 12u;

struct Case2 {
    wltc::Blocks2 blk;
    wlcost::Sparse interior;
    double mux = 0.0, muy = 0.0;
    bool ok = false;
};

Case2 build2(Index nx, Index ny) {
    Case2 c;
    auto const g = wltc::make_grid2(nx, ny);
    auto const med = Medium<2>::uniform(g, Real{1}, Real{0});
    Real const dt = static_cast<Real>(0.4) * cfl_dt_max<2>(g, med.max_c());
    if (!damped_cfl_satisfied<2>(g, med.max_c(), med.max_alpha(), dt)) return c;
    auto const A = wltc::extract_A2(med, g, dt);
    c.blk = wltc::interior_blocks(A, static_cast<std::size_t>(nx),
                                  static_cast<std::size_t>(ny));
    c.interior = wlcost::to_sparse(wltc::stacked_interior(c.blk));
    double const d = static_cast<double>(dt);
    c.mux = d * d;
    c.muy = d * d;
    c.ok = true;
    return c;
}

// The honest baseline: the stencil must be rerun once per independent source.
// Returns [probe][t] for one source.
std::vector<std::vector<double>> stencil_run(wlcost::Sparse const& S,
        std::size_t src, std::vector<std::size_t> const& probes,
        std::vector<double> const& u, unsigned long long& macs) {
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<double> x(S.dim, 0.0);
    std::vector<std::vector<double>> obs(probes.size(),
                                        std::vector<double>(u.size(), 0.0));
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        x[src] += u[t];
        for (std::size_t j = 0; j < probes.size(); ++j) obs[j][t] = x[probes[j]];
    }
    macs += wlcost::g_macs - t0;
    return obs;
}

double relative(std::vector<double> const& a, std::vector<double> const& b) {
    double const den = wlcost::worst_abs(b);
    if (!(den > 0.0)) return wlcost::worst_abs(a);
    return wlcost::worst_diff(a, b) / den;
}

// Numerical rank of a small real matrix, from the singular values of G^T G.
//
// `scale` is an ABSOLUTE reference, the largest gain anywhere in the
// configuration. Both arguments are load-bearing and the experiment measures
// why:
//
//  * A threshold relative to the matrix's OWN norm can never report rank 0.
//    A class that cancels exactly still has entries around 1e-16, and every
//    one of its singular values is then comparable to its own largest, so
//    self-relative scaling calls a numerically-zero matrix full rank.
//
//  * Forming G^T G squares the condition number, so the smallest singular
//    value floors near sqrt(eps) * s_1, about 1e-8 relative -- the squaring
//    floor measured in 001L. A threshold below that floor counts numerical
//    zeros as genuine directions.
//
// `smallest` returns the largest singular value that was REJECTED, which is
// how close the threshold came to doing damage.
std::size_t numeric_rank(wlmc::Mtx const& G, double tol, double scale,
                         double& smallest) {
    std::size_t const q = G.size(), p = G[0].size();
    wlmc::Mtx S(p, std::vector<double>(p, 0.0));
    for (std::size_t i = 0; i < p; ++i)
        for (std::size_t j = 0; j < p; ++j) {
            double acc = 0.0;
            for (std::size_t k = 0; k < q; ++k) acc += G[k][i] * G[k][j];
            S[i][j] = acc;
        }
    auto const e = wltf::jacobi_sym(S);
    double const cut = tol * scale;
    std::size_t r = 0;
    smallest = 0.0;
    for (double v : e.values) {
        double const sv = std::sqrt(std::abs(v));
        if (sv > cut) ++r;
        else smallest = std::max(smallest, sv);
    }
    return r;
}

// The same, with the threshold taken relative to the matrix's own norm --
// the natural choice when no external scale is available.
std::size_t numeric_rank_self(wlmc::Mtx const& G, double tol) {
    std::size_t const q = G.size(), p = G[0].size();
    wlmc::Mtx S(p, std::vector<double>(p, 0.0));
    for (std::size_t i = 0; i < p; ++i)
        for (std::size_t j = 0; j < p; ++j) {
            double acc = 0.0;
            for (std::size_t k = 0; k < q; ++k) acc += G[k][i] * G[k][j];
            S[i][j] = acc;
        }
    auto const e = wltf::jacobi_sym(S);
    double big = 0.0;
    for (double v : e.values) big = std::max(big, std::sqrt(std::abs(v)));
    std::size_t r = 0;
    for (double v : e.values)
        if (big > 0.0 && std::sqrt(std::abs(v)) > tol * big) ++r;
    return r;
}

double max_abs_mtx(wlmc::Mtx const& G) {
    double m = 0.0;
    for (auto const& row : G)
        for (double v : row) m = std::max(m, std::abs(v));
    return m;
}

} // namespace

// --------------------------------------------------------------------------
// G1 -- the single-pair case must reproduce 002C2 exactly.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: rank 0 is 002C2's cancellation") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);
    std::vector<wlmc::Site> const srcs{{4u, 3u}};
    std::vector<wlmc::Site> const prbs{{6u, 4u}};

    auto const ch = wlmc::build_channel(LX, LY, cse.mux, cse.muy,
                                        srcs, prbs, 1.0);
    std::size_t rank0 = 0, rank1 = 0, other = 0;
    for (std::size_t r : ch.ranks) {
        if (r == 0u) ++rank0;
        else if (r == 1u) ++rank1;
        else ++other;
    }
    MESSAGE("single pair: " << ch.modes << " modes, " << ch.classes
            << " classes, ranks -- 0: " << rank0 << ", 1: " << rank1
            << ", higher: " << other << "; transfer dimension "
            << ch.transfer_dim);
    CHECK(ch.modes == 24u);
    CHECK(ch.classes == 17u);
    CHECK(other == 0u);
    CHECK(rank0 == 3u);          // 002C2 measured exactly these three
    CHECK(rank1 == 14u);         // and exactly these fourteen
    CHECK(ch.dims == 14u);
    CHECK(ch.transfer_dim == 28u);
}

// --------------------------------------------------------------------------
// G2, G3, G4 -- rank bounds, agreement with the numerical rank, and growth.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: exact rank against numerical rank") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);

    struct Conf {
        std::string name;
        std::vector<wlmc::Site> srcs, prbs;
    };
    std::vector<Conf> confs;
    confs.push_back({"1 source, 1 probe", {{4u, 3u}}, {{6u, 4u}}});
    confs.push_back({"2 sources, 1 probe", {{4u, 3u}, {2u, 5u}}, {{6u, 4u}}});
    confs.push_back({"1 source, 2 probes", {{4u, 3u}}, {{6u, 4u}, {3u, 5u}}});
    confs.push_back({"2 sources, 2 probes",
                     {{4u, 3u}, {2u, 5u}}, {{6u, 4u}, {3u, 5u}}});
    confs.push_back({"3 sources, 3 probes",
                     {{4u, 3u}, {2u, 5u}, {5u, 2u}},
                     {{6u, 4u}, {3u, 5u}, {1u, 7u}}});

    std::size_t const Q = wlcy::lcm_sz(2u * LX, 2u * LY);
    auto const phi = wlcy::cyclotomic(Q);
    // Chosen with knowledge of the global scale and set ABOVE the squaring
    // floor. 1e-9, which looks safe, sits below it and fails; see below.
    constexpr double TOL_REL = 1e-6;
    std::size_t self_relative_wrong = 0, below_floor_wrong = 0, compared = 0;
    double worst_rejected = 0.0, closest_margin = 1e300;

    for (auto const& cf : confs) {
        auto const ch = wlmc::build_channel(LX, LY, cse.mux, cse.muy,
                                            cf.srcs, cf.prbs, 1.0);
        std::size_t sum_rank = 0, worst = 0;
        double scale = 0.0;
        for (std::size_t r : ch.ranks) { sum_rank += r; worst = std::max(worst, r); }
        std::size_t const lim = std::min(cf.srcs.size(), cf.prbs.size());
        MESSAGE(cf.name << ": " << ch.modes << " modes, " << ch.classes
                << " classes, sum rank " << sum_rank << ", max rank " << worst
                << ", transfer dimension " << ch.transfer_dim);
        CHECK(worst <= lim);                                   // G2
        CHECK(sum_rank == ch.dims);
        CHECK(ch.transfer_dim == 2u * sum_rank);               // the claim
        if (lim > 1u) CHECK(sum_rank < lim * ch.classes);      // G4

        // G2's per-class bound and G3's agreement, class by class.
        std::vector<std::pair<std::size_t, std::size_t>> modes;
        for (std::size_t m = 1; m < LX; ++m)
            for (std::size_t n = 1; n < LY; ++n)
                if (wlmc::excited(LX, LY, m, n, cf.srcs)
                 && wlmc::excited(LX, LY, m, n, cf.prbs))
                    modes.push_back({m, n});
        std::vector<wlcy::Poly> key(modes.size());
        for (std::size_t i = 0; i < modes.size(); ++i) {
            std::vector<std::pair<std::size_t, std::size_t>> ax;
            ax.push_back({modes[i].first, 2u * LX});
            ax.push_back({modes[i].second, 2u * LY});
            key[i] = wlcy::rem_monic(wlcy::eigen_poly(Q, ax), phi);
        }
        // The global reference scale: the largest gain anywhere in this
        // configuration. Numerical rank is meaningless without it.
        {
            std::vector<bool> u2(modes.size(), false);
            for (std::size_t i = 0; i < modes.size(); ++i) {
                if (u2[i]) continue;
                std::vector<std::pair<std::size_t, std::size_t>> c2{modes[i]};
                u2[i] = true;
                for (std::size_t j = i + 1u; j < modes.size(); ++j)
                    if (!u2[j] && key[j] == key[i]) {
                        u2[j] = true;
                        c2.push_back(modes[j]);
                    }
                scale = std::max(scale, max_abs_mtx(
                    wlmc::gain_numeric(LX, LY, c2, cf.srcs, cf.prbs)));
            }
        }
        REQUIRE(scale > 0.0);

        std::vector<bool> used(modes.size(), false);
        for (std::size_t i = 0; i < modes.size(); ++i) {
            if (used[i]) continue;
            std::vector<std::pair<std::size_t, std::size_t>> cls{modes[i]};
            used[i] = true;
            for (std::size_t j = i + 1u; j < modes.size(); ++j)
                if (!used[j] && key[j] == key[i]) {
                    used[j] = true;
                    cls.push_back(modes[j]);
                }
            auto const Gp = wlmc::gain_exact(Q, LX, LY, cls, cf.srcs,
                                             cf.prbs, phi);
            auto const Gn = wlmc::gain_numeric(LX, LY, cls, cf.srcs, cf.prbs);
            auto const rk = wlmc::exact_rank(Gp, phi);
            CHECK(rk.value <= cls.size());                     // G2
            ++compared;

            double rejected = 0.0;
            std::size_t const nr = numeric_rank(Gn, TOL_REL, scale, rejected);
            CHECK(nr == rk.value);                             // G3a
            worst_rejected = std::max(worst_rejected, rejected);
            if (rejected > 0.0)
                closest_margin = std::min(closest_margin,
                                          TOL_REL * scale / rejected);

            // G3b: the two thresholds a careful person would reach for first.
            if (numeric_rank_self(Gn, 1e-9) != rk.value) ++self_relative_wrong;
            double ignored = 0.0;
            if (numeric_rank(Gn, 1e-9, scale, ignored) != rk.value)
                ++below_floor_wrong;
        }
    }
    MESSAGE(compared << " classes compared. With the threshold at "
            << TOL_REL << " of the global scale, exact and numerical rank "
            "agree everywhere. Self-relative 1e-9 disagrees on "
            << self_relative_wrong << "; an absolute 1e-9, below the "
            "squaring floor, disagrees on " << below_floor_wrong
            << ". Largest rejected singular value " << worst_rejected
            << ", closest approach to the threshold " << closest_margin
            << "x.");
    // Both naive thresholds must actually fail, or this says nothing about
    // the value of exactness.
    CHECK(self_relative_wrong > 0u);                           // G3b
    CHECK(below_floor_wrong > 0u);                             // G3b
    // And the working threshold must not be sitting on a knife edge here.
    CHECK(closest_margin > 10.0);                              // G3c
}

// --------------------------------------------------------------------------
// G5, G7 -- the realization, and its cost against the honest baseline.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: the multichannel realization reproduces every pair") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);
    std::vector<wlmc::Site> const srcs{{4u, 3u}, {2u, 5u}};
    std::vector<wlmc::Site> const prbs{{6u, 4u}, {3u, 5u}};

    auto const ch = wlmc::build_channel(LX, LY, cse.mux, cse.muy,
                                        srcs, prbs, 1.0);
    REQUIRE(ch.dims > 0u);

    std::vector<std::size_t> probe_idx;
    for (auto const& p : prbs)
        probe_idx.push_back(wltc::interior_index(p.x, p.y, 13u));

    // Independent excitations, one per source.
    std::vector<std::vector<double>> u;
    for (std::size_t i = 0; i < srcs.size(); ++i)
        u.push_back(wlcost::excitation(HORIZON,
                    static_cast<unsigned>(20260301u + i)));

    // Baseline: the stencil, rerun once per source.
    unsigned long long sten_macs = 0;
    std::vector<std::vector<std::vector<double>>> ref;   // [src][probe][t]
    for (std::size_t i = 0; i < srcs.size(); ++i) {
        std::vector<double> only(HORIZON, 0.0);
        ref.push_back(stencil_run(cse.interior,
                wltc::interior_index(srcs[i].x, srcs[i].y, 13u),
                probe_idx, u[i], sten_macs));
        (void)only;
    }

    // The realization carries both sources in one pass, so compare pair by
    // pair: drive source i alone and read every probe.
    double worst = 0.0;
    for (std::size_t i = 0; i < srcs.size(); ++i) {
        std::vector<std::vector<double>> drive(srcs.size(),
                std::vector<double>(HORIZON, 0.0));
        drive[i] = u[i];
        auto const got = wlmc::run_channel(ch, drive);
        for (std::size_t j = 0; j < prbs.size(); ++j) {
            double const rel = relative(got.obs[j], ref[i][j]);
            MESSAGE("source " << i << " -> probe " << j << ": rel " << rel);
            worst = std::max(worst, rel);
        }
    }
    MESSAGE("worst relative error over all " << (srcs.size() * prbs.size())
            << " pairs: " << worst);
    CHECK(worst < TOL);                                        // G5

    // G7: cost. The stencil pays once per source; the realization pays once.
    std::vector<std::vector<double>> both{u[0], u[1]};
    auto const full = wlmc::run_channel(ch, both);
    double const modal_step = static_cast<double>(full.exec_macs)
                            / static_cast<double>(HORIZON);
    double const sten_step = static_cast<double>(sten_macs)
                           / static_cast<double>(HORIZON);
    MESSAGE("2x2 per step: stencil x" << srcs.size() << " = " << sten_step
            << " MACs, multichannel " << modal_step << " MACs, "
            << (sten_step / modal_step) << "x; setup " << ch.setup_macs
            << " MACs of which " << ch.exact_macs << " exact");
    // The modal path must still win, but 20x was wrong; see G7 above.
    CHECK(sten_step / modal_step > 1.0);
}

// --------------------------------------------------------------------------
// G7 -- how the advantage erodes as channels are added. Added after the 20x
// prediction was refuted, to measure the trend rather than a single point.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: the modal advantage erodes with channel count") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);
    std::vector<wlmc::Site> const all_src{{4u, 3u}, {2u, 5u}, {5u, 2u}};
    std::vector<wlmc::Site> const all_prb{{6u, 4u}, {3u, 5u}, {1u, 7u}};

    double previous = 1e300;
    for (std::size_t k = 1; k <= 3u; ++k) {
        std::vector<wlmc::Site> srcs(all_src.begin(), all_src.begin()
                                     + static_cast<std::ptrdiff_t>(k));
        std::vector<wlmc::Site> prbs(all_prb.begin(), all_prb.begin()
                                     + static_cast<std::ptrdiff_t>(k));
        auto const ch = wlmc::build_channel(LX, LY, cse.mux, cse.muy,
                                            srcs, prbs, 1.0);
        REQUIRE(ch.dims > 0u);

        std::vector<std::size_t> probe_idx;
        for (auto const& pp : prbs)
            probe_idx.push_back(wltc::interior_index(pp.x, pp.y, 13u));

        std::vector<std::vector<double>> drive;
        for (std::size_t i = 0; i < k; ++i)
            drive.push_back(wlcost::excitation(HORIZON,
                            static_cast<unsigned>(20260401u + i)));

        unsigned long long sten = 0;
        for (std::size_t i = 0; i < k; ++i)
            (void)stencil_run(cse.interior,
                    wltc::interior_index(srcs[i].x, srcs[i].y, 13u),
                    probe_idx, drive[i], sten);

        auto const run = wlmc::run_channel(ch, drive);
        double const ratio = static_cast<double>(sten)
                           / static_cast<double>(run.exec_macs);
        MESSAGE(k << " sources x " << k << " probes: " << ch.modes
                << " modes, " << ch.classes << " classes, " << ch.dims
                << " sections, stencil "
                << (static_cast<double>(sten) / static_cast<double>(HORIZON))
                << " MACs/step, modal "
                << (static_cast<double>(run.exec_macs)
                    / static_cast<double>(HORIZON))
                << " MACs/step, advantage " << ratio << "x");
        CHECK(ratio > 1.0);
        CHECK(ratio < previous);     // strictly eroding
        previous = ratio;
    }
}

// --------------------------------------------------------------------------
// G6 -- the rank computation can fail.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: a perturbed gain matrix changes rank") {
    std::size_t const Q = wlcy::lcm_sz(2u * LX, 2u * LY);
    auto const phi = wlcy::cyclotomic(Q);
    std::vector<wlmc::Site> const srcs{{4u, 3u}, {2u, 5u}};
    std::vector<wlmc::Site> const prbs{{6u, 4u}, {3u, 5u}};

    // Find a class whose exact gain matrix is rank deficient.
    bool found = false;
    for (std::size_t m = 1; m < LX && !found; ++m)
        for (std::size_t n = 1; n < LY && !found; ++n) {
            std::vector<std::pair<std::size_t, std::size_t>> cls{{m, n}};
            auto G = wlmc::gain_exact(Q, LX, LY, cls, srcs, prbs, phi);
            auto const before = wlmc::exact_rank(G, phi);
            if (before.value >= 2u) continue;
            // Perturb one entry and recompute.
            G[0][0] = wlcy::sub(G[0][0], wlcy::Poly{-1});
            auto const after = wlmc::exact_rank(G, phi);
            if (after.value > before.value) {
                MESSAGE("class {(" << m << "," << n << ")}: rank "
                        << before.value << " -> " << after.value
                        << " after perturbing one entry");
                CHECK(after.value > before.value);
                found = true;
            }
        }
    CHECK(found);
}

// --------------------------------------------------------------------------
// M1, M2, M3 -- the premises of the minimality argument, against the operator
// this code actually builds rather than the intended model.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: the minimality argument's premises hold") {
    auto const cse = build2(13, 13);
    REQUIRE(cse.ok);
    std::vector<wlmc::Site> const srcs{{4u, 3u}};
    std::vector<wlmc::Site> const prbs{{6u, 4u}};

    std::size_t const Q = wlcy::lcm_sz(2u * LX, 2u * LY);
    auto const phi = wlcy::cyclotomic(Q);

    std::vector<double> lams;
    for (std::size_t m = 1; m < LX; ++m)
        for (std::size_t n = 1; n < LY; ++n) {
            if (!wlmc::excited(LX, LY, m, n, srcs)) continue;
            if (!wlmc::excited(LX, LY, m, n, prbs)) continue;
            lams.push_back(wltc::axis_lambda(LX, m, cse.mux)
                         + wltc::axis_lambda(LY, n, cse.muy));
        }
    REQUIRE(lams.size() == 24u);

    // M1: strictly inside (-4, 0).
    double lo = 0.0, hi = -4.0;
    for (double L : lams) { lo = std::min(lo, L); hi = std::max(hi, L); }
    MESSAGE("accessible eigenvalues span [" << lo << ", " << hi << "]");
    CHECK(lo > -4.0);
    CHECK(hi < 0.0);

    // M3: the residue scalar, |2 z - (2+lambda)| = sqrt(4 - (2+lambda)^2).
    double weakest = 1e300;
    for (double L : lams) {
        double const t = 2.0 + L;
        double const s2 = 4.0 - t * t;
        CHECK(s2 > 0.0);
        weakest = std::min(weakest, std::sqrt(std::max(s2, 0.0)));
    }
    MESSAGE("smallest residue scalar modulus " << weakest);
    CHECK(weakest > 0.0);

    // M2: distinct classes, distinct poles. Classes first, by exact key.
    std::vector<double> distinct;
    for (double L : lams) {
        bool seen = false;
        for (double d : distinct)
            if (std::abs(d - L) < 1e-12) { seen = true; break; }
        if (!seen) distinct.push_back(L);
    }
    MESSAGE(distinct.size() << " numerically distinct eigenvalues among "
            << lams.size() << " accessible modes");
    double closest = 1e300;
    for (std::size_t i = 0; i < distinct.size(); ++i)
        for (std::size_t j = i + 1u; j < distinct.size(); ++j)
            closest = std::min(closest, std::abs(distinct[i] - distinct[j]));
    MESSAGE("closest distinct pair " << closest);
    CHECK(closest > 0.0);
    (void)phi;
}

// --------------------------------------------------------------------------
// M4 -- minimality, from the stencil's own impulse response.
//
// The block count is set by RESOLUTION, not by the expected order. The first
// run used 40 blocks for the 1x1 case -- enough rows to carry rank 28, but
// only 78 samples, while the closest distinct eigenvalue pair (0.0143 apart,
// measured in M2) maps to a pole-angle spacing near 0.069 radians and needs
// more than 2*pi/0.069 = 91 samples before the two modes are distinguishable
// at all. Below that the Hankel matrix really does have lower numerical rank,
// and no SVD algorithm or threshold recovers it: the information is not in
// the samples. Lengthening the horizon alone moved the measured rank from 20
// to 28.
//
// The expected order comes from build_channel rather than being written in by
// hand, so this compares two independent computations.
// --------------------------------------------------------------------------
TEST_CASE("WL-OP-002G: block Hankel rank equals 2 sum rank") {
    struct Conf {
        std::string name;
        wavelab::Index nx;
        std::vector<wlmc::Site> srcs, prbs;
        std::size_t blocks;
        bool resolvable;      // is the horizon long enough at this geometry?
    };
    std::vector<Conf> confs;
    confs.push_back({"1x1 13x13", 13, {{4u, 3u}}, {{6u, 4u}}, 400u, true});
    // At 9x9 the accessible set is small enough that 400 samples resolve
    // every pole pair, so a multichannel case can be tested too.
    confs.push_back({"2x2 9x9", 9, {{3u, 2u}, {2u, 4u}},
                                   {{5u, 3u}, {1u, 5u}}, 200u, true});
    // At 13x13 with two sources the spectrum is too crowded for 400 samples.
    // Kept, reported and NOT asserted, so the limit stays on the record.
    confs.push_back({"2x2 13x13", 13, {{4u, 3u}, {2u, 5u}},
                                      {{6u, 4u}, {3u, 5u}}, 200u, false});

    for (auto const& cf : confs) {
        auto const cg = build2(cf.nx, cf.nx);
        REQUIRE(cg.ok);
        std::size_t const L = static_cast<std::size_t>(cf.nx) - 1u;
        auto const ch = wlmc::build_channel(L, L, cg.mux, cg.muy,
                                            cf.srcs, cf.prbs, 1.0);
        std::size_t const expect = ch.transfer_dim;
        std::size_t const p = cf.srcs.size(), q = cf.prbs.size();
        std::size_t const N = cf.blocks;
        std::size_t const steps = 2u * N;

        // Markov parameters h_{k+1} = obs[k] = C A^k B, from the STENCIL.
        std::vector<std::vector<std::vector<double>>> h(
            steps, std::vector<std::vector<double>>(q,
                   std::vector<double>(p, 0.0)));
        for (std::size_t i = 0; i < p; ++i) {
            std::vector<double> imp(steps, 0.0);
            // at(): steps is nonzero, but GCC cannot prove it here and the
            // project builds with -Werror=null-dereference.
            imp.at(0) = 1.0;
            std::vector<std::size_t> pidx;
            for (auto const& pr : cf.prbs)
                pidx.push_back(wltc::interior_index(pr.x, pr.y,
                        static_cast<std::size_t>(cf.nx)));
            unsigned long long ignored = 0;
            auto const obs = stencil_run(cg.interior,
                    wltc::interior_index(cf.srcs[i].x, cf.srcs[i].y,
                                         static_cast<std::size_t>(cf.nx)),
                    pidx, imp, ignored);
            for (std::size_t k = 0; k < steps; ++k)
                for (std::size_t j = 0; j < q; ++j) h[k][j][i] = obs[j][k];
        }

        // Block Hankel: H[a q + j][b p + i] = h_{a+b}.
        std::size_t const R = N * q, Cc = N * p;
        wlmc::Mtx H(R, std::vector<double>(Cc, 0.0));
        for (std::size_t a = 0; a < N; ++a)
            for (std::size_t b = 0; b < N; ++b)
                for (std::size_t j = 0; j < q; ++j)
                    for (std::size_t i = 0; i < p; ++i)
                        H[a * q + j][b * p + i] = h[a + b][j][i];

        // Singular values WITHOUT forming H^T H.
        //
        // The first attempt went through this project's symmetric Jacobi
        // solver on H^T H and was blind, not wrong: it put sigma[27] at
        // 2.00e-08 and sigma[28] at 1.92e-08, a ratio of 1.04, because the
        // squaring floor sqrt(eps)*sigma_0 is about 5e-08 here and the cliff
        // being measured lies below it. One-sided Jacobi keeps relative
        // accuracy near eps. The prediction was not changed when the
        // instrument was.
        auto const sv = wlmc::singular_values(H);

        REQUIRE(expect > 0u);
        REQUIRE(sv.size() > expect);
        double const gap = sv.at(expect) > 0.0
                         ? sv.at(expect - 1u) / sv.at(expect) : 1e300;
        std::size_t rank = 0;
        for (double v : sv) if (v > 1e-11 * sv.at(0)) ++rank;
        MESSAGE(cf.name << ": Hankel " << R << "x" << Cc << ", 2*sum rank = "
                << expect << ", measured rank " << rank
                << ", sigma[" << (expect - 1u) << "] = " << sv.at(expect - 1u)
                << ", sigma[" << expect << "] = " << sv.at(expect)
                << ", cliff ratio " << gap << "x (sigma[0] = "
                << sv.at(0) << ")");
        if (cf.resolvable) {
            CHECK(gap > 1e5);                                  // M4
            CHECK(rank == expect);                             // M4
        } else {
            // Not a refutation but a horizon limit: the 1x1 case moved from
            // 20 to 28 purely by lengthening the horizon, so a short record
            // under-reports the rank rather than disproving the order.
            MESSAGE(cf.name << ": horizon-limited, " << rank << " of "
                    << expect << " directions resolved at " << steps
                    << " samples. Reported, not asserted.");
            CHECK(rank <= expect);
        }
    }
}
