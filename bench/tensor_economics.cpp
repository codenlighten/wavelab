// WL-OP-002 -- the economics of the analytical tensor construction.
//
// Sweeps 2D grid sizes and source/probe geometries, and spot-checks 3D. For
// each row it reports what the accessibility law predicts, what the modal
// construction actually costs, how far spectral degeneracy collapses it, and
// how all of that compares against the stencil restricted to the interior --
// the honest baseline established in 001N, not the whole-grid one 001L used.
//
// Costs are multiply-accumulates counted inside the arithmetic routines, the
// same unit as 001J, 001L and 001N. The Jacobi comparison is skipped above a
// 225-cell interior because a dense cyclic Jacobi at that size dominates the
// whole sweep's runtime without adding information: its cost is O(n^3) and
// that is already visible at the sizes shown.

#include "core/grid.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "fdtd/stability.hpp"
#include "medium/medium.hpp"

#include "unit/op_cost.hpp"
#include "unit/tensor_closure.hpp"
#include "unit/transfer_compression.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

using namespace wavelab;

namespace {

constexpr std::size_t HORIZON = 400;

wltf::Conv run_interior(wlcost::Sparse const& S, std::size_t src,
                        std::size_t probe, std::vector<double> const& u) {
    wltf::Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<double> x(S.dim, 0.0);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        x[src] += u[t];
        r.obs[t] = x[probe];
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

double relative(std::vector<double> const& a, std::vector<double> const& b) {
    double const den = wlcost::worst_abs(b);
    if (!(den > 0.0)) return wlcost::worst_abs(a);
    return wlcost::worst_diff(a, b) / den;
}

} // namespace

int main() {
    std::printf("dim,n,interior,L,sx,sy,px,py,Mx,My,M_tensor,pct_eliminated,"
                "sec_bit,sec_arith,sec_tol,stencil_macs_step,"
                "modal_macs_step,merged_macs_step,speedup,analytic_setup,"
                "jacobi_setup,setup_ratio,modal_rel,merged_rel,bit_rel,"
                "cycle_residual,stencil_bytes,merged_bytes,breakeven\n");

    std::size_t const sizes[5] = {9u, 13u, 17u, 21u, 25u};

    for (std::size_t ns : sizes) {
        std::size_t const L = ns - 1u;
        std::size_t const span = ns - 2u;
        std::size_t const interior = span * span;

        // Three geometries per size: one chosen to kill many modes (both
        // offsets sharing factors with L), one mixed, one coprime.
        std::size_t const geo[3][4] = {
            {L / 3u, L / 4u, L / 2u, L / 3u},
            {L / 6u + 1u, L / 4u, L / 3u, L / 4u + 1u},
            {1u, 2u, 3u, 5u}
        };

        auto const g = wltc::make_grid2(static_cast<Index>(ns),
                                       static_cast<Index>(ns));
        auto med = Medium<2>::uniform(g, Real{1}, Real{0});
        Real const dt = static_cast<Real>(0.4) * cfl_dt_max<2>(g, med.max_c());
        if (!damped_cfl_satisfied<2>(g, med.max_c(), med.max_alpha(), dt)) {
            std::fprintf(stderr, "skip n=%zu: damped CFL\n", ns);
            continue;
        }
        double const mu = static_cast<double>(dt) * static_cast<double>(dt);

        auto const Aprobe = wltc::extract_A2(med, g, dt);
        auto const blk = wltc::interior_blocks(Aprobe, ns, ns);
        auto const sp = wlcost::to_sparse(wltc::stacked_interior(blk));
        auto const gw = wltc::graph_weights(blk.K);

        unsigned long long jac = 0;
        if (interior <= 225u) {
            unsigned long long const j0 = wlcost::g_macs;
            auto const e = wltf::jacobi_sym(blk.K);
            jac = wlcost::g_macs - j0;
            (void)e;
        }

        auto const u = wlcost::excitation(HORIZON, 20260205ull);

        for (std::size_t k = 0; k < 3u; ++k) {
            std::size_t const sx = geo[k][0], sy = geo[k][1];
            std::size_t const px = geo[k][2], py = geo[k][3];
            if (sx == 0u || sy == 0u || px == 0u || py == 0u) continue;
            if (sx > span || sy > span || px > span || py > span) continue;

            std::size_t const mx = wltc::accessible_axis(L, sx, px);
            std::size_t const my = wltc::accessible_axis(L, sy, py);
            std::size_t const mt = mx * my;
            if (mt == 0u) continue;

            unsigned long long const a0 = wlcost::g_macs;
            auto const sec = wltc::tensor_modal(L, L, mu, mu, sx, sy,
                                                px, py, 1.0);
            unsigned long long const a_setup = wlcost::g_macs - a0;

            auto const bit = wltc::merge_sections(sec, wltc::Merge::Bit, 0.0,
                                                  L, true, mu);
            auto const ar  = wltc::merge_sections(sec, wltc::Merge::Arithmetic,
                                                  0.0, L, true, mu);
            auto const tl  = wltc::merge_sections(sec, wltc::Merge::Tolerance,
                                                  1e-12, L, true, mu);

            auto const ref = run_interior(sp,
                    wltc::interior_index(sx, sy, ns),
                    wltc::interior_index(px, py, ns), u);
            auto const gotm = wltc::run_sections(sec, u);
            auto const gotr = wltc::run_sections(ar, u);
            auto const gotb = wltc::run_sections(bit, u);

            double const sten = static_cast<double>(sp.nnz);
            double const mstep = static_cast<double>(gotm.exec_macs)
                               / static_cast<double>(HORIZON);
            double const rstep = static_cast<double>(gotr.exec_macs)
                               / static_cast<double>(HORIZON);
            double const gain = (sten - rstep) * static_cast<double>(HORIZON);
            double const be = gain > 0.0
                ? std::ceil(static_cast<double>(a_setup) / gain) : -1.0;

            std::printf("2,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%.2f,"
                        "%zu,%zu,%zu,%.1f,%.1f,%.1f,%.2f,%llu,%llu,%.1f,"
                        "%.4e,%.4e,%.4e,%.3e,%zu,%zu,%.0f\n",
                        ns, interior, L, sx, sy, px, py, mx, my, mt,
                        100.0 * (1.0 - static_cast<double>(mt)
                                 / static_cast<double>(interior)),
                        bit.sections, ar.sections, tl.sections,
                        sten, mstep, rstep,
                        rstep > 0.0 ? sten / rstep : 0.0,
                        a_setup, jac,
                        a_setup > 0u ? static_cast<double>(jac)
                                     / static_cast<double>(a_setup) : 0.0,
                        relative(gotm.obs, ref.obs),
                        relative(gotr.obs, ref.obs),
                        relative(gotb.obs, ref.obs),
                        gw.cycle_residual,
                        sp.nnz * (sizeof(double) + sizeof(std::size_t))
                            + 2u * interior * sizeof(double),
                        ar.sections * 5u * sizeof(double), be);
            std::fflush(stdout);
        }
    }

    // Three dimensions, spot-checked at two sizes.
    for (std::size_t ns : {7u, 9u}) {
        std::size_t const L = ns - 1u;
        std::size_t const span = ns - 2u;
        std::size_t const interior = span * span * span;
        auto const g = wltc::make_grid3(static_cast<Index>(ns));
        auto med = Medium<3>::uniform(g, Real{1}, Real{0});
        Real const dt = static_cast<Real>(0.4) * cfl_dt_max<3>(g, med.max_c());
        if (!damped_cfl_satisfied<3>(g, med.max_c(), med.max_alpha(), dt))
            continue;
        double const mu = static_cast<double>(dt) * static_cast<double>(dt);

        auto const A = wltc::extract_A3(med, g, dt);
        auto const blk = wltc::interior_blocks3(A, ns);
        auto const sp = wlcost::to_sparse(wltc::stacked_interior(blk));
        auto const gw = wltc::graph_weights(blk.K);

        std::size_t const sx = 2u, sy = 2u, sz = 3u;
        std::size_t const px = 3u, py = 2u, pz = 2u;
        if (sz > span || pz > span) continue;
        std::size_t const mx = wltc::accessible_axis(L, sx, px);
        std::size_t const my = wltc::accessible_axis(L, sy, py);
        std::size_t const mz = wltc::accessible_axis(L, sz, pz);

        auto const u = wlcost::excitation(HORIZON, 20260206ull);
        unsigned long long const a0 = wlcost::g_macs;
        auto const sec = wltc::tensor_modal3(L, mu, sx, sy, sz,
                                             px, py, pz, 1.0);
        unsigned long long const a_setup = wlcost::g_macs - a0;
        auto const bit = wltc::merge_sections(sec, wltc::Merge::Bit, 0.0,
                                              L, false, mu);
        auto const tl = wltc::merge_sections(sec, wltc::Merge::Tolerance,
                                             1e-12, L, false, mu);
        auto const ref = run_interior(sp,
                wltc::interior_index3(sx, sy, sz, ns),
                wltc::interior_index3(px, py, pz, ns), u);
        auto const gotm = wltc::run_sections(sec, u);
        auto const gotb3 = wltc::run_sections(bit, u);
        double const sten = static_cast<double>(sp.nnz);
        double const mstep = static_cast<double>(gotm.exec_macs)
                           / static_cast<double>(HORIZON);
        double const gain = (sten - mstep) * static_cast<double>(HORIZON);
        double const be = gain > 0.0
            ? std::ceil(static_cast<double>(a_setup) / gain) : -1.0;

        // The arithmetic rule in tensor_closure.hpp is 2D-only and is NOT
        // applied here; the arithmetic column repeats the bit-exact count so
        // the row cannot be read as a certified 3D merge.
        std::printf("3,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%.2f,"
                    "%zu,%zu,%zu,%.1f,%.1f,%.1f,%.2f,%llu,%llu,%.1f,"
                    "%.4e,%.4e,%.4e,%.3e,%zu,%zu,%.0f\n",
                    ns, interior, L, sx, sy, px, py, mx, my,
                    mx * my * mz,
                    100.0 * (1.0 - static_cast<double>(mx * my * mz)
                             / static_cast<double>(interior)),
                    bit.sections, bit.sections, tl.sections,
                    sten, mstep, mstep,
                    mstep > 0.0 ? sten / mstep : 0.0,
                    a_setup, 0ull, 0.0,
                    relative(gotm.obs, ref.obs),
                    relative(gotm.obs, ref.obs),
                    relative(gotb3.obs, ref.obs),
                    gw.cycle_residual,
                    sp.nnz * (sizeof(double) + sizeof(std::size_t))
                        + 2u * interior * sizeof(double),
                    sec.sections * 5u * sizeof(double), be);
        std::fflush(stdout);
    }
    return 0;
}
