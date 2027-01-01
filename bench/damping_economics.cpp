// WL-OP-001N -- the economics of compression under nonuniform damping.
//
// For each (medium class, system size) this reports the metrics the review
// asked for: exact reachable dimension, joint operator closure dimension,
// observable mode count, commutator magnitude, weighted symmetry residual,
// modal reconstruction error, certificate/setup cost, execution cost, the
// memory each representation holds, and the break-even query count.
//
// Costs are multiply-accumulates counted inside the arithmetic routines, the
// same unit as 001J and 001L, so the three reports are comparable. The
// baseline is the stencil RESTRICTED TO THE CLOSED REGION -- not the whole
// grid, which is what 001L charged and which flatters every compressed
// method by including cells the observable cannot reach.
//
// Memory is counted bytes of the doubles each representation must hold, not
// resident set size. It is an exact lower bound on working memory and is
// labelled as such; it is not a measurement of the process.

#include "core/grid.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "fdtd/stability.hpp"
#include "medium/medium.hpp"
#include "medium/pml.hpp"

#include "unit/damped_closure.hpp"
#include "unit/op_cost.hpp"
#include "unit/operator_probe.hpp"
#include "unit/transfer_compression.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

using namespace wavelab;

namespace {

enum class Kind {
    Undamped, Hetero, Uniform, Reflect, Piecewise, Random, Pml
};

char const* kind_name(Kind k) {
    switch (k) {
        case Kind::Undamped:  return "undamped";
        case Kind::Hetero:    return "hetero_speed";
        case Kind::Uniform:   return "uniform_damp";
        case Kind::Reflect:   return "reflect_damp";
        case Kind::Piecewise: return "piecewise_damp";
        case Kind::Random:    return "random_damp";
        case Kind::Pml:       return "pml_in_region";
    }
    return "?";
}

struct Setup {
    std::vector<double> c;
    std::vector<double> a;
};

Setup profile(Kind k, std::size_t ns, std::size_t barrier, std::size_t lo,
              std::size_t hi) {
    Setup s;
    s.c.assign(ns, 1.0);
    s.a.assign(ns, 0.0);
    s.c[barrier] = 0.0;
    std::size_t const span = hi - lo + 1u;
    unsigned long long seed = 20260109ull;
    switch (k) {
        case Kind::Undamped:
            break;
        case Kind::Hetero:
            for (std::size_t i = lo; i <= hi; ++i) {
                double const t = static_cast<double>(i - lo)
                               / static_cast<double>(span - 1u);
                s.c[i] = 0.55 + 0.40 * std::sin(6.0 * t + 0.7);
            }
            break;
        case Kind::Uniform:
            for (std::size_t i = 0; i < ns; ++i) s.a[i] = 0.5;
            break;
        case Kind::Reflect:
            for (std::size_t i = lo; i <= hi; ++i) {
                double const d = std::abs(static_cast<double>(i)
                        - static_cast<double>(lo + hi) / 2.0);
                s.a[i] = 0.1 + 0.3 * d / static_cast<double>(span);
            }
            break;
        case Kind::Piecewise:
            for (std::size_t i = lo; i <= hi; ++i)
                s.a[i] = (i < lo + span / 2u) ? 0.2 : 0.6;
            break;
        case Kind::Random:
            for (std::size_t i = lo; i <= hi; ++i) {
                seed = seed * 6364136223846793005ull
                     + 1442695040888963407ull;
                double const r =
                    static_cast<double>((seed >> 33) % 1000u) / 1000.0;
                s.a[i] = 0.05 + 0.55 * r;
            }
            break;
        case Kind::Pml: {
            Grid<1> g;
            g.shape   = IVec<1>{static_cast<Index>(ns)};
            g.spacing = Vec<1>{Real{1}};
            g.origin  = Vec<1>{Real{0}};
            auto med = Medium<1>::uniform(g, Real{1}, Real{0});
            for (std::size_t i = 0; i < ns; ++i)
                med.c.data()[i] = static_cast<Real>(s.c[i]);
            PmlSpec spec;
            spec.cells = static_cast<Index>(span / 4u + 1u);
            apply_pml<1>(med, spec);
            for (std::size_t i = 0; i < ns; ++i)
                s.a[i] = static_cast<double>(med.alpha.data()[i]);
            break;
        }
    }
    return s;
}

std::vector<double> unit_at(std::size_t n, std::size_t i) {
    std::vector<double> v(n, 0.0);
    v[i] = 1.0;
    return v;
}

double max_offdiag(wldc::Mtx const& R) {
    double w = 0.0;
    for (std::size_t i = 0; i < R.size(); ++i)
        for (std::size_t j = 0; j < R.size(); ++j)
            if (i != j) w = std::max(w, std::abs(R[i][j]));
    return w;
}

wltf::Eigen ordered_eigen(wldc::Mtx const& S) {
    auto e = wltf::jacobi_sym(S);
    std::size_t const n = e.values.size();
    std::vector<std::size_t> idx(n);
    for (std::size_t i = 0; i < n; ++i) idx[i] = i;
    for (std::size_t i = 0; i + 1u < n; ++i)
        for (std::size_t j = i + 1u; j < n; ++j)
            if (e.values[idx[j]] > e.values[idx[i]]) {
                std::size_t const t = idx[i]; idx[i] = idx[j]; idx[j] = t;
            }
    wltf::Eigen out;
    out.macs = e.macs;
    out.values.resize(n);
    out.vectors.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        out.values[i]  = e.values[idx[i]];
        out.vectors[i] = e.vectors[idx[i]];
    }
    return out;
}

wltf::Conv run_restricted(wlcost::Sparse const& S, std::size_t src,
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
    std::size_t const sizes[4]  = {25u, 49u, 97u, 193u};
    std::size_t const horizon   = 400u;
    Kind const kinds[7] = {Kind::Undamped, Kind::Hetero, Kind::Uniform,
                           Kind::Reflect, Kind::Piecewise, Kind::Random,
                           Kind::Pml};

    std::printf("kind,n,region,src_off,probe_off,law_modes,eig_modes,"
                "reach_dim,joint_dim,krylov_dim,commutator,k_scale,"
                "weight_resid,offdiag,decay_spread,modal_rel,"
                "stencil_macs_step,modal_macs_step,modal_setup,"
                "closure_macs,eig_macs,stencil_bytes,modal_bytes,"
                "breakeven_queries\n");

    for (Kind k : kinds) {
        for (std::size_t ns : sizes) {
            std::size_t const barrier = (ns - 1u) / 2u;
            std::size_t const lo = barrier + 1u;
            std::size_t const hi = ns - 2u;
            std::size_t const span = hi - lo + 1u;
            std::size_t const L = span + 1u;
            std::size_t const soff = span / 6u + 1u;
            std::size_t const poff = span / 3u + 1u;
            std::size_t const src_r = soff - 1u;
            std::size_t const probe_r = poff - 1u;

            Setup const pr = profile(k, ns, barrier, lo, hi);

            Grid<1> g;
            g.shape   = IVec<1>{static_cast<Index>(ns)};
            g.spacing = Vec<1>{Real{1}};
            g.origin  = Vec<1>{Real{0}};
            auto med = Medium<1>::uniform(g, Real{1}, Real{0});
            for (std::size_t i = 0; i < ns; ++i) {
                med.c.data()[i]     = static_cast<Real>(pr.c[i]);
                med.alpha.data()[i] = static_cast<Real>(pr.a[i]);
            }
            Real const dt = wlop::pick_dt(g, med.max_c());
            if (!damped_cfl_satisfied<1>(g, med.max_c(), med.max_alpha(), dt)) {
                std::fprintf(stderr, "skip %s n=%zu: damped CFL\n",
                             kind_name(k), ns);
                continue;
            }

            auto const A = wlop::extract_A(med, g, dt);
            auto const blk = wldc::region_blocks(A, ns, lo, hi);
            auto const K = wldc::spatial_K(blk);
            auto const Bb = blk.Bb;
            auto const rst = wlcost::to_sparse(wldc::stacked_restricted(blk));

            double const kscale = wldc::max_abs(K);
            double const comm = wldc::commutator_norm(K, Bb);

            // Weighted symmetrization, then the eigenbasis of whichever
            // operator is actually symmetric.
            auto const w = wldc::weight_symmetrize(K);
            double const wresid = w.ok ? w.residual : -1.0;
            wldc::Mtx const& sym = (w.ok && w.residual <= 1e-9 * kscale)
                                 ? w.Ktil : K;
            double win_scale = 1.0, wout_scale = 1.0;
            if (w.ok) {
                win_scale  = 1.0 / std::sqrt(w.s[src_r]);
                wout_scale = std::sqrt(w.s[probe_r]);
            }

            unsigned long long const e0 = wlcost::g_macs;
            auto const eig = ordered_eigen(sym);
            unsigned long long const eig_macs = wlcost::g_macs - e0;

            unsigned long long const m0 = wlcost::g_macs;
            auto const dm = wldc::build_dmodal(eig, Bb, src_r, probe_r, 1e-12,
                                               win_scale, wout_scale);
            unsigned long long const setup = (wlcost::g_macs - m0) + eig_macs;

            auto const R = wldc::congruence(eig, Bb);
            double const off = max_offdiag(R);

            auto const u = wlcost::excitation(horizon, 20260110ull);
            auto const ref = run_restricted(rst, src_r, probe_r, u);
            auto const got = wldc::run_dmodal(dm, u);
            double const rel = relative(got.obs, ref.obs);

            auto const V = wldc::joint_closure(K, Bb, unit_at(span, src_r));
            auto const Kon = wldc::krylov_closure(K, unit_at(span, src_r));

            std::vector<double> b0(2u * span, 0.0);
            b0[src_r] = 1.0;
            std::size_t const reach =
                wlop::krylov_dim(wldc::stacked_restricted(blk), b0);

            double const sten_step = static_cast<double>(rst.nnz);
            double const mod_step = static_cast<double>(got.exec_macs)
                                  / static_cast<double>(horizon);
            double const per_query_gain =
                (sten_step - mod_step) * static_cast<double>(horizon);
            double breakeven = -1.0;
            if (per_query_gain > 0.0)
                breakeven = std::ceil(static_cast<double>(setup)
                                      / per_query_gain);

            // Counted bytes each representation must hold.
            std::size_t const sten_bytes =
                (rst.nnz * (sizeof(double) + sizeof(std::size_t)))
                + 2u * span * sizeof(double);
            std::size_t const mod_bytes =
                dm.modes * 6u * sizeof(double);

            std::printf(
                "%s,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%.6e,%.6e,%.6e,"
                "%.6e,%.6e,%.6e,%.1f,%.1f,%llu,%llu,%llu,%zu,%zu,%.0f\n",
                kind_name(k), ns, span, soff, poff,
                wldc::accessible_modes(L, soff, poff), dm.modes,
                reach, V.dim, Kon.dim, comm, kscale, wresid, off,
                dm.diagspread, rel, sten_step, mod_step, setup,
                V.macs, eig_macs, sten_bytes, mod_bytes, breakeven);
            std::fflush(stdout);
        }
    }

    // The analytic construction, priced against the eigensolver path, on the
    // one medium class where it applies: homogeneous and uniformly damped.
    std::printf("\nanalytic_vs_jacobi\n");
    std::printf("n,region,law_modes,analytic_modes,analytic_setup,"
                "jacobi_setup,ratio\n");
    for (std::size_t ns : {25u, 49u, 97u, 193u, 385u}) {
        std::size_t const barrier = (ns - 1u) / 2u;
        std::size_t const lo = barrier + 1u;
        std::size_t const hi = ns - 2u;
        std::size_t const span = hi - lo + 1u;
        std::size_t const L = span + 1u;
        std::size_t const soff = span / 6u + 1u;
        std::size_t const poff = span / 3u + 1u;

        unsigned long long const a0 = wlcost::g_macs;
        auto const am = wldc::analytic_modal(L, 0.16, 1.0, soff, poff);
        unsigned long long const a_setup = wlcost::g_macs - a0;

        wldc::Mtx T(span, std::vector<double>(span, 0.0));
        for (std::size_t i = 0; i < span; ++i) {
            T[i][i] = -0.32;
            if (i + 1u < span) { T[i][i + 1u] = 0.16; T[i + 1u][i] = 0.16; }
        }
        unsigned long long const j0 = wlcost::g_macs;
        auto const e = wltf::jacobi_sym(T);
        unsigned long long const j_setup = wlcost::g_macs - j0;
        (void)e;

        std::printf("%zu,%zu,%zu,%zu,%llu,%llu,%.1f\n", ns, span,
                    wldc::accessible_modes(L, soff, poff), am.modes,
                    a_setup, j_setup,
                    static_cast<double>(j_setup)
                        / static_cast<double>(a_setup == 0u ? 1u : a_setup));
        std::fflush(stdout);
    }
    return 0;
}
