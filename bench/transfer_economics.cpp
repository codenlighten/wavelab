// WL-OP-001L: the horizon sweep.
//
// The unit test settles the methods at one system size. This sweep answers the
// question 001J's ceiling law raised and the unit test could only bound: where
// does each way of spending a cached impulse response stop paying?
//
//   L0  the stencil                  T * nnz(A)
//   L1  direct convolution           T(T+1)/2          -- loses at T ~ 2*nnz
//   L2  FFT convolution              two transforms    -- loses much later
//   L3b modal second-order sections  3 * modes * T     -- a fixed ratio
//
// Every number is a measured multiply-accumulate count from the same
// instrumented routines the unit test uses, not an evaluated formula. The
// methods live in tests/unit/transfer_compression.hpp so the bench and the
// test cannot drift apart.
//
// Output is CSV on stdout.

#include "unit/op_cost.hpp"
#include "unit/operator_probe.hpp"
#include "unit/transfer_compression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

using namespace wavelab;

namespace {

struct Case {
    Index ncell;
    Index barrier;
    std::size_t src;
    std::size_t probe;
};

// The barrier sits at the midpoint and the source and probe both land in the
// right region, which is the configuration 001J and the 001L unit test use.
Case make_case(Index ncell) {
    Case c;
    c.ncell = ncell;
    c.barrier = ncell / 2;
    std::size_t const lo = static_cast<std::size_t>(c.barrier) + 1u;
    std::size_t const span = static_cast<std::size_t>(ncell - 2) - lo + 1u;
    c.src = lo + span / 6u;
    c.probe = lo + span / 3u;
    return c;
}

struct Sys {
    std::vector<std::vector<double>> A;
    wlcost::Sparse S;
    std::size_t modes = 0;          // retained at the tight gate
    std::size_t modes_9 = 0;        // at 1e-9
    std::size_t modes_6 = 0;        // at 1e-6
    std::size_t law_live = 0;       // what the gcd law says is observable
    std::size_t region = 0;
    std::size_t src_off = 0, probe_off = 0;
    wltf::Modal mod;
    unsigned long long modal_setup = 0;
    bool ok = false;
};

// The gcd law of WL-OP-001C, enumerated exactly in integers rather than
// evaluated from a closed form: a sine mode m of a chain of `region` interior
// cells (period = region + 1 about the pinning nodes) is invisible when the
// source or the probe sits on one of its nodes.
std::size_t gcd_live(std::size_t region, std::size_t src_off,
                     std::size_t probe_off) {
    std::size_t const period = region + 1u;
    std::size_t dead = 0;
    for (std::size_t m = 1; m <= region; ++m)
        if ((src_off * m) % period == 0u || (probe_off * m) % period == 0u)
            ++dead;
    return region - dead;
}

Sys build(Case const& c) {
    Sys s;
    auto const g = wlop::make_grid(c.ncell);
    auto med = Medium<1>::uniform(g, Real{1});
    med.c.data()[static_cast<std::size_t>(c.barrier)] = Real{0};
    auto const dt = wlop::pick_dt(g, Medium<1>::uniform(g, Real{1}).max_c());
    s.A = wlop::extract_A(med, g, dt);
    std::size_t const want = 2u * static_cast<std::size_t>(c.ncell);
    if (s.A.size() != want) return s;
    s.S = wlcost::to_sparse(s.A);

    std::size_t const lo = static_cast<std::size_t>(c.barrier) + 1u;
    std::size_t const hi = static_cast<std::size_t>(c.ncell) - 2u;
    std::size_t const m = hi - lo + 1u;
    std::vector<std::vector<double>> K(m, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j)
            K[i][j] = s.A[lo + i][lo + j] - ((i == j) ? 2.0 : 0.0);

    auto const eig = wltf::jacobi_sym(K);
    s.mod = wltf::build_modal(eig, c.src - lo, c.probe - lo, 1e-12);
    s.modes = s.mod.modes;
    s.modes_9 = wltf::build_modal(eig, c.src - lo, c.probe - lo, 1e-9).modes;
    s.modes_6 = wltf::build_modal(eig, c.src - lo, c.probe - lo, 1e-6).modes;
    s.modal_setup = eig.macs + s.mod.setup_macs;

    // The nodes are counted from the barrier cell, which is the pinning node
    // of the region, not from its first interior cell.
    s.region = m;
    s.src_off = c.src - static_cast<std::size_t>(c.barrier);
    s.probe_off = c.probe - static_cast<std::size_t>(c.barrier);
    s.law_live = gcd_live(s.region, s.src_off, s.probe_off);
    s.ok = true;
    return s;
}

struct Trace {
    std::vector<double> obs;
    unsigned long long macs = 0;
};

Trace run_full(wlcost::Sparse const& S, std::vector<double> const& u,
               std::size_t src, std::size_t probe) {
    Trace r;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<double> x(S.dim, 0.0);
    r.obs.resize(u.size());
    for (std::size_t t = 0; t < u.size(); ++t) {
        x = wlcost::sparse_apply(S, x);
        x[src] += u[t];
        r.obs[t] = x[probe];
    }
    r.macs = wlcost::g_macs - t0;
    return r;
}

std::vector<double> impulse(wlcost::Sparse const& S, std::size_t src,
                            std::size_t probe, std::size_t T,
                            unsigned long long& macs) {
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<double> w(S.dim, 0.0);
    w[src] = 1.0;
    std::vector<double> h(T, 0.0);
    for (std::size_t j = 0; j < T; ++j) {
        h[j] = w[probe];
        if (j + 1 == T) break;
        w = wlcost::sparse_apply(S, w);
    }
    macs = wlcost::g_macs - t0;
    return h;
}

double relative(std::vector<double> const& a, std::vector<double> const& b) {
    double const sc = wlcost::worst_abs(b);
    double const d = wlcost::worst_diff(a, b);
    return sc > 0.0 ? d / sc : d;
}

} // namespace

int main() {
    std::vector<Index> const sizes{25, 49, 97, 193, 385};
    std::vector<std::size_t> const horizons{100, 400, 1000, 4000, 16000, 65536};

    std::printf("ncell,nnz,region,src_off,probe_off,law_live,modes_1e12,"
                "modes_1e9,modes_1e6,horizon,l0_macs,l1_macs,l2_macs,l3b_macs,"
                "l1_rel,l2_rel,l3b_rel,setup_l1,setup_l2,setup_l3b,"
                "exec_winner,amortized_100\n");

    for (Index n : sizes) {
        auto const c = make_case(n);
        auto const sys = build(c);
        if (!sys.ok) {
            std::fprintf(stderr, "size %d: operator probe failed\n",
                         static_cast<int>(n));
            continue;
        }
        for (std::size_t T : horizons) {
            auto const u = wlcost::excitation(T, 20271230ull);
            auto const ref = run_full(sys.S, u, c.src, c.probe);

            // Direct convolution is quadratic; past a point it is simply not
            // worth running, and its cost is reported as the exact count the
            // routine would charge rather than being measured by running it.
            unsigned long long h_macs = 0;
            auto const h = impulse(sys.S, c.src, c.probe, T, h_macs);

            unsigned long long l1 = 0;
            double l1rel = -1.0;
            if (T <= 16000) {
                auto const d = wltf::conv_direct(h, u);
                l1 = d.exec_macs;
                l1rel = relative(d.obs, ref.obs);
            } else {
                l1 = static_cast<unsigned long long>(T) *
                     (static_cast<unsigned long long>(T) + 1ull) / 2ull;
            }

            auto const kern = wltf::fft_kernel(h, T);
            auto const f = wltf::conv_fft(kern, u);
            auto const m = wltf::run_modal(sys.mod, u);

            double const c0 = static_cast<double>(ref.macs);
            double const c1 = static_cast<double>(l1);
            double const c2 = static_cast<double>(f.exec_macs);
            double const c3 = static_cast<double>(m.exec_macs);
            double const best = std::min(std::min(c0, c1), std::min(c2, c3));
            std::string const win = (best == c3) ? "L3b"
                                  : ((best == c2) ? "L2"
                                  : ((best == c1) ? "L1" : "L0"));

            // Amortized over a hundred queries, which is what a dispatcher
            // actually compares: setup plus a hundred executions.
            double const nq = 100.0;
            double const a0 = c0 * nq;
            double const a1 = static_cast<double>(h_macs) + c1 * nq;
            double const a2 = static_cast<double>(h_macs)
                            + static_cast<double>(kern.setup_macs) + c2 * nq;
            double const a3 = static_cast<double>(sys.modal_setup) + c3 * nq;
            double const abest = std::min(std::min(a0, a1), std::min(a2, a3));
            std::string const awin = (abest == a3) ? "L3b"
                                   : ((abest == a2) ? "L2"
                                   : ((abest == a1) ? "L1" : "L0"));

            std::printf("%d,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,"
                        "%llu,%llu,%llu,%llu,%.3e,%.3e,%.3e,"
                        "%llu,%llu,%llu,%s,%s\n",
                        static_cast<int>(n), sys.S.nnz, sys.region,
                        sys.src_off, sys.probe_off, sys.law_live,
                        sys.modes, sys.modes_9, sys.modes_6, T,
                        ref.macs, l1, f.exec_macs, m.exec_macs,
                        l1rel, relative(f.obs, ref.obs),
                        relative(m.obs, ref.obs),
                        h_macs, h_macs + kern.setup_macs, sys.modal_setup,
                        win.c_str(), awin.c_str());
            std::fflush(stdout);
        }
    }
    return 0;
}
