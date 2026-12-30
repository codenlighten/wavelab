// WL-OP-001J: the economics sweep.
//
// The unit test pins the cost model and the method relations at one
// configuration. This program sweeps the dimensions the review asked for:
// system size, horizon, repeated queries, accuracy budget.
//
// MAC counts for J0, J1, J2 and J6 are exact by construction rather than
// estimated: each method's cost per step is a fixed count measured once by
// instrumenting the arithmetic, and the total for a horizon is that count
// times the horizon. J6's per-query cost is the exact T(T+1)/2 of a direct
// convolution. Wall-clock time is reported only where it was actually run.
//
// Build:  cmake -B build -DWAVELAB_BUILD_BENCH=ON && cmake --build build
// Run:    ./build/bin/op_economics > bench/op_economics.csv

#include "unit/operator_probe.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <utility>
#include <vector>

using namespace wavelab;
using wlop::extract_A;
using wlop::krylov_basis;
using wlop::make_grid;
using wlop::matvec;
using wlop::norm2;
using wlop::pick_dt;

namespace {

unsigned long long g_macs = 0;

struct Sparse {
    std::vector<std::vector<std::pair<std::size_t, double>>> rows;
    std::size_t nnz = 0;
    std::size_t dim = 0;
};

Sparse to_sparse(std::vector<std::vector<double>> const& A) {
    Sparse s;
    s.dim = A.size();
    s.rows.resize(A.size());
    for (std::size_t i = 0; i < A.size(); ++i)
        for (std::size_t j = 0; j < A[i].size(); ++j)
            if (A[i][j] != 0.0) { s.rows[i].emplace_back(j, A[i][j]); ++s.nnz; }
    return s;
}

std::vector<double> sparse_apply(Sparse const& S, std::vector<double> const& x) {
    g_macs += S.nnz;
    std::vector<double> y(S.rows.size(), 0.0);
    for (std::size_t i = 0; i < S.rows.size(); ++i) {
        double acc = 0.0;
        for (auto const& e : S.rows[i]) acc += e.second * x[e.first];
        y[i] = acc;
    }
    return y;
}

std::vector<double> dense_apply(std::vector<std::vector<double>> const& M,
                                std::vector<double> const& x) {
    if (M.empty()) return {};
    g_macs += M.size() * x.size();
    std::vector<double> y(M.size(), 0.0);
    for (std::size_t i = 0; i < M.size(); ++i) {
        double acc = 0.0;
        for (std::size_t j = 0; j < x.size(); ++j) acc += M[i][j] * x[j];
        y[i] = acc;
    }
    return y;
}

double dot_counted(std::vector<double> const& a, std::vector<double> const& b) {
    g_macs += a.size();
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

void axpy_counted(std::vector<double>& y, double a,
                  std::vector<double> const& x) {
    g_macs += y.size();
    for (std::size_t i = 0; i < y.size(); ++i) y[i] -= a * x[i];
}

double norm_counted(std::vector<double> const& v) {
    g_macs += v.size();
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

void scale_counted(std::vector<double>& v, double a) {
    g_macs += v.size();
    for (double& x : v) x *= a;
}

std::vector<std::vector<double>> discover(Sparse const& S,
                                          std::vector<double> b,
                                          std::size_t kmax, double tol = 1e-8) {
    std::vector<std::vector<double>> Q;
    double const n0 = norm_counted(b);
    if (n0 <= 0.0) return Q;
    scale_counted(b, 1.0 / n0);
    Q.push_back(b);
    while (Q.size() < kmax) {
        auto w = sparse_apply(S, Q.back());
        for (int pass = 0; pass < 2; ++pass)
            for (auto const& q : Q) axpy_counted(w, dot_counted(q, w), q);
        double const nw = norm_counted(w);
        if (nw < tol) break;
        scale_counted(w, 1.0 / nw);
        Q.push_back(w);
    }
    return Q;
}

std::vector<std::vector<double>> compress_counted(
        Sparse const& S, std::vector<std::vector<double>> const& Q) {
    auto const k = Q.size();
    std::vector<std::vector<double>> Ar(k, std::vector<double>(k, 0.0));
    for (std::size_t j = 0; j < k; ++j) {
        auto const AQj = sparse_apply(S, Q[j]);
        for (std::size_t i = 0; i < k; ++i) Ar[i][j] = dot_counted(Q[i], AQj);
    }
    return Ar;
}

std::vector<double> excitation(std::size_t steps, unsigned long long seed) {
    std::vector<double> u(steps);
    for (std::size_t t = 0; t < steps; ++t) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        u[t] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }
    return u;
}

double worst_diff(std::vector<double> const& a, std::vector<double> const& b) {
    double w = 0.0;
    for (std::size_t i = 0; i < a.size() && i < b.size(); ++i)
        w = std::max(w, std::abs(a[i] - b[i]));
    return w;
}

double worst_abs(std::vector<double> const& a) {
    double w = 0.0;
    for (double x : a) w = std::max(w, std::abs(x));
    return w;
}

struct Case {
    std::size_t n = 0, ambient = 0, nnz = 0, k1 = 0, k2 = 0;
    double step_j0 = 0, step_j1 = 0, step_j2 = 0;
    double setup_j1 = 0, setup_j2 = 0;
    double err_j1 = 0, err_j2 = 0, err_j6 = 0, sig = 0;
    double ns_per_step = 0;
    std::vector<std::pair<std::size_t, double>> frontier;
};

constexpr std::size_t TREF = 1000;

Case measure(std::size_t n) {
    Case c;
    c.n = n;
    c.ambient = 2 * n;
    auto const g = make_grid(static_cast<Index>(n));
    auto med = Medium<1>::uniform(g, Real{1});
    med.c.data()[n / 2] = Real{0};                     // the barrier
    Real const dt = pick_dt(g, Medium<1>::uniform(g, Real{1}).max_c());
    auto const A = extract_A(med, g, dt);
    auto const S = to_sparse(A);
    c.nnz = S.nnz;

    std::size_t const src_l = n / 7, src_r = n / 7 + n / 2 - 2;
    std::size_t const probe = n / 2 + n / 6;

    std::vector<double> b(2 * n, 0.0);
    b.at(src_l) = 1.0;
    b.at(src_r) = 1.0;
    auto const u = excitation(TREF, 20270303ull);

    // J0
    {
        unsigned long long const t0 = g_macs;
        std::vector<double> x(2 * n, 0.0);
        std::vector<double> obs(TREF, 0.0);
        for (std::size_t t = 0; t < TREF; ++t) {
            x = sparse_apply(S, x);
            x.at(src_l) += u[t];
            x.at(src_r) += u[t];
            obs[t] = x[probe];
        }
        c.step_j0 = static_cast<double>(g_macs - t0) / static_cast<double>(TREF);
        c.sig = worst_abs(obs);

        // the real stepper's wall time, for the record
        FdtdCpuOmp<1> sim(g, med, dt);
        sim.current_mut().data()[src_l] = Real{1};
        using clock = std::chrono::steady_clock;
        std::size_t const reps = 20000;
        auto const a0 = clock::now();
        for (std::size_t i = 0; i < reps; ++i) sim.step();
        auto const a1 = clock::now();
        c.ns_per_step = std::chrono::duration<double>(a1 - a0).count() * 1e9
                      / static_cast<double>(reps);

        // --- J1 ---
        unsigned long long const s1 = g_macs;
        auto const Q = discover(S, b, 2 * n);
        auto const Ar = compress_counted(S, Q);
        c.setup_j1 = static_cast<double>(g_macs - s1);
        c.k1 = Q.size();
        std::vector<double> Br(Q.size(), 0.0), cr(Q.size(), 0.0);
        for (std::size_t i = 0; i < Q.size(); ++i) {
            Br[i] = Q[i][src_l] + Q[i][src_r];
            cr[i] = Q[i][probe];
        }
        unsigned long long const e1 = g_macs;
        std::vector<double> z(Q.size(), 0.0), obs1(TREF, 0.0);
        for (std::size_t t = 0; t < TREF; ++t) {
            z = dense_apply(Ar, z);
            g_macs += Q.size();
            for (std::size_t i = 0; i < Q.size(); ++i) z[i] += Br[i] * u[t];
            obs1[t] = dot_counted(cr, z);
        }
        c.step_j1 = static_cast<double>(g_macs - e1) / static_cast<double>(TREF);
        c.err_j1 = worst_diff(obs, obs1);

        // --- J2: the spatial factorization ---
        std::vector<std::vector<double>> K(n, std::vector<double>(n, 0.0));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                K[i][j] = A[i][j] - (i == j ? 2.0 : 0.0);
        auto const Ks = to_sparse(K);
        std::vector<double> bs(n, 0.0);
        bs.at(src_l) = 1.0;
        bs.at(src_r) = 1.0;
        unsigned long long const s2 = g_macs;
        auto const Vs = discover(Ks, bs, n);
        auto const Kr = compress_counted(Ks, Vs);
        c.setup_j2 = static_cast<double>(g_macs - s2);
        c.k2 = Vs.size();
        std::vector<double> br(Vs.size(), 0.0), crs(Vs.size(), 0.0);
        for (std::size_t i = 0; i < Vs.size(); ++i) {
            br[i] = Vs[i][src_l] + Vs[i][src_r];
            crs[i] = Vs[i][probe];
        }
        unsigned long long const e2 = g_macs;
        std::vector<double> cur(Vs.size(), 0.0), prev(Vs.size(), 0.0),
                            obs2(TREF, 0.0);
        for (std::size_t t = 0; t < TREF; ++t) {
            auto nxt = dense_apply(Kr, cur);
            for (std::size_t i = 0; i < Vs.size(); ++i)
                nxt[i] += 2.0 * cur[i] - prev[i] + br[i] * u[t];
            g_macs += 2u * Vs.size();
            prev = cur;
            cur = nxt;
            obs2[t] = dot_counted(crs, cur);
        }
        c.step_j2 = static_cast<double>(g_macs - e2) / static_cast<double>(TREF);
        c.err_j2 = worst_diff(obs, obs2);

        // --- J6: cached impulse response ---
        std::vector<double> w(2 * n, 0.0);
        w.at(src_l) = 1.0;
        w.at(src_r) = 1.0;
        std::vector<double> h(TREF, 0.0);
        for (std::size_t j = 0; j < TREF; ++j) {
            h[j] = w[probe];
            if (j + 1 == TREF) break;
            w = sparse_apply(S, w);
        }
        std::vector<double> obs6(TREF, 0.0);
        for (std::size_t t = 0; t < TREF; ++t) {
            double acc = 0.0;
            for (std::size_t j = 0; j <= t; ++j) acc += h[t - j] * u[j];
            obs6[t] = acc;
        }
        c.err_j6 = worst_diff(obs, obs6);

        // --- the frontier, in the SPATIAL basis ---
        // Only this basis truncates stably (001J's unit test), so only it can
        // have a frontier at all. Sampled on a geometric ladder: a full scan
        // would cost O(n^3 T) to re-derive an answer already established.
        if (n <= 97) {
            std::size_t const Tf = 200;
            auto const uf = excitation(Tf, 20270303ull);
            std::vector<double> xf(2 * n, 0.0), obsf(Tf, 0.0);
            for (std::size_t t = 0; t < Tf; ++t) {
                xf = sparse_apply(S, xf);
                xf.at(src_l) += uf[t];
                xf.at(src_r) += uf[t];
                obsf[t] = xf[probe];
            }
            double const sigf = worst_abs(obsf);
            for (std::size_t ks = 1; ks <= Vs.size(); ks *= 2) {
                std::vector<std::vector<double>> Vk(
                        Vs.begin(), Vs.begin() + static_cast<long>(ks));
                auto const Kk = compress_counted(Ks, Vk);
                std::vector<double> bk(ks, 0.0), ck(ks, 0.0);
                for (std::size_t i = 0; i < ks; ++i) {
                    bk[i] = Vk[i][src_l] + Vk[i][src_r];
                    ck[i] = Vk[i][probe];
                }
                std::vector<double> cu(ks, 0.0), pr(ks, 0.0), ok(Tf, 0.0);
                for (std::size_t t = 0; t < Tf; ++t) {
                    auto nx = dense_apply(Kk, cu);
                    for (std::size_t i = 0; i < ks; ++i)
                        nx[i] += 2.0 * cu[i] - pr[i] + bk[i] * uf[t];
                    pr = cu;
                    cu = nx;
                    double sdot = 0.0;
                    for (std::size_t i = 0; i < ks; ++i) sdot += ck[i] * cu[i];
                    ok[t] = sdot;
                }
                c.frontier.emplace_back(ks, worst_diff(obsf, ok) / sigf);
            }
            c.frontier.emplace_back(Vs.size(), c.err_j2 / c.sig);
        }
    }
    return c;
}

} // namespace

int main() {
    std::printf("# WL-OP-001J economics sweep\n");
    std::printf("# MAC counts for J0/J1/J2/J6 are exact by construction;"
                " wall time measured only for the native stepper.\n");
    std::printf("#\n# per-step and setup costs, in MACs\n");
    std::printf("n,ambient,nnz,ns_per_step,k_j1,k_j2,step_j0,step_j1,step_j2,"
                "setup_j1,setup_j2,err_j1,err_j2,err_j6,signal\n");

    std::vector<Case> cases;
    for (std::size_t n : {std::size_t{25}, std::size_t{49}, std::size_t{97},
                          std::size_t{193}, std::size_t{385}}) {
        auto const c = measure(n);
        cases.push_back(c);
        std::printf("%zu,%zu,%zu,%.1f,%zu,%zu,%.0f,%.0f,%.0f,%.0f,%.0f,"
                    "%.3e,%.3e,%.3e,%.4f\n",
                    c.n, c.ambient, c.nnz, c.ns_per_step, c.k1, c.k2,
                    c.step_j0, c.step_j1, c.step_j2, c.setup_j1, c.setup_j2,
                    c.err_j1, c.err_j2, c.err_j6, c.sig);
        std::fflush(stdout);
    }

    std::printf("\n# spatial-basis frontier: relative observable error by"
                " truncation (horizon 200); only computed for n <= 97\n");
    std::printf("n,k_s,rel_err\n");
    for (auto const& c : cases)
        for (auto const& pr : c.frontier)
            std::printf("%zu,%zu,%.3e\n", c.n, pr.first, pr.second);

    std::printf("\n# total cost in MACs over a campaign; J6 per query is"
                " T(T+1)/2 exactly\n");
    std::printf("n,T,queries,J0,J1,J2,J6,winner\n");
    for (auto const& c : cases) {
        for (std::size_t T : {std::size_t{100}, std::size_t{1000},
                              std::size_t{10000}, std::size_t{100000}}) {
            double const Td = static_cast<double>(T);
            for (std::size_t nq : {std::size_t{1}, std::size_t{10},
                                   std::size_t{100}, std::size_t{1000}}) {
                double const q = static_cast<double>(nq);
                double const j0 = q * Td * c.step_j0;
                double const j1 = c.setup_j1 + q * Td * c.step_j1;
                double const j2 = c.setup_j2 + q * Td * c.step_j2;
                double const j6 = Td * c.step_j0            // build the cache
                                + q * Td * (Td + 1.0) / 2.0;
                char const* names[4] = {"J0", "J1", "J2", "J6"};
                double const vals[4] = {j0, j1, j2, j6};
                int best = 0;
                for (int i = 1; i < 4; ++i) if (vals[i] < vals[best]) best = i;
                std::printf("%zu,%zu,%zu,%.4g,%.4g,%.4g,%.4g,%s\n",
                            c.n, T, nq, j0, j1, j2, j6, names[best]);
            }
        }
    }
    return 0;
}
