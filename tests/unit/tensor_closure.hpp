#pragma once
//
// WL-OP-002A/B/C -- graph symmetrization, analytical multidimensional modal
// construction, and spectral degeneracy.
//
// 001N established the 1D picture. Moving to two dimensions tests the one
// assumption everything there rested on. Three things change:
//
//   (a) The weight recovery of 001N walked a chain sequentially. A 2D grid
//       graph has CYCLES, so the recovered weights must agree around every
//       one of them. The identity S^{-1/2} K S^{1/2} = S^{1/2} L S^{1/2}
//       needs no tridiagonality -- only that K = S L for positive diagonal S
//       and symmetric L -- but DISCOVERING S from K alone is a graph problem,
//       and its obstruction is the cycle product
//
//           prod_{(i,j) in gamma} K_ij / K_ji = 1.
//
//   (b) The spatial eigenvectors of a homogeneous separable grid are tensor
//       products and the eigenvalues ADD, so the 1D accessibility law
//       multiplies: M_tensor = prod_i M_i.
//
//   (c) Distinct tensor modes can share an eigenvalue. They then share a
//       temporal recurrence, so for a single input-output pair their
//       contributions collapse into ONE section. Cost follows the number of
//       distinct eigenvalues, not the number of accessible modes.
//
// In 2D the stepper pins every edge cell each step (see fdtd_cpu_omp.hpp,
// D == 2), so the interior is already a closed pinned rectangle and no
// zero-speed barrier is needed to produce one. The operators below are
// obtained by PROBING that stepper, never by re-deriving the stencil.

#include "op_cost.hpp"
#include "transfer_compression.hpp"

#include "core/grid.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "medium/medium.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace wltc {

using Mtx = std::vector<std::vector<double>>;
using namespace wavelab;

// --------------------------------------------------------------------------
// Probing the real 2D stepper.
// --------------------------------------------------------------------------
inline Grid<2> make_grid2(Index nx, Index ny, double hx = 1.0,
                          double hy = 1.0) {
    Grid<2> g;
    g.shape   = IVec<2>{nx, ny};
    g.spacing = Vec<2>{static_cast<Real>(hx), static_cast<Real>(hy)};
    g.origin  = Vec<2>{Real{0}, Real{0}};
    return g;
}

inline std::vector<double> apply_once2(Medium<2> const& med, Grid<2> const& g,
                                       Real dt, std::vector<double> const& x) {
    auto const n = static_cast<std::size_t>(g.shape[0])
                 * static_cast<std::size_t>(g.shape[1]);
    FdtdCpuOmp<2> sim(g, med, dt);
    for (std::size_t i = 0; i < n; ++i) {
        sim.current_mut().data()[i]  = static_cast<Real>(x[i]);
        sim.previous_mut().data()[i] = static_cast<Real>(x[n + i]);
    }
    sim.step();
    std::vector<double> y(2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        y[i]     = static_cast<double>(sim.current().data()[i]);
        y[n + i] = static_cast<double>(sim.previous().data()[i]);
    }
    return y;
}

inline Mtx extract_A2(Medium<2> const& med, Grid<2> const& g, Real dt) {
    auto const n = static_cast<std::size_t>(g.shape[0])
                 * static_cast<std::size_t>(g.shape[1]);
    Mtx A(2u * n, std::vector<double>(2u * n, 0.0));
    for (std::size_t j = 0; j < 2u * n; ++j) {
        std::vector<double> e(2u * n, 0.0);
        e[j] = 1.0;
        auto const col = apply_once2(med, g, dt, e);
        for (std::size_t i = 0; i < 2u * n; ++i) A[i][j] = col[i];
    }
    return A;
}

// The interior cells, in row-major order over (i,j) for i,j interior.
inline std::size_t interior_index(std::size_t i, std::size_t j,
                                  std::size_t ny) {
    return (i - 1u) * (ny - 2u) + (j - 1u);
}

struct Blocks2 {
    Mtx M, Bb, K;
    std::size_t dim = 0;
};

// M, Bb and K = M - I - Bb restricted to the interior. Identity (1) of 001N
// (M = I + Bb + K) is dimension-independent: it follows from
// 2 - a dt = 1 + (1 - a dt), which has nothing to do with the Laplacian.
inline Blocks2 interior_blocks(Mtx const& A, std::size_t nx, std::size_t ny) {
    Blocks2 b;
    std::size_t const amb = nx * ny;
    std::size_t const m = (nx - 2u) * (ny - 2u);
    b.dim = m;
    b.M.assign(m, std::vector<double>(m, 0.0));
    b.Bb.assign(m, std::vector<double>(m, 0.0));
    std::vector<std::size_t> flat;
    flat.reserve(m);
    for (std::size_t i = 1; i + 1u < nx; ++i)
        for (std::size_t j = 1; j + 1u < ny; ++j) flat.push_back(i * ny + j);
    for (std::size_t r = 0; r < m; ++r)
        for (std::size_t c = 0; c < m; ++c) {
            b.M[r][c]  = A[flat[r]][flat[c]];
            b.Bb[r][c] = -A[flat[r]][amb + flat[c]];
        }
    b.K = b.M;
    for (std::size_t r = 0; r < m; ++r) {
        b.K[r][r] -= 1.0;
        for (std::size_t c = 0; c < m; ++c) b.K[r][c] -= b.Bb[r][c];
    }
    return b;
}

inline Mtx stacked_interior(Blocks2 const& b) {
    std::size_t const n = b.dim;
    Mtx A(2u * n, std::vector<double>(2u * n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            A[i][j]     = b.M[i][j];
            A[i][n + j] = -b.Bb[i][j];
        }
        A[n + i][i] = 1.0;
    }
    return A;
}

inline double max_abs(Mtx const& X) {
    double a = 0.0;
    for (auto const& r : X)
        for (double v : r) a = std::max(a, std::abs(v));
    return a;
}

inline double asymmetry(Mtx const& X) {
    double a = 0.0;
    for (std::size_t i = 0; i < X.size(); ++i)
        for (std::size_t j = 0; j < X.size(); ++j)
            a = std::max(a, std::abs(X[i][j] - X[j][i]));
    return a;
}

// --------------------------------------------------------------------------
// 002A -- positive diagonal symmetrization on a general graph.
//
// Seek positive diagonal W with W K = K^T W, i.e. w_j / w_i = K_ij / K_ji on
// every edge. Fix w on a spanning tree by breadth-first search, then CHECK
// every non-tree edge. A non-tree edge closes a cycle, so its check is the
// cycle product condition; if all of them hold, every cycle product is 1,
// because the cycle space is generated by the fundamental cycles.
//
// Nothing about the lattice is assumed: the graph is read off the sparsity of
// the probed K.
// --------------------------------------------------------------------------
struct GraphWeights {
    std::vector<double> w;
    bool connected = false;      // every coordinate reached from the root
    bool positive = true;        // every ratio strictly positive and finite
    double cycle_residual = 0.0; // worst |w_j/w_i - K_ij/K_ji| / (w_j/w_i)
    std::size_t tree_edges = 0;
    std::size_t checked_edges = 0;
};

inline GraphWeights graph_weights(Mtx const& K, double zero = 0.0) {
    GraphWeights g;
    std::size_t const n = K.size();
    g.w.assign(n, 0.0);
    if (n == 0u) return g;
    std::vector<char> seen(n, 0);
    std::vector<std::size_t> queue;
    queue.reserve(n);
    g.w[0] = 1.0;
    seen[0] = 1;
    queue.push_back(0);
    for (std::size_t head = 0; head < queue.size(); ++head) {
        std::size_t const i = queue[head];
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) continue;
            double const kij = K[i][j], kji = K[j][i];
            if (std::abs(kij) <= zero && std::abs(kji) <= zero) continue;
            if (std::abs(kij) <= zero || std::abs(kji) <= zero) {
                // One direction couples and the other does not: no positive
                // diagonal similarity can exist on this edge.
                g.positive = false;
                continue;
            }
            double const ratio = kij / kji;          // = w_j / w_i
            if (!(ratio > 0.0) || !std::isfinite(ratio)) {
                g.positive = false;
                continue;
            }
            if (!seen[j]) {
                seen[j] = 1;
                g.w[j] = g.w[i] * ratio;
                ++g.tree_edges;
                queue.push_back(j);
            }
        }
    }
    g.connected = queue.size() == n;

    // Now test every edge, tree edges included -- the tree ones must hold by
    // construction, so including them also checks the construction itself.
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            if (i == j) continue;
            double const kij = K[i][j], kji = K[j][i];
            if (std::abs(kij) <= zero || std::abs(kji) <= zero) continue;
            if (!(g.w[i] > 0.0) || !(g.w[j] > 0.0)) continue;
            double const want = g.w[j] / g.w[i];
            double const got = kij / kji;
            ++g.checked_edges;
            double const den = std::max(std::abs(want), 1e-300);
            g.cycle_residual =
                std::max(g.cycle_residual, std::abs(want - got) / den);
        }
    return g;
}

// Ktil_ij = sqrt(w_i / w_j) K_ij, and the direction matters.
//
// The edge condition w_i K_ij = w_j K_ji makes W K symmetric, and for
// K = S L it is solved by w proportional to 1/s, not to s: from
// K_ij = s_i L_ij and K_ji = s_j L_ij one gets K_ij / K_ji = s_i / s_j, so
// w_j / w_i = s_i / s_j. The symmetrizing similarity is S^{-1/2} K S^{1/2},
// whose entries carry sqrt(s_j / s_i) = sqrt(w_i / w_j).
//
// The first draft of this header used sqrt(w_j / w_i), which is the inverse
// and gives Ktil_ij / Ktil_ji = (K_ij / K_ji)^2. It passed on homogeneous and
// anisotropic media because w is constant there and both directions reduce to
// the identity, and failed only on the heterogeneous case -- which is why
// that case is in the test.
inline Mtx symmetrize(Mtx const& K, std::vector<double> const& w) {
    std::size_t const n = K.size();
    Mtx T(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            T[i][j] = std::sqrt(w[i] / w[j]) * K[i][j];
    return T;
}

// --------------------------------------------------------------------------
// 002B -- the analytical tensor modal construction.
//
//   lambda_{m,n} = -4 mu_x sin^2(m pi / 2 Lx) - 4 mu_y sin^2(n pi / 2 Ly)
//   phi_{m,n}(i,j) = (2/sqrt(Lx Ly)) sin(m i pi / Lx) sin(n j pi / Ly)
//
// A mode is inaccessible exactly when Lx | m sx, Lx | m px, Ly | n sy or
// Ly | n py -- integer divisibility, no threshold. O(Mx + My) work to find
// the accessible set and O(M_tensor) to build the sections.
// --------------------------------------------------------------------------
inline std::size_t gcd_sz(std::size_t a, std::size_t b) {
    while (b != 0u) { std::size_t const t = a % b; a = b; b = t; }
    return a;
}

inline std::size_t accessible_axis(std::size_t L, std::size_t s,
                                   std::size_t p) {
    return L - gcd_sz(L, s) - gcd_sz(L, p) + gcd_sz(gcd_sz(L, s), p);
}

inline std::vector<std::size_t> accessible_set(std::size_t L, std::size_t s,
                                               std::size_t p) {
    std::vector<std::size_t> out;
    for (std::size_t m = 1; m + 1u <= L; ++m)
        if ((m * s) % L != 0u && (m * p) % L != 0u) out.push_back(m);
    return out;
}

struct Sections {
    std::vector<double> coeff;   // 1 + decay + lambda
    std::vector<double> decay;
    std::vector<double> win;
    std::vector<double> wout;
    std::vector<std::size_t> mx;   // the mode's x index, for exact merging
    std::vector<std::size_t> ny;   // the mode's y index
    std::vector<std::size_t> nz;   // the mode's z index; 0 in two dimensions
    std::size_t sections = 0;
    std::size_t modes_before_merge = 0;
    unsigned long long setup_macs = 0;
};

inline double sine_amp(std::size_t L, std::size_t m, std::size_t x) {
    double const pi = 3.14159265358979323846;
    return std::sin(pi * static_cast<double>(m * x) / static_cast<double>(L));
}

inline double axis_lambda(std::size_t L, std::size_t m, double mu) {
    double const pi = 3.14159265358979323846;
    double const sn = std::sin(pi * static_cast<double>(m)
                               / (2.0 * static_cast<double>(L)));
    return -4.0 * mu * sn * sn;
}

inline Sections tensor_modal(std::size_t Lx, std::size_t Ly, double mux,
                             double muy, std::size_t sx, std::size_t sy,
                             std::size_t px, std::size_t py, double decay) {
    Sections S;
    unsigned long long const t0 = wlcost::g_macs;
    auto const ax = accessible_set(Lx, sx, px);
    auto const ay = accessible_set(Ly, sy, py);
    double const norm = 2.0 / std::sqrt(static_cast<double>(Lx)
                                      * static_cast<double>(Ly));
    for (std::size_t m : ax)
        for (std::size_t n : ay) {
            double const lam = axis_lambda(Lx, m, mux)
                             + axis_lambda(Ly, n, muy);
            S.coeff.push_back(1.0 + decay + lam);
            S.decay.push_back(decay);
            S.win.push_back(norm * sine_amp(Lx, m, sx) * sine_amp(Ly, n, sy));
            S.wout.push_back(norm * sine_amp(Lx, m, px)
                                  * sine_amp(Ly, n, py));
            S.mx.push_back(m);
            S.ny.push_back(n);
            S.nz.push_back(0u);
            wlcost::g_macs += 8u;
        }
    S.sections = S.coeff.size();
    S.modes_before_merge = S.sections;
    S.setup_macs = wlcost::g_macs - t0;
    return S;
}

// --------------------------------------------------------------------------
// 002C -- collapsing sections that share an eigenvalue.
//
// Two modes with the same coefficient obey the same recurrence driven by the
// same input, so their states are proportional and their contributions to the
// observable combine into one section with gain sum_m win_m * wout_m. The
// merge is therefore exact whenever the coefficients are genuinely equal.
//
// Three ways to decide that two coefficients are equal, which is the whole
// question. On a square domain with mu_x == mu_y there are TWO exact
// degeneracy families, and they behave completely differently in floating
// point:
//
//   (i)  SWAP. lambda_{m,n} = a + b and lambda_{n,m} = b + a. IEEE addition
//        is commutative, so these land on identical bits by construction and
//        a bit-exact test finds them.
//
//   (ii) COMPLEMENT, m + n = L. Here
//            sin^2(m pi / 2L) + sin^2((L-m) pi / 2L)
//              = sin^2(theta) + cos^2(theta) = 1,
//        so every such mode has lambda = -4 mu exactly. The identity is
//        exact in mathematics and NOT bit-exact in floating point, because
//        sin^2 + cos^2 is not computed to identical bits at different theta.
//        A bit-exact test misses this family entirely.
//
// So: Bit finds (i) only, Arithmetic finds (i) and (ii) by integer tests on
// the mode labels with no threshold anywhere, and Tolerance finds whatever is
// within tol and is reported separately because it certifies nothing. For the
// complement class the merged coefficient is set from the closed form
// 1 + decay - 4 mu rather than from a representative mode, which is more
// accurate than any of the four it replaces.
// --------------------------------------------------------------------------
enum class Merge { Bit, Arithmetic, Tolerance };
// True when the two labels are provably degenerate, by integer arithmetic on
// the labels alone. `square` says mu_x == mu_y and Lx == Ly, which is what
// makes the swap family exact.
inline bool provably_equal(std::size_t L, bool square,
                           std::size_t m1, std::size_t n1,
                           std::size_t m2, std::size_t n2) {
    if (m1 == m2 && n1 == n2) return true;
    if (square && m1 == n2 && n1 == m2) return true;              // (i)
    if (square && m1 + n1 == L && m2 + n2 == L) return true;      // (ii)
    return false;
}

inline Sections merge_sections(Sections const& S, Merge mode, double tol,
                               std::size_t L = 0, bool square = false,
                               double mu = 0.0) {
    Sections out;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<char> used(S.sections, 0);
    for (std::size_t a = 0; a < S.sections; ++a) {
        if (used[a]) continue;
        double gain = S.win[a] * S.wout[a];
        used[a] = 1;
        bool complement = square && S.mx[a] + S.ny[a] == L;
        for (std::size_t b = a + 1u; b < S.sections; ++b) {
            if (used[b]) continue;
            bool same = false;
            switch (mode) {
                case Merge::Bit:
                    same = (S.coeff[b] == S.coeff[a]);
                    break;
                case Merge::Arithmetic:
                    same = provably_equal(L, square, S.mx[a], S.ny[a],
                                          S.mx[b], S.ny[b]);
                    break;
                case Merge::Tolerance:
                    same = std::abs(S.coeff[b] - S.coeff[a])
                           <= tol * std::max(1.0, std::abs(S.coeff[a]));
                    break;
            }
            if (!same) continue;
            gain += S.win[b] * S.wout[b];
            used[b] = 1;
        }
        wlcost::g_macs += 2u;
        // For the complement class the exact eigenvalue is -4 mu, which beats
        // any of the four representatives it stands for.
        double const coeff = (mode == Merge::Arithmetic && complement)
            ? (1.0 + S.decay[a] - 4.0 * mu)
            : S.coeff[a];
        out.coeff.push_back(coeff);
        out.decay.push_back(S.decay[a]);
        out.win.push_back(1.0);
        out.wout.push_back(gain);
        out.mx.push_back(S.mx[a]);
        out.ny.push_back(S.ny[a]);
        out.nz.push_back(S.nz.empty() ? 0u : S.nz[a]);
    }
    out.sections = out.coeff.size();
    out.modes_before_merge = S.sections;
    out.setup_macs = wlcost::g_macs - t0;
    return out;
}

inline wltf::Conv run_sections(Sections const& S,
                               std::vector<double> const& u) {
    wltf::Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const M = S.sections;
    bool undamped = true;
    for (std::size_t j = 0; j < M; ++j)
        if (S.decay[j] != 1.0) { undamped = false; break; }
    bool unit_win = true;
    for (std::size_t j = 0; j < M; ++j)
        if (S.win[j] != 1.0) { unit_win = false; break; }
    // 3 per mode undamped, 4 damped; a merged section's input gain is exactly
    // 1, so its input multiply is a plain add and is not charged.
    unsigned long long const per =
        (undamped ? 3ull : 4ull) - (unit_win ? 1ull : 0ull);
    std::vector<double> cur(M, 0.0), prev(M, 0.0);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        double y = 0.0;
        for (std::size_t j = 0; j < M; ++j) {
            double nxt = S.coeff[j] * cur[j];
            nxt -= undamped ? prev[j] : S.decay[j] * prev[j];
            nxt += unit_win ? u[t] : S.win[j] * u[t];
            prev[j] = cur[j];
            cur[j]  = nxt;
            y += S.wout[j] * nxt;
        }
        wlcost::g_macs += per * M;
        r.obs[t] = y;
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------------------
// Three dimensions. Same machinery, one more axis: the stepper pins every
// face cell each step (fdtd_cpu_omp.hpp, D == 3), so the interior is again a
// closed pinned box, and the eigenvalues add over three axes instead of two.
// --------------------------------------------------------------------------
inline Grid<3> make_grid3(Index n, double h = 1.0) {
    Grid<3> g;
    g.shape   = IVec<3>{n, n, n};
    g.spacing = Vec<3>{static_cast<Real>(h), static_cast<Real>(h),
                       static_cast<Real>(h)};
    g.origin  = Vec<3>{Real{0}, Real{0}, Real{0}};
    return g;
}

inline std::vector<double> apply_once3(Medium<3> const& med, Grid<3> const& g,
                                       Real dt, std::vector<double> const& x) {
    auto const n = static_cast<std::size_t>(g.shape[0])
                 * static_cast<std::size_t>(g.shape[1])
                 * static_cast<std::size_t>(g.shape[2]);
    FdtdCpuOmp<3> sim(g, med, dt);
    for (std::size_t i = 0; i < n; ++i) {
        sim.current_mut().data()[i]  = static_cast<Real>(x[i]);
        sim.previous_mut().data()[i] = static_cast<Real>(x[n + i]);
    }
    sim.step();
    std::vector<double> y(2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        y[i]     = static_cast<double>(sim.current().data()[i]);
        y[n + i] = static_cast<double>(sim.previous().data()[i]);
    }
    return y;
}

inline Mtx extract_A3(Medium<3> const& med, Grid<3> const& g, Real dt) {
    auto const n = static_cast<std::size_t>(g.shape[0])
                 * static_cast<std::size_t>(g.shape[1])
                 * static_cast<std::size_t>(g.shape[2]);
    Mtx A(2u * n, std::vector<double>(2u * n, 0.0));
    for (std::size_t j = 0; j < 2u * n; ++j) {
        std::vector<double> e(2u * n, 0.0);
        e[j] = 1.0;
        auto const col = apply_once3(med, g, dt, e);
        for (std::size_t i = 0; i < 2u * n; ++i) A[i][j] = col[i];
    }
    return A;
}

inline std::size_t interior_index3(std::size_t i, std::size_t j,
                                   std::size_t k, std::size_t n) {
    std::size_t const m = n - 2u;
    return ((i - 1u) * m + (j - 1u)) * m + (k - 1u);
}

inline Blocks2 interior_blocks3(Mtx const& A, std::size_t n) {
    Blocks2 b;
    std::size_t const amb = n * n * n;
    std::size_t const m = (n - 2u) * (n - 2u) * (n - 2u);
    b.dim = m;
    b.M.assign(m, std::vector<double>(m, 0.0));
    b.Bb.assign(m, std::vector<double>(m, 0.0));
    std::vector<std::size_t> flat;
    flat.reserve(m);
    for (std::size_t i = 1; i + 1u < n; ++i)
        for (std::size_t j = 1; j + 1u < n; ++j)
            for (std::size_t k = 1; k + 1u < n; ++k)
                flat.push_back((i * n + j) * n + k);
    for (std::size_t r = 0; r < m; ++r)
        for (std::size_t c = 0; c < m; ++c) {
            b.M[r][c]  = A[flat[r]][flat[c]];
            b.Bb[r][c] = -A[flat[r]][amb + flat[c]];
        }
    b.K = b.M;
    for (std::size_t r = 0; r < m; ++r) {
        b.K[r][r] -= 1.0;
        for (std::size_t c = 0; c < m; ++c) b.K[r][c] -= b.Bb[r][c];
    }
    return b;
}

// lambda_{m,n,k} = lambda_m^x + lambda_n^y + lambda_k^z, amplitudes the
// product of three sines. Accessibility is per-axis divisibility, so the
// count is the product of the three axis counts.
inline Sections tensor_modal3(std::size_t L, double mu,
                              std::size_t sx, std::size_t sy, std::size_t sz,
                              std::size_t px, std::size_t py, std::size_t pz,
                              double decay) {
    Sections S;
    unsigned long long const t0 = wlcost::g_macs;
    auto const ax = accessible_set(L, sx, px);
    auto const ay = accessible_set(L, sy, py);
    auto const az = accessible_set(L, sz, pz);
    double const dl = static_cast<double>(L);
    double const norm = std::sqrt(8.0 / (dl * dl * dl));
    for (std::size_t m : ax)
        for (std::size_t n : ay)
            for (std::size_t k : az) {
                double const lam = axis_lambda(L, m, mu)
                                 + axis_lambda(L, n, mu)
                                 + axis_lambda(L, k, mu);
                S.coeff.push_back(1.0 + decay + lam);
                S.decay.push_back(decay);
                S.win.push_back(norm * sine_amp(L, m, sx)
                                     * sine_amp(L, n, sy)
                                     * sine_amp(L, k, sz));
                S.wout.push_back(norm * sine_amp(L, m, px)
                                      * sine_amp(L, n, py)
                                      * sine_amp(L, k, pz));
                S.mx.push_back(m);
                S.ny.push_back(n);
                S.nz.push_back(k);
                wlcost::g_macs += 12u;
            }
    S.sections = S.coeff.size();
    S.modes_before_merge = S.sections;
    S.setup_macs = wlcost::g_macs - t0;
    return S;
}

} // namespace wltc
