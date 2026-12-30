#pragma once
//
// WL-OP-001N -- nonuniform damping and joint operator closure.
//
// 001L showed that a modal realization of the finite-horizon transfer
// function is exact and cheap, PROVIDED the observable region is closed and
// its restricted spatial operator is symmetric. This header carries the
// machinery needed to find out what survives when the medium is no longer
// homogeneous and undamped.
//
// The damped stencil, read off src/fdtd/fdtd_cpu_omp.hpp (D == 1):
//
//     u^{t+1}_i = (2 - a_i dt) u^t_i - (1 - a_i dt) u^{t-1}_i
//                 + (c_i dt)^2 (u^t_{i+1} + u^t_{i-1} - 2 u^t_i) / h^2
//
// In stacked form x_t = [u^t ; u^{t-1}] that is
//
//     A = [[ M , -Bb ] ,
//          [ I ,   0  ]]      with   M  = (2 - a dt) I + K
//                                    Bb = (1 - a dt) I            (diagonal)
//                                    K  = S L,  S = diag((c_i dt)^2)
//
// Because 2 - a dt = 1 + (1 - a dt), the two blocks are not independent:
//
//     M = I + Bb + K                                              (identity 1)
//
// so the whole operator is determined by the pair (Bb, K) -- one diagonal
// damping operator and one spatial operator. That pair is exactly the pair
// whose JOINT closure decides whether a reduced representation exists.
//
// Nothing here re-derives the stencil. Every operator is obtained by probing
// the real stepper through wlop::extract_A.

#include "op_cost.hpp"
#include "transfer_compression.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace wldc {

using Mtx = std::vector<std::vector<double>>;

// --------------------------------------------------------------------------
// Restriction to a closed region.
//
// The region [lo, hi] of the spatial grid, lifted out of the probed A. A
// zero-speed barrier cell is a bit-exact wall (alpha = 0 or not: a cell that
// starts at zero stays at zero, since un = a*uc - b*up with uc = up = 0), so
// when the region is bounded by barriers this restriction loses nothing.
// Whether it in fact loses nothing is measured, never assumed.
// --------------------------------------------------------------------------
struct Blocks {
    Mtx M;    // u^{t+1} <- M u^t
    Mtx Bb;   //           - Bb u^{t-1}
    std::size_t dim = 0;
};

inline Blocks region_blocks(Mtx const& A, std::size_t ns, std::size_t lo,
                            std::size_t hi) {
    Blocks b;
    std::size_t const m = hi - lo + 1u;
    b.dim = m;
    b.M.assign(m, std::vector<double>(m, 0.0));
    b.Bb.assign(m, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) {
            b.M[i][j]  = A[lo + i][lo + j];
            b.Bb[i][j] = -A[lo + i][ns + lo + j];
        }
    return b;
}

// K = M - I - Bb, by identity (1) above. Derived from the probed blocks, so
// if the identity does not hold for this stepper the residual shows up in
// the tests rather than being silently absorbed.
inline Mtx spatial_K(Blocks const& b) {
    Mtx K = b.M;
    for (std::size_t i = 0; i < b.dim; ++i) {
        K[i][i] -= 1.0;
        for (std::size_t j = 0; j < b.dim; ++j) K[i][j] -= b.Bb[i][j];
    }
    return K;
}

// --------------------------------------------------------------------------
// The two structural obstructions.
// --------------------------------------------------------------------------
inline double asymmetry(Mtx const& X) {
    double a = 0.0;
    for (std::size_t i = 0; i < X.size(); ++i)
        for (std::size_t j = 0; j < X.size(); ++j)
            a = std::max(a, std::abs(X[i][j] - X[j][i]));
    return a;
}

inline double max_abs(Mtx const& X) {
    double a = 0.0;
    for (auto const& r : X)
        for (double v : r) a = std::max(a, std::abs(v));
    return a;
}

// ||XY - YX||_max. Zero exactly when the two share a full eigenbasis, which
// is the condition for independent scalar modal sections to exist.
inline double commutator_norm(Mtx const& X, Mtx const& Y) {
    std::size_t const n = X.size();
    double worst = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < n; ++k)
                s += X[i][k] * Y[k][j] - Y[i][k] * X[k][j];
            worst = std::max(worst, std::abs(s));
        }
    return worst;
}

// --------------------------------------------------------------------------
// Weighted symmetrization (the review's track N2).
//
// For K = S L with S = diag(s_i) positive and L symmetric, the similarity
//
//     Ktil = S^{-1/2} K S^{1/2},   Ktil_ij = sqrt(s_j / s_i) K_ij
//
// is symmetric. The weights are not assumed: they are READ OFF the probed
// operator from the off-diagonal ratio K_{i,i+1} / K_{i+1,i} = s_i / s_{i+1},
// with s_0 fixed to 1 (the transform is invariant to overall scale). If the
// probed operator does not actually have this form, the returned residual
// says so.
// --------------------------------------------------------------------------
struct Weighted {
    Mtx Ktil;
    std::vector<double> s;      // recovered weights, s[0] == 1
    double residual = 0.0;      // asymmetry of Ktil
    bool ok = false;            // every weight strictly positive and finite
};

inline Weighted weight_symmetrize(Mtx const& K) {
    Weighted w;
    std::size_t const n = K.size();
    w.s.assign(n, 1.0);
    w.ok = n > 0u;
    for (std::size_t i = 0; i + 1u < n; ++i) {
        double const up = K[i][i + 1u];      // s_i     / h^2
        double const dn = K[i + 1u][i];      // s_{i+1} / h^2
        if (!(std::abs(up) > 0.0) || !(std::abs(dn) > 0.0)) { w.ok = false; break; }
        w.s[i + 1u] = w.s[i] * (dn / up);
        if (!(w.s[i + 1u] > 0.0) || !std::isfinite(w.s[i + 1u])) {
            w.ok = false;
            break;
        }
    }
    if (!w.ok) return w;
    w.Ktil.assign(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            w.Ktil[i][j] = std::sqrt(w.s[j] / w.s[i]) * K[i][j];
    w.residual = asymmetry(w.Ktil);
    return w;
}

// --------------------------------------------------------------------------
// Joint operator closure (the review's section 5).
//
//     V = span { w(K, D) b : w an operator word }
//
// grown breadth-first: start from b, and for every basis direction already
// held, push K v and D v through modified Gram-Schmidt. Stops when a whole
// generation adds nothing, which is the definition of closure. Returns the
// dimension and the orthonormal basis.
// --------------------------------------------------------------------------
struct Closure {
    std::vector<std::vector<double>> basis;   // orthonormal rows
    std::size_t dim = 0;
    std::size_t words = 0;                    // candidates generated
    unsigned long long macs = 0;
};

inline bool push_orth(std::vector<std::vector<double>>& basis,
                      std::vector<double> v, double tol) {
    double const n0 = wlcost::norm_counted(v);
    if (!(n0 > 0.0)) return false;
    for (int pass = 0; pass < 2; ++pass)
        for (auto const& q : basis) {
            double const d = wlcost::dot_counted(q, v);
            wlcost::axpy_sub_counted(v, d, q);
        }
    double const nv = wlcost::norm_counted(v);
    if (nv <= tol * n0) return false;
    wlcost::scale_counted(v, 1.0 / nv);
    basis.push_back(std::move(v));
    return true;
}

inline Closure joint_closure(Mtx const& K, Mtx const& D,
                             std::vector<double> const& b,
                             double tol = 1e-10) {
    Closure c;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<std::vector<double>> basis;
    (void)push_orth(basis, b, tol);
    std::size_t frontier = 0;
    while (frontier < basis.size()) {
        std::size_t const end = basis.size();
        for (std::size_t i = frontier; i < end; ++i) {
            std::vector<double> const v = basis[i];
            ++c.words;
            (void)push_orth(basis, wlop::matvec(K, v), tol);
            ++c.words;
            (void)push_orth(basis, wlop::matvec(D, v), tol);
        }
        frontier = end;
    }
    c.dim = basis.size();
    c.basis = std::move(basis);
    c.macs = wlcost::g_macs - t0;
    return c;
}

// Single-operator Krylov closure, for the comparison the bound needs.
inline Closure krylov_closure(Mtx const& K, std::vector<double> const& b,
                              double tol = 1e-10) {
    Closure c;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<std::vector<double>> basis;
    (void)push_orth(basis, b, tol);
    std::size_t frontier = 0;
    while (frontier < basis.size()) {
        std::size_t const end = basis.size();
        for (std::size_t i = frontier; i < end; ++i) {
            ++c.words;
            (void)push_orth(basis, wlop::matvec(K, basis[i]), tol);
        }
        frontier = end;
    }
    c.dim = basis.size();
    c.basis = std::move(basis);
    c.macs = wlcost::g_macs - t0;
    return c;
}

// --------------------------------------------------------------------------
// Damped modal realization.
//
// Per retained mode the recursion is
//
//     g^{t+1}_m = coeff_m g^t_m - decay_m g^{t-1}_m + win_m u_t
//     y_t       = sum_m wout_m g^{t+1}_m
//
// which is FOUR multiply-accumulates per mode per step, not three: the decay
// is no longer the constant 1 that the undamped case folds away. When the
// damping is uniform decay_m is the same scalar for every mode and the
// realization is exact; when it is not, decay_m is the best diagonal
// approximation to V^T Bb V and the error is the thing being measured.
// --------------------------------------------------------------------------
struct DModal {
    std::vector<double> coeff;
    std::vector<double> decay;
    std::vector<double> win;
    std::vector<double> wout;
    std::size_t modes = 0;
    double offdiag = 0.0;        // largest off-diagonal of V^T Bb V
    double diagspread = 0.0;     // max - min of the retained decays
    unsigned long long setup_macs = 0;
};

// V^T X V in the eigenbasis, with the off-diagonal mass reported. This is the
// exact obstruction to independent sections: it is zero iff the two operators
// share the eigenbasis.
inline Mtx congruence(wltf::Eigen const& e, Mtx const& X) {
    std::size_t const n = e.values.size();
    Mtx R(n, std::vector<double>(n, 0.0));
    for (std::size_t a = 0; a < n; ++a) {
        std::vector<double> const xv = wlop::matvec(X, e.vectors[a]);
        for (std::size_t b = 0; b < n; ++b) {
            double s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += e.vectors[b][k] * xv[k];
            R[b][a] = s;
        }
    }
    return R;
}

inline DModal build_dmodal(wltf::Eigen const& e, Mtx const& Bb,
                           std::size_t src_idx, std::size_t probe_idx,
                           double gate, double win_scale = 1.0,
                           double wout_scale = 1.0) {
    DModal m;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const n = e.values.size();
    Mtx const R = congruence(e, Bb);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b)
            if (a != b) m.offdiag = std::max(m.offdiag, std::abs(R[a][b]));

    double top = 0.0;
    for (std::size_t j = 0; j < n; ++j)
        top = std::max(top, std::abs(e.vectors[j][src_idx]
                                   * e.vectors[j][probe_idx]));
    wlcost::g_macs += n;
    double lo = 0.0, hi = 0.0;
    bool first = true;
    for (std::size_t j = 0; j < n; ++j) {
        double const w = e.vectors[j][src_idx];
        double const o = e.vectors[j][probe_idx];
        if (std::abs(w * o) <= gate * top) continue;
        // M = I + Bb + K, so the current-state coefficient is 1 + decay + lam.
        m.decay.push_back(R[j][j]);
        m.coeff.push_back(1.0 + R[j][j] + e.values[j]);
        m.win.push_back(w * win_scale);
        m.wout.push_back(o * wout_scale);
        if (first) { lo = hi = R[j][j]; first = false; }
        lo = std::min(lo, R[j][j]);
        hi = std::max(hi, R[j][j]);
    }
    wlcost::g_macs += 2u * n;
    m.modes = m.coeff.size();
    m.diagspread = hi - lo;
    m.setup_macs = wlcost::g_macs - t0;
    return m;
}

inline wltf::Conv run_dmodal(DModal const& m, std::vector<double> const& u) {
    wltf::Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const M = m.modes;
    // When every decay is exactly 1 the damping term is a subtraction, not a
    // multiplication, and charging for it would overstate the undamped cost
    // by a third. Decided by the coefficients, not by a flag the caller sets.
    bool undamped = true;
    for (std::size_t j = 0; j < M; ++j)
        if (m.decay[j] != 1.0) { undamped = false; break; }
    unsigned long long const per = undamped ? 3ull : 4ull;
    std::vector<double> cur(M, 0.0), prev(M, 0.0);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        double y = 0.0;
        for (std::size_t j = 0; j < M; ++j) {
            double const nxt = undamped
                ? (m.coeff[j] * cur[j] - prev[j] + m.win[j] * u[t])
                : (m.coeff[j] * cur[j] - m.decay[j] * prev[j]
                   + m.win[j] * u[t]);
            prev[j] = cur[j];
            cur[j]  = nxt;
            y += m.wout[j] * nxt;
        }
        wlcost::g_macs += per * M;
        r.obs[t] = y;
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------------------
// Analytical modal construction for the homogeneous pinned chain (the
// review's section 3). No eigensolver: O(n) work for a point source and a
// point probe, and exact integer mode selection instead of a floating-point
// gain gate.
//
//     lambda_m = -4 mu sin^2(m pi / 2L),  phi_m(j) = sqrt(2/L) sin(m j pi / L)
//
// with L = interior cells + 1 and mu = (c dt / dx)^2. A mode is inaccessible
// exactly when L | m*s or L | m*p -- a divisibility test, not a threshold.
// --------------------------------------------------------------------------
inline std::size_t gcd_sz(std::size_t a, std::size_t b) {
    while (b != 0u) { std::size_t const t = a % b; a = b; b = t; }
    return a;
}

// M = L - gcd(L,s) - gcd(L,p) + gcd(L,s,p), the review's closed form.
inline std::size_t accessible_modes(std::size_t L, std::size_t s,
                                    std::size_t p) {
    return L - gcd_sz(L, s) - gcd_sz(L, p) + gcd_sz(gcd_sz(L, s), p);
}

// The same count by exhaustive divisibility, as an independent check that the
// closed form is the thing it claims to count.
inline std::size_t accessible_modes_enumerated(std::size_t L, std::size_t s,
                                               std::size_t p) {
    std::size_t live = 0;
    for (std::size_t m = 1; m + 1u <= L; ++m)
        if ((m * s) % L != 0u && (m * p) % L != 0u) ++live;
    return live;
}

inline DModal analytic_modal(std::size_t L, double mu, double decay,
                             std::size_t s, std::size_t p) {
    DModal m;
    unsigned long long const t0 = wlcost::g_macs;
    double const pi = 3.14159265358979323846;
    double const amp = std::sqrt(2.0 / static_cast<double>(L));
    for (std::size_t k = 1; k + 1u <= L; ++k) {
        if ((k * s) % L == 0u || (k * p) % L == 0u) continue;   // exact
        double const th = pi * static_cast<double>(k)
                        / (2.0 * static_cast<double>(L));
        double const sn = std::sin(th);
        double const lam = -4.0 * mu * sn * sn;
        m.coeff.push_back(1.0 + decay + lam);
        m.decay.push_back(decay);
        m.win.push_back(amp * std::sin(pi * static_cast<double>(k * s)
                                     / static_cast<double>(L)));
        m.wout.push_back(amp * std::sin(pi * static_cast<double>(k * p)
                                      / static_cast<double>(L)));
        wlcost::g_macs += 6u;    // the per-mode arithmetic, counted
    }
    m.modes = m.coeff.size();
    m.setup_macs = wlcost::g_macs - t0;
    return m;
}

// --------------------------------------------------------------------------
// The fair baseline the 001L report did not use: a stencil that steps ONLY
// the closed region, instead of the whole grid including cells the observable
// cannot see. Built as the stacked restricted operator so op_cost prices it
// on exactly the same scale as everything else.
// --------------------------------------------------------------------------
inline Mtx stacked_restricted(Blocks const& b) {
    std::size_t const n = b.dim;
    Mtx A(2u * n, std::vector<double>(2u * n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            A[i][j]         = b.M[i][j];
            A[i][n + j]     = -b.Bb[i][j];
        }
        A[n + i][i] = 1.0;
    }
    return A;
}

} // namespace wldc
