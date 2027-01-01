#pragma once
// WL-OP-002G -- multisource and multiprobe observable closure, by the exact
// rank of each spectral class's gain matrix.
//
// 002C2 answered a yes/no question: for ONE source and ONE probe a degenerate
// class either contributes or cancels, and the cancelling case is decided
// exactly by whether an integer polynomial vanishes modulo Phi_Q.
//
// With p sources and q probes the right object is not vanishing but rank. For
// the spectral projector P_lambda onto one eigenvalue's eigenspace,
//
//     G_lambda = C P_lambda B  =  sum over m in the class of (C phi_m)(phi_m^T B),
//
// a q x p matrix whose rank is the number of independent input-output
// channels that class contributes. The claim under test is
//
//     r = 2 * sum over lambda of rank(C P_lambda B).
//
// Rank needs no threshold either. Every entry of G_lambda is a sum of
// products of four sines, so 16 * (Lx Ly / 4) * G_lambda is a matrix over
// Z[x]/Phi_Q -- the scaling is a positive constant and does not touch rank --
// and rank is the largest k for which some k x k minor is nonzero in that
// ring. Determinants of integer polynomial matrices need no division, so
// cofactor expansion modulo Phi_Q decides it exactly.
//
// rank 0 is precisely 002C2's cancellation, so that result is the p = q = 1
// special case of this one.
//
// A realization follows from the same pivots. If the k x k submatrix on the
// pivot rows R and columns C is nonsingular then
//
//     G = G[:,C] * (G[R,C])^-1 * G[R,:]
//
// exactly when rank(G) = k, so the class is realized by k scalar second-order
// sections sharing its coefficient, with input map V = (G[R,C])^-1 G[R,:] and
// output map U = G[:,C]. The pivots come from the exact computation; only the
// small inverse is numerical.

#include "cyclotomic.hpp"
#include "op_cost.hpp"
#include "tensor_closure.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <vector>

namespace wlmc {

using Poly = wlcy::Poly;
using PMtx = std::vector<std::vector<Poly>>;
using Mtx = std::vector<std::vector<double>>;

struct Site { std::size_t x = 0, y = 0; };

// ---------------------------------------------------------------- exact rank

// Determinant by cofactor expansion, modulo phi. No division, so the ring
// Z[x]/Phi_Q suffices; sizes here are at most 4, giving at most 24 terms.
inline Poly det_mod(PMtx const& M, Poly const& phi) {
    std::size_t const n = M.size();
    if (n == 0u) return Poly{1};
    if (n == 1u) return wlcy::rem_monic(M[0][0], phi);
    Poly acc{0};
    for (std::size_t c = 0; c < n; ++c) {
        if (wlcy::is_zero(wlcy::rem_monic(M[0][c], phi))) continue;
        PMtx sub(n - 1u, std::vector<Poly>(n - 1u, Poly{0}));
        for (std::size_t i = 1; i < n; ++i) {
            std::size_t t = 0;
            for (std::size_t j = 0; j < n; ++j) {
                if (j == c) continue;
                sub[i - 1u][t++] = M[i][j];
            }
        }
        Poly term = wlcy::mul(M[0][c], det_mod(sub, phi));
        term = wlcy::rem_monic(term, phi);
        if (c % 2u == 0u) acc = wlcy::sub(acc, wlcy::sub(Poly{0}, term));
        else              acc = wlcy::sub(acc, term);
    }
    return wlcy::rem_monic(acc, phi);
}

struct Rank {
    std::size_t value = 0;
    std::vector<std::size_t> rows, cols;   // a nonsingular submatrix
    unsigned long long macs = 0;
};

// All k-element subsets of {0, ..., n-1}, in lexicographic order.
inline std::vector<std::vector<std::size_t>> subsets(std::size_t n,
                                                     std::size_t k) {
    std::vector<std::vector<std::size_t>> out;
    if (k == 0u || k > n) return out;
    std::vector<std::size_t> cur(k);
    for (std::size_t i = 0; i < k; ++i) cur[i] = i;
    while (true) {
        out.push_back(cur);
        std::size_t i = k;
        bool advanced = false;
        while (i-- > 0u) {
            if (cur[i] < n - (k - i)) {
                ++cur[i];
                for (std::size_t j = i + 1u; j < k; ++j) cur[j] = cur[j - 1u] + 1u;
                advanced = true;
                break;
            }
        }
        if (!advanced) break;
    }
    return out;
}

// Largest k with a nonvanishing k x k minor. Exact: no threshold anywhere,
// because a determinant over Z[x]/Phi_Q needs no division.
inline Rank exact_rank(PMtx const& M, Poly const& phi) {
    Rank r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const q = M.size();
    std::size_t const p = (q == 0u) ? 0u : M[0].size();
    std::size_t const kmax = (q < p) ? q : p;

    for (std::size_t k = kmax; k > 0u; --k) {
        auto const rsets = subsets(q, k);
        auto const csets = subsets(p, k);
        for (auto const& rs : rsets)
            for (auto const& cs : csets) {
                PMtx sub(k, std::vector<Poly>(k, Poly{0}));
                for (std::size_t a = 0; a < k; ++a)
                    for (std::size_t b = 0; b < k; ++b)
                        sub[a][b] = M[rs[a]][cs[b]];
                if (!wlcy::is_zero(det_mod(sub, phi))) {
                    r.value = k;
                    r.rows = rs;
                    r.cols = cs;
                    r.macs = wlcost::g_macs - t0;
                    return r;
                }
            }
    }
    r.macs = wlcost::g_macs - t0;
    return r;
}

// ------------------------------------------------------- class gain matrices

inline bool excited(std::size_t Lx, std::size_t Ly, std::size_t m,
                    std::size_t n, std::vector<Site> const& sites) {
    for (auto const& s : sites)
        if ((m * s.x) % Lx != 0u && (n * s.y) % Ly != 0u) return true;
    return false;
}

// G_lambda as a numeric q x p matrix, from the class's modes.
inline Mtx gain_numeric(std::size_t Lx, std::size_t Ly,
                        std::vector<std::pair<std::size_t, std::size_t>> const& cls,
                        std::vector<Site> const& srcs,
                        std::vector<Site> const& prbs) {
    double const norm2 = 4.0 / (static_cast<double>(Lx) * static_cast<double>(Ly));
    Mtx G(prbs.size(), std::vector<double>(srcs.size(), 0.0));
    for (std::size_t j = 0; j < prbs.size(); ++j)
        for (std::size_t i = 0; i < srcs.size(); ++i) {
            double acc = 0.0;
            for (auto const& mn : cls) {
                double const a = wltc::sine_amp(Lx, mn.first, prbs[j].x)
                               * wltc::sine_amp(Ly, mn.second, prbs[j].y);
                double const b = wltc::sine_amp(Lx, mn.first, srcs[i].x)
                               * wltc::sine_amp(Ly, mn.second, srcs[i].y);
                acc += a * b;
                wlcost::g_macs += 2u;
            }
            G[j][i] = norm2 * acc;
        }
    return G;
}

// The same matrix over Z[x]/Phi_Q, up to the positive constant norm2/16.
inline PMtx gain_exact(std::size_t Q, std::size_t Lx, std::size_t Ly,
                       std::vector<std::pair<std::size_t, std::size_t>> const& cls,
                       std::vector<Site> const& srcs,
                       std::vector<Site> const& prbs, Poly const& phi) {
    PMtx G(prbs.size(), std::vector<Poly>(srcs.size(), Poly{0}));
    for (std::size_t j = 0; j < prbs.size(); ++j)
        for (std::size_t i = 0; i < srcs.size(); ++i) {
            Poly acc{0};
            for (auto const& mn : cls) {
                Poly const g = wlcy::gain_poly(Q, Lx, Ly, mn.first, mn.second,
                                               srcs[i].x, srcs[i].y,
                                               prbs[j].x, prbs[j].y);
                acc = wlcy::sub(acc, wlcy::sub(Poly{0}, g));
            }
            G[j][i] = wlcy::rem_monic(acc, phi);
        }
    return G;
}

// ------------------------------------------------------------- realization

struct Channel {
    std::vector<double> coeff, decay;      // one per rank dimension
    std::vector<std::vector<double>> win;  // [dim][source]
    std::vector<std::vector<double>> wout; // [dim][probe]
    std::size_t dims = 0, q = 0, p = 0;
    std::size_t classes = 0, rank_zero = 0, modes = 0;
    std::size_t transfer_dim = 0;          // 2 * sum rank
    unsigned long long setup_macs = 0, exact_macs = 0;
    std::vector<std::size_t> ranks;
};

// Solve the small pivot system to obtain V = (G[R,C])^-1 G[R,:].
// Gaussian elimination with partial pivoting; k is at most 4 here.
inline bool skeleton(Mtx const& G, std::vector<std::size_t> const& R,
                     std::vector<std::size_t> const& C,
                     Mtx& U, Mtx& V) {
    std::size_t const k = R.size();
    std::size_t const q = G.size(), p = G[0].size();
    // U = G[:, C]
    U.assign(q, std::vector<double>(k, 0.0));
    for (std::size_t j = 0; j < q; ++j)
        for (std::size_t a = 0; a < k; ++a) U[j][a] = G[j][C[a]];
    // Augmented [ G[R,C] | G[R,:] ], eliminate to get V.
    Mtx aug(k, std::vector<double>(k + p, 0.0));
    for (std::size_t a = 0; a < k; ++a) {
        for (std::size_t b = 0; b < k; ++b) aug[a][b] = G[R[a]][C[b]];
        for (std::size_t i = 0; i < p; ++i) aug[a][k + i] = G[R[a]][i];
    }
    for (std::size_t col = 0; col < k; ++col) {
        std::size_t piv = col;
        for (std::size_t r = col + 1u; r < k; ++r)
            if (std::abs(aug[r][col]) > std::abs(aug[piv][col])) piv = r;
        if (!(std::abs(aug[piv][col]) > 0.0)) return false;
        std::swap(aug[col], aug[piv]);
        double const d = aug[col][col];
        for (std::size_t c = col; c < k + p; ++c) aug[col][c] /= d;
        for (std::size_t r = 0; r < k; ++r) {
            if (r == col) continue;
            double const f = aug[r][col];
            if (f == 0.0) continue;
            for (std::size_t c = col; c < k + p; ++c) {
                aug[r][c] -= f * aug[col][c];
                ++wlcost::g_macs;
            }
        }
    }
    V.assign(k, std::vector<double>(p, 0.0));
    for (std::size_t a = 0; a < k; ++a)
        for (std::size_t i = 0; i < p; ++i) V[a][i] = aug[a][k + i];
    return true;
}

// Build the multichannel realization: accessible modes, exact classes, exact
// rank per class, and rank(G) second-order sections for each.
inline Channel build_channel(std::size_t Lx, std::size_t Ly,
                             double mux, double muy,
                             std::vector<Site> const& srcs,
                             std::vector<Site> const& prbs,
                             double decay) {
    Channel ch;
    unsigned long long const t0 = wlcost::g_macs;
    ch.q = prbs.size();
    ch.p = srcs.size();
    std::size_t const Q = wlcy::lcm_sz(2u * Lx, 2u * Ly);
    Poly const phi = wlcy::cyclotomic(Q);

    // Accessible modes: excited by SOME source and observed by SOME probe.
    std::vector<std::pair<std::size_t, std::size_t>> modes;
    for (std::size_t m = 1; m < Lx; ++m)
        for (std::size_t n = 1; n < Ly; ++n)
            if (excited(Lx, Ly, m, n, srcs) && excited(Lx, Ly, m, n, prbs))
                modes.push_back({m, n});
    ch.modes = modes.size();

    // Group them into exact eigenvalue classes.
    std::vector<Poly> key(modes.size());
    for (std::size_t i = 0; i < modes.size(); ++i) {
        std::vector<std::pair<std::size_t, std::size_t>> ax;
        ax.push_back({modes[i].first, 2u * Lx});
        ax.push_back({modes[i].second, 2u * Ly});
        key[i] = wlcy::rem_monic(wlcy::eigen_poly(Q, ax), phi);
    }
    std::vector<bool> used(modes.size(), false);
    unsigned long long exact0 = wlcost::g_macs;

    for (std::size_t i = 0; i < modes.size(); ++i) {
        if (used[i]) continue;
        std::vector<std::size_t> idx{i};
        used[i] = true;
        for (std::size_t j = i + 1u; j < modes.size(); ++j)
            if (!used[j] && key[j] == key[i]) { used[j] = true; idx.push_back(j); }
        ++ch.classes;

        std::vector<std::pair<std::size_t, std::size_t>> cls;
        for (std::size_t k : idx) cls.push_back(modes[k]);

        auto const Gp = gain_exact(Q, Lx, Ly, cls, srcs, prbs, phi);
        auto const rk = exact_rank(Gp, phi);
        ch.ranks.push_back(rk.value);
        if (rk.value == 0u) { ++ch.rank_zero; continue; }

        auto const Gn = gain_numeric(Lx, Ly, cls, srcs, prbs);
        Mtx U, V;
        if (!skeleton(Gn, rk.rows, rk.cols, U, V)) { ++ch.rank_zero; continue; }

        double const lam = wltc::axis_lambda(Lx, modes[idx[0]].first, mux)
                         + wltc::axis_lambda(Ly, modes[idx[0]].second, muy);
        for (std::size_t a = 0; a < rk.value; ++a) {
            ch.coeff.push_back(1.0 + decay + lam);
            ch.decay.push_back(decay);
            ch.win.push_back(V[a]);
            std::vector<double> o(ch.q, 0.0);
            for (std::size_t j = 0; j < ch.q; ++j) o[j] = U[j][a];
            ch.wout.push_back(o);
            wlcost::g_macs += 6u;
        }
    }
    ch.exact_macs = wlcost::g_macs - exact0;
    ch.dims = ch.coeff.size();
    ch.transfer_dim = 2u * ch.dims;
    ch.setup_macs = wlcost::g_macs - t0;
    return ch;
}

struct MultiRun {
    std::vector<std::vector<double>> obs;   // [probe][t]
    unsigned long long exec_macs = 0;
};

// One second-order recurrence per rank dimension, shared across all sources
// and probes. Costs 2 MACs per dimension per step for the recurrence, plus
// the input and output maps.
inline MultiRun run_channel(Channel const& ch,
                            std::vector<std::vector<double>> const& u) {
    MultiRun r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const T = u.empty() ? 0u : u[0].size();
    std::vector<double> a(ch.dims, 0.0), ap(ch.dims, 0.0);
    r.obs.assign(ch.q, std::vector<double>(T, 0.0));
    bool undamped = true;
    for (std::size_t d = 0; d < ch.dims; ++d)
        if (ch.decay[d] != 1.0) { undamped = false; break; }
    for (std::size_t t = 0; t < T; ++t) {
        for (std::size_t d = 0; d < ch.dims; ++d) {
            double acc = ch.coeff[d] * a[d];
            ++wlcost::g_macs;
            if (undamped) { acc -= ap[d]; }
            else { acc -= ch.decay[d] * ap[d]; ++wlcost::g_macs; }
            for (std::size_t i = 0; i < ch.p; ++i) {
                acc += ch.win[d][i] * u[i][t];
                ++wlcost::g_macs;
            }
            ap[d] = a[d];
            a[d] = acc;
        }
        for (std::size_t j = 0; j < ch.q; ++j) {
            double y = 0.0;
            for (std::size_t d = 0; d < ch.dims; ++d) {
                y += ch.wout[d][j] * a[d];
                ++wlcost::g_macs;
            }
            r.obs[j][t] = y;
        }
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// ------------------------------------------------------- singular values

// One-sided Jacobi SVD: orthogonalizes the COLUMNS of G in place and returns
// the column norms, sorted descending.
//
// This exists because forming G^T G, which is what this project's Jacobi
// eigensolver needs, squares the condition number and floors the smallest
// resolvable singular value near sqrt(eps) * sigma_1 -- about 1e-8 relative.
// That floor has now cost three measurements in this program: 001L's
// compression spectrum, 002G's numerical rank comparison, and the first
// attempt at the Hankel-rank minimality test, where the cliff that needed
// measuring sat BELOW the floor and the result was unreadable.
//
// One-sided Jacobi never forms the normal equations, so each singular value
// comes out with relative accuracy near eps, about 1e-16. It is slower, and
// that is the trade: it is used where the small singular values carry the
// answer, not where only the large ones do.
inline std::vector<double> singular_values(Mtx G, int sweeps = 60) {
    if (G.empty() || G[0].empty()) return {};
    std::size_t const rows = G.size(), cols = G[0].size();
    for (int sw = 0; sw < sweeps; ++sw) {
        bool rotated = false;
        for (std::size_t i = 0; i + 1u < cols; ++i)
            for (std::size_t j = i + 1u; j < cols; ++j) {
                double a = 0.0, b = 0.0, c = 0.0;
                for (std::size_t k = 0; k < rows; ++k) {
                    a += G[k][i] * G[k][i];
                    b += G[k][j] * G[k][j];
                    c += G[k][i] * G[k][j];
                }
                if (!(a > 0.0) || !(b > 0.0)) continue;
                // Orthogonal to working precision already.
                if (std::abs(c) <= 1e-17 * std::sqrt(a * b)) continue;
                double const zeta = (b - a) / (2.0 * c);
                double const t = (zeta >= 0.0 ? 1.0 : -1.0)
                    / (std::abs(zeta) + std::sqrt(1.0 + zeta * zeta));
                double const cs = 1.0 / std::sqrt(1.0 + t * t);
                double const sn = cs * t;
                for (std::size_t k = 0; k < rows; ++k) {
                    double const gi = G[k][i], gj = G[k][j];
                    G[k][i] = cs * gi - sn * gj;
                    G[k][j] = sn * gi + cs * gj;
                }
                rotated = true;
            }
        if (!rotated) break;
    }
    std::vector<double> sv(cols, 0.0);
    for (std::size_t i = 0; i < cols; ++i) {
        double acc = 0.0;
        for (std::size_t k = 0; k < rows; ++k) acc += G[k][i] * G[k][i];
        sv[i] = std::sqrt(acc);
    }
    std::sort(sv.begin(), sv.end(), std::greater<double>());
    return sv;
}

} // namespace wlmc
