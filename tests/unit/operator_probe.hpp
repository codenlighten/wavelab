#pragma once
//
// Shared machinery for the WL-OP-001 operator tests.
//
// The stacked state is x_t = [u^t ; u^{t-1}], so one step of the stepper is a
// linear map on R^{2N}:
//
//     x_{t+1} = A x_t
//
// A is obtained by PROBING the real stepper with unit basis vectors. Nothing
// here re-derives the stencil: a hand-written copy of the update would make
// these tests compare the test file against itself, which is the defect that
// left three earlier tests in this project unable to fail.

#include "core/grid.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "medium/medium.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace wlop {

using namespace wavelab;

inline Grid<1> make_grid(Index n, double dx = 1.0) {
    Grid<1> g;
    g.shape   = IVec<1>{n};
    g.spacing = Vec<1>{static_cast<Real>(dx)};
    g.origin  = Vec<1>{Real{0}};
    return g;
}

// dt as wavecli picks it: a fixed fraction of the CFL bound.
inline Real pick_dt(Grid<1> const& g, Real cmax) {
    return static_cast<Real>(0.4) * cfl_dt_max<1>(g, cmax);
}

// One step of the REAL stepper, as a map on the stacked state.
inline std::vector<double> apply_once(Medium<1> const& med, Grid<1> const& g,
                                      Real dt, std::vector<double> const& x) {
    auto const n = static_cast<std::size_t>(g.shape[0]);
    FdtdCpuOmp<1> sim(g, med, dt);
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

// Columns of A, read off the implementation itself.
inline std::vector<std::vector<double>> extract_A(Medium<1> const& med,
                                                  Grid<1> const& g, Real dt) {
    auto const m = 2u * static_cast<std::size_t>(g.shape[0]);
    std::vector<std::vector<double>> A(m, std::vector<double>(m, 0.0));
    for (std::size_t j = 0; j < m; ++j) {
        std::vector<double> e(m, 0.0);
        e[j] = 1.0;
        auto const col = apply_once(med, g, dt, e);
        for (std::size_t i = 0; i < m; ++i) A[i][j] = col[i];
    }
    return A;
}

inline std::vector<double> matvec(std::vector<std::vector<double>> const& M,
                                  std::vector<double> const& x) {
    std::vector<double> y(M.size(), 0.0);
    for (std::size_t i = 0; i < M.size(); ++i) {
        double s = 0.0;
        for (std::size_t j = 0; j < x.size(); ++j) s += M[i][j] * x[j];
        y[i] = s;
    }
    return y;
}

inline std::vector<std::vector<double>> transpose(
        std::vector<std::vector<double>> const& M) {
    std::vector<std::vector<double>> T(M[0].size(),
                                       std::vector<double>(M.size(), 0.0));
    for (std::size_t i = 0; i < M.size(); ++i)
        for (std::size_t j = 0; j < M[i].size(); ++j) T[j][i] = M[i][j];
    return T;
}

inline double norm2(std::vector<double> const& v) {
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

// Dimension of the Krylov space span{v, Av, A^2 v, ...}.
//
// Arnoldi with FULL reorthogonalisation, stopping at the first breakdown.
// Forming [v, Av, ...] as a matrix and taking its rank would not do: powers
// of A destroy the conditioning of that basis long before its true rank is
// reached, so the answer would be a property of the arithmetic rather than
// of the operator. Orthogonalising as we go keeps every basis vector at unit
// scale, and the breakdown step is then the dimension.
inline std::size_t krylov_dim(std::vector<std::vector<double>> const& A,
                              std::vector<double> v, double tol = 1e-8) {
    double const n0 = norm2(v);
    if (n0 <= 0.0) return 0;
    for (double& x : v) x /= n0;
    std::vector<std::vector<double>> Q{v};
    auto const m = A.size();
    for (std::size_t k = 1; k <= m; ++k) {
        auto w = matvec(A, Q.back());
        // twice, to kill the cancellation a single pass leaves behind
        for (int pass = 0; pass < 2; ++pass) {
            for (auto const& q : Q) {
                double d = 0.0;
                for (std::size_t i = 0; i < w.size(); ++i) d += q[i] * w[i];
                for (std::size_t i = 0; i < w.size(); ++i) w[i] -= d * q[i];
            }
        }
        double const nw = norm2(w);
        if (nw < tol) return Q.size();
        for (double& x : w) x /= nw;
        Q.push_back(w);
        if (Q.size() == m) return m;
    }
    return Q.size();
}

// Orthonormal basis of the Krylov space span{v, Av, A^2 v, ...}.
//
// At breakdown the space is A-invariant, so the returned V satisfies
//     A V = V (V^T A V)
// exactly, which is the reduction relation AV = V A_r. krylov_dim is this
// with the basis discarded.
inline std::vector<std::vector<double>> krylov_basis(
        std::vector<std::vector<double>> const& A,
        std::vector<double> v, double tol = 1e-8) {
    std::vector<std::vector<double>> Q;
    double const n0 = norm2(v);
    if (n0 <= 0.0) return Q;
    for (double& x : v) x /= n0;
    Q.push_back(v);
    auto const m = A.size();
    while (Q.size() < m) {
        auto w = matvec(A, Q.back());
        for (int pass = 0; pass < 2; ++pass) {
            for (auto const& q : Q) {
                double d = 0.0;
                for (std::size_t i = 0; i < w.size(); ++i) d += q[i] * w[i];
                for (std::size_t i = 0; i < w.size(); ++i) w[i] -= d * q[i];
            }
        }
        double const nw = norm2(w);
        if (nw < tol) break;
        for (double& x : w) x /= nw;
        Q.push_back(w);
    }
    return Q;
}

// Compress A onto an orthonormal basis: A_r = V^T A V, with V's vectors as
// rows of `Q`.
inline std::vector<std::vector<double>> compress(
        std::vector<std::vector<double>> const& A,
        std::vector<std::vector<double>> const& Q) {
    auto const k = Q.size();
    std::vector<std::vector<double>> Ar(k, std::vector<double>(k, 0.0));
    for (std::size_t j = 0; j < k; ++j) {
        auto const AQj = matvec(A, Q[j]);
        for (std::size_t i = 0; i < k; ++i) {
            double s = 0.0;
            for (std::size_t p = 0; p < AQj.size(); ++p) s += Q[i][p] * AQj[p];
            Ar[i][j] = s;
        }
    }
    return Ar;
}

// Numerical rank by modified Gram-Schmidt with reorthogonalisation.
//
// Preferred over singular values obtained from M^T M: squaring halves the
// precision available to the SMALL singular values, and for an undamped
// oscillatory system the Hankel spectrum then decays smoothly enough that a
// relative cut returns the cut rather than the rank. The first version of
// WL-OP-001C reported a Hankel rank of exactly 20 for four systems whose
// reachable dimensions were 24, 36 and 48 -- a constant answer is the
// signature of measuring one's own threshold.
//
// Columns are taken in order, each orthogonalised twice against the accepted
// basis; a column whose residual falls below tol * (largest column norm) is
// dependent. No squaring anywhere.
inline std::size_t rank_mgs(std::vector<std::vector<double>> const& M,
                            double tol, double& margin_out) {
    auto const rows = M.size();
    if (rows == 0) { margin_out = 0.0; return 0; }
    auto const cols = M[0].size();
    double scale = 0.0;
    for (std::size_t j = 0; j < cols; ++j) {
        double s = 0.0;
        for (std::size_t i = 0; i < rows; ++i) s += M[i][j] * M[i][j];
        scale = std::max(scale, std::sqrt(s));
    }
    if (scale <= 0.0) { margin_out = 0.0; return 0; }

    std::vector<std::vector<double>> Q;
    double smallest_kept = 1e300, largest_dropped = 0.0;
    for (std::size_t j = 0; j < cols; ++j) {
        std::vector<double> w(rows);
        for (std::size_t i = 0; i < rows; ++i) w[i] = M[i][j];
        for (int pass = 0; pass < 2; ++pass) {
            for (auto const& q : Q) {
                double d = 0.0;
                for (std::size_t i = 0; i < rows; ++i) d += q[i] * w[i];
                for (std::size_t i = 0; i < rows; ++i) w[i] -= d * q[i];
            }
        }
        double const nw = norm2(w) / scale;
        if (nw > tol) {
            smallest_kept = std::min(smallest_kept, nw);
            for (double& x : w) x /= (nw * scale);
            Q.push_back(w);
        } else {
            largest_dropped = std::max(largest_dropped, nw);
        }
    }
    margin_out = (largest_dropped > 0.0) ? smallest_kept / largest_dropped
                                         : 1e300;
    return Q.size();
}

// Eigenvalues of a real symmetric matrix, cyclic Jacobi. Returned descending.
inline std::vector<double> sym_eigenvalues(std::vector<std::vector<double>> S,
                                           int sweeps = 60) {
    auto const n = S.size();
    for (int s = 0; s < sweeps; ++s) {
        double off = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j) off += S[i][j] * S[i][j];
        if (off <= 1e-300) break;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                if (std::abs(S[p][q]) <= 1e-300) continue;
                double const theta = (S[q][q] - S[p][p]) / (2.0 * S[p][q]);
                double const t = (theta >= 0.0 ? 1.0 : -1.0)
                    / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                double const c = 1.0 / std::sqrt(t * t + 1.0);
                double const sn = t * c;
                for (std::size_t k = 0; k < n; ++k) {
                    double const akp = S[k][p], akq = S[k][q];
                    S[k][p] = c * akp - sn * akq;
                    S[k][q] = sn * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    double const apk = S[p][k], aqk = S[q][k];
                    S[p][k] = c * apk - sn * aqk;
                    S[q][k] = sn * apk + c * aqk;
                }
            }
        }
    }
    std::vector<double> ev(n);
    for (std::size_t i = 0; i < n; ++i) ev[i] = S[i][i];
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j)
            if (ev[j] > ev[i]) std::swap(ev[i], ev[j]);
    return ev;
}

// Singular values of M, via the eigenvalues of M^T M.
//
// Squaring costs half the available precision for the SMALL singular values,
// which is acceptable here only because rank is read off a gap of many orders
// of magnitude -- the gap is reported with every result so it can be judged
// rather than taken on trust.
inline std::vector<double> singular_values(
        std::vector<std::vector<double>> const& M) {
    auto const cols = M[0].size();
    std::vector<std::vector<double>> G(cols, std::vector<double>(cols, 0.0));
    for (std::size_t i = 0; i < cols; ++i) {
        for (std::size_t j = i; j < cols; ++j) {
            double s = 0.0;
            for (std::size_t r = 0; r < M.size(); ++r) s += M[r][i] * M[r][j];
            G[i][j] = s;
            G[j][i] = s;
        }
    }
    auto ev = sym_eigenvalues(G);
    std::vector<double> sv;
    sv.reserve(ev.size());
    for (double e : ev) sv.push_back(std::sqrt(e > 0.0 ? e : 0.0));
    return sv;
}

} // namespace wlop
