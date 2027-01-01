#pragma once
// WL-OP-002E -- localized damping as a low-rank interaction.
//
// Everything before this experiment removed unnecessary STATE dimensions.
// This one asks a different question: when a localized part of the medium
// changes, how much of the computation has to be redone?
//
// The damped update that fdtd_cpu_omp actually performs is
//
//     u_{t+1} = (2I + K - D) u_t - (I - D) u_{t-1} + b u_t^in,
//
// with D = diag(alpha_i dt). Its z-transform gives the SPATIAL quadratic
// pencil
//
//     Q(z) = z^2 I - z (2I + K - D) + (I - D),
//
// and if the damping changes on a set of cells, D -> D + U Delta U^T with U a
// selection matrix, then
//
//     Q(z) = Q_0(z) + (z - 1) U Delta U^T.                           (identity)
//
// The perturbation stays low rank in the SPATIAL dimension, of rank at most
// the number of modified cells, however the global dynamics change.
//
// Two competing corrections are implemented and priced against each other,
// which is what the review asked for:
//
//  * the spatial pencil route, Woodbury on an n x n matrix;
//  * the stacked route, Woodbury on the 2n x 2n temporal operator, where the
//    same damping change is ALSO low rank:
//      dA = [[-U Delta U^T, +U Delta U^T], [0, 0]]
//         = [U; 0] Delta [-U^T, U^T],   again of rank at most k.
//
// Both are correct. The spatial one factorizes a matrix of half the side, so
// its base factorization is about 8x cheaper, and that is a prediction this
// file measures rather than assumes.
//
// Since U selects cells, U^T M U is a submatrix and needs no multiplication,
// and Q_0^{-1} U depends only on WHICH cells changed, not by how much -- so
// repeated changes to the same region reuse it and pay only the small solve.

#include "op_cost.hpp"
#include "tensor_closure.hpp"

#include "core/grid.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "medium/medium.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

namespace wlpc {

using Cplx = std::complex<double>;
using CMtx = std::vector<std::vector<Cplx>>;
using CVec = std::vector<Cplx>;
using Mtx = std::vector<std::vector<double>>;

// --------------------------------------------------------------- complex LU

struct LU {
    CMtx lu;
    std::vector<std::size_t> piv;
    bool ok = false;
    double growth = 0.0;         // max |pivot| / min |pivot|, a conditioning hint
    unsigned long long macs = 0;
};

inline LU lu_factor(CMtx A) {
    LU f;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const n = A.size();
    if (n == 0u) { f.macs = 0; return f; }
    // Built by construction rather than by resize(): on this project's
    // warning settings GCC cannot prove the resized buffer is non-null and
    // reports -Werror=null-dereference inside libstdc++. The same workaround
    // is already documented in transfer_compression.hpp's eigensolver.
    std::vector<std::size_t> piv(n, 0u);
    for (std::size_t i = 0; i < n; ++i) piv[i] = i;
    f.piv = std::move(piv);
    double big = 0.0, small = 1e300;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1u; i < n; ++i)
            if (std::abs(A[i][k]) > std::abs(A[p][k])) p = i;
        if (!(std::abs(A[p][k]) > 0.0)) { f.macs = wlcost::g_macs - t0; return f; }
        std::swap(A[k], A[p]);
        std::swap(f.piv[k], f.piv[p]);
        double const ap = std::abs(A[k][k]);
        big = std::max(big, ap);
        small = std::min(small, ap);
        for (std::size_t i = k + 1u; i < n; ++i) {
            A[i][k] /= A[k][k];
            Cplx const m = A[i][k];
            if (m == Cplx(0.0, 0.0)) continue;
            for (std::size_t j = k + 1u; j < n; ++j) {
                A[i][j] -= m * A[k][j];
                wlcost::g_macs += 4u;      // one complex multiply-add
            }
        }
    }
    f.lu = std::move(A);
    f.ok = true;
    f.growth = small > 0.0 ? big / small : 1e300;
    f.macs = wlcost::g_macs - t0;
    return f;
}

inline CVec lu_solve(LU const& f, CVec const& rhs) {
    std::size_t const n = f.lu.size();
    if (n == 0u) return {};
    CVec x(n, Cplx(0.0, 0.0));
    // at(): GCC 15 cannot prove the buffer is non-null here and the
    // project builds with -Werror=null-dereference. n > 0 is guarded above.
    for (std::size_t i = 0; i < n; ++i) x.at(i) = rhs.at(f.piv[i]);
    for (std::size_t i = 1; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) {
            x[i] -= f.lu[i][j] * x[j];
            wlcost::g_macs += 4u;
        }
    for (std::size_t i = n; i-- > 0u;) {
        for (std::size_t j = i + 1u; j < n; ++j) {
            x[i] -= f.lu[i][j] * x[j];
            wlcost::g_macs += 4u;
        }
        x[i] /= f.lu[i][i];
    }
    return x;
}

// Solve with the TRANSPOSE, for the observation vector.
inline CVec lu_solve_transpose(CMtx const& A, CVec const& rhs) {
    std::size_t const n = A.size();
    CMtx At(n, CVec(n, Cplx(0.0, 0.0)));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) At[i][j] = A[j][i];
    auto const f = lu_factor(At);
    if (!f.ok) return CVec(n, Cplx(0.0, 0.0));
    return lu_solve(f, rhs);
}

// ----------------------------------------------------------- the operator

struct Spatial {
    Mtx K;                       // the Laplacian part, damping-independent
    std::vector<double> d;       // D = diag(d), d_i = alpha_i * dt
    std::size_t n = 0;
    bool ok = false;
};

// Extract K and D from the operator the FDTD kernel actually builds, for a
// medium whose damping may vary cell by cell.
inline Spatial extract_spatial(wavelab::Index nx, wavelab::Index ny,
                               std::vector<double> const& alpha_interior,
                               double cfl_fraction = 0.4) {
    using namespace wavelab;
    Spatial s;
    auto const g = wltc::make_grid2(nx, ny);
    auto med = Medium<2>::uniform(g, Real{1}, Real{0});
    std::size_t const inx = static_cast<std::size_t>(nx) - 2u;
    std::size_t const iny = static_cast<std::size_t>(ny) - 2u;
    if (alpha_interior.size() != inx * iny) return s;

    // Place the per-cell damping on the interior cells, in the same order
    // interior_index uses.
    Real* a = med.alpha.data();
    for (std::size_t i = 1; i + 1u < static_cast<std::size_t>(nx); ++i)
        for (std::size_t j = 1; j + 1u < static_cast<std::size_t>(ny); ++j) {
            std::size_t const flat = i * static_cast<std::size_t>(ny) + j;
            a[flat] = static_cast<Real>(
                alpha_interior[wltc::interior_index(i, j,
                        static_cast<std::size_t>(ny))]);
        }

    Real const dt = static_cast<Real>(cfl_fraction)
                  * cfl_dt_max<2>(g, med.max_c());
    if (!damped_cfl_satisfied<2>(g, med.max_c(), med.max_alpha(), dt)) return s;

    auto const A = wltc::extract_A2(med, g, dt);
    auto const blk = wltc::interior_blocks(A, static_cast<std::size_t>(nx),
                                           static_cast<std::size_t>(ny));
    s.n = blk.dim;
    s.K = blk.K;
    s.d.assign(s.n, 0.0);
    // Bb = I - D, so D = I - Bb.
    for (std::size_t i = 0; i < s.n; ++i) s.d[i] = 1.0 - blk.Bb[i][i];
    s.ok = true;
    return s;
}

// Q(z) = z^2 I - z (2I + K - D) + (I - D).
inline CMtx pencil(Spatial const& s, Cplx z) {
    std::size_t const n = s.n;
    CMtx Q(n, CVec(n, Cplx(0.0, 0.0)));
    Cplx const z2 = z * z;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) Q[i][j] = -z * s.K[i][j];
        Q[i][i] += z2 - z * (2.0 - s.d[i]) + (1.0 - s.d[i]);
    }
    return Q;
}

// The 2n x 2n stacked operator, for the competing route.
inline CMtx stacked_resolvent_matrix(Spatial const& s, Cplx z) {
    std::size_t const n = s.n;
    CMtx R(2u * n, CVec(2u * n, Cplx(0.0, 0.0)));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            // zI - A, with A = [[2I + K - D, -(I - D)], [I, 0]].
            R[i][j] = -s.K[i][j];
            R[i][n + j] = Cplx(0.0, 0.0);
        }
        R[i][i] += z - (2.0 - s.d[i]);
        R[i][n + i] = (1.0 - s.d[i]);
        R[n + i][i] = -1.0;
        R[n + i][n + i] = z;
    }
    return R;
}

// ------------------------------------------------------------- transfer

// H(z) = z^2 c^T Q(z)^{-1} b for the operator this project realizes. The
// power of z depends on where the input enters and where the output is read;
// 002E measures which exponent is right rather than assuming it.
inline Cplx transfer_direct(Spatial const& s, Cplx z, std::size_t src,
                            std::size_t prb, int zpow,
                            unsigned long long& macs, double* growth) {
    unsigned long long const t0 = wlcost::g_macs;
    if (s.n == 0u) return Cplx(0.0, 0.0);
    auto const Q = pencil(s, z);
    auto const f = lu_factor(Q);
    if (growth) *growth = f.growth;
    if (!f.ok) { macs += wlcost::g_macs - t0; return Cplx(0.0, 0.0); }
    CVec b(s.n, Cplx(0.0, 0.0));
    b.at(src) = 1.0;
    auto const x = lu_solve(f, b);
    Cplx out = x.at(prb);
    for (int k = 0; k < zpow; ++k) out *= z;
    macs += wlcost::g_macs - t0;
    return out;
}

// The reference: the truncated series sum of the measured impulse response,
// which depends on no pencil algebra at all.
inline Cplx transfer_series(std::vector<double> const& h, Cplx z) {
    Cplx acc(0.0, 0.0), zi(1.0, 0.0);
    Cplx const inv = Cplx(1.0, 0.0) / z;
    for (double v : h) {
        acc += v * zi;
        zi *= inv;
    }
    return acc;
}

// ------------------------------------------------------- Woodbury, spatial

// Everything about the base operator that a perturbation on `cells` needs.
// Built once and reused for every Delta on the same cells.
struct BaseFactor {
    LU f;
    Cplx cQb = Cplx(0.0, 0.0);   // c^T Q_0^{-1} b
    CVec cQU, UQb;               // c^T Q_0^{-1} U  and  U^T Q_0^{-1} b
    CMtx UQU;                    // U^T Q_0^{-1} U, the k x k submatrix
    CMtx QU;                     // n x k: the FULL columns Q_0^{-1} u_a
    CVec Qb;                     // n: Q_0^{-1} b
    std::vector<std::size_t> cells;
    unsigned long long macs = 0;
    bool ok = false;
};

inline BaseFactor base_factor(Spatial const& s0, Cplx z, std::size_t src,
                              std::size_t prb,
                              std::vector<std::size_t> const& cells) {
    BaseFactor bf;
    unsigned long long const t0 = wlcost::g_macs;
    if (s0.n == 0u || cells.empty()) return bf;
    bf.cells = cells;
    auto const Q0 = pencil(s0, z);
    bf.f = lu_factor(Q0);
    if (!bf.f.ok) { bf.macs = wlcost::g_macs - t0; return bf; }

    CVec b(s0.n, Cplx(0.0, 0.0));
    b.at(src) = 1.0;
    bf.Qb = lu_solve(bf.f, b);
    bf.cQb = bf.Qb.at(prb);
    std::size_t const k = cells.size();
    bf.UQb.assign(k, Cplx(0.0, 0.0));
    for (std::size_t a = 0; a < k; ++a) bf.UQb.at(a) = bf.Qb.at(cells[a]);

    CVec c(s0.n, Cplx(0.0, 0.0));
    c.at(prb) = 1.0;
    auto const cQ = lu_solve_transpose(Q0, c);
    bf.cQU.assign(k, Cplx(0.0, 0.0));
    for (std::size_t a = 0; a < k; ++a) bf.cQU.at(a) = cQ.at(cells[a]);

    bf.UQU.assign(k, CVec(k, Cplx(0.0, 0.0)));
    bf.QU.assign(s0.n, CVec(k, Cplx(0.0, 0.0)));
    for (std::size_t a = 0; a < k; ++a) {
        CVec e(s0.n, Cplx(0.0, 0.0));
        e.at(cells[a]) = 1.0;
        auto const col = lu_solve(bf.f, e);
        for (std::size_t i = 0; i < s0.n; ++i) bf.QU[i][a] = col[i];
        for (std::size_t r = 0; r < k; ++r) bf.UQU[r][a] = col[cells[r]];
    }
    bf.ok = true;
    bf.macs = wlcost::g_macs - t0;
    return bf;
}

struct Correction {
    Cplx value = Cplx(0.0, 0.0);
    double small_growth = 0.0;      // conditioning of the k x k system
    unsigned long long macs = 0;
    bool ok = false;
};

// c^T Q^{-1} b for Q = Q_0 + (z-1) U Delta U^T, from the cached base.
// Only the k x k solve is paid per perturbation.
inline Correction woodbury_spatial(BaseFactor const& bf, Cplx z,
                                   std::vector<double> const& delta) {
    Correction r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const k = bf.cells.size();
    if (!bf.ok || delta.size() != k) return r;

    // Inner matrix: Delta^{-1} / (z-1) + U^T Q_0^{-1} U.
    Cplx const w = z - Cplx(1.0, 0.0);
    CMtx S(k, CVec(k, Cplx(0.0, 0.0)));
    for (std::size_t a = 0; a < k; ++a) {
        for (std::size_t bcol = 0; bcol < k; ++bcol) S[a][bcol] = bf.UQU[a][bcol];
        if (delta[a] == 0.0 || w == Cplx(0.0, 0.0)) return r;
        S[a][a] += Cplx(1.0, 0.0) / (w * delta[a]);
    }
    auto const sf = lu_factor(S);
    if (!sf.ok) { r.macs = wlcost::g_macs - t0; return r; }
    r.small_growth = sf.growth;
    auto const y = lu_solve(sf, bf.UQb);
    Cplx acc = bf.cQb;
    for (std::size_t a = 0; a < k; ++a) {
        acc -= bf.cQU[a] * y[a];
        wlcost::g_macs += 4u;
    }
    r.value = acc;
    r.ok = true;
    r.macs = wlcost::g_macs - t0;
    return r;
}

// A general rank-k update Q = Q_0 + U V^T, with V^T given as k x n. Reuses
// exactly the same cached base as the diagonal damping case, which is the
// point: a combined wave-speed and damping change (E8) is still one rank-k
// update with the SAME left factor U, only a different right factor.
//
//   K = diag(kappa) L, so scaling c on a cell scales that row of K:
//   dK = U Gamma (U^T K), and with the damping term,
//   V^T = -z Gamma (U^T K) + (z - 1) Delta U^T.
inline Correction woodbury_general(BaseFactor const& bf, CMtx const& Vt) {
    Correction r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const k = bf.cells.size();
    if (!bf.ok || Vt.size() != k) return r;
    std::size_t const n = bf.QU.size();

    // Inner: I + V^T Q_0^{-1} U   (k x k)
    CMtx S(k, CVec(k, Cplx(0.0, 0.0)));
    for (std::size_t a = 0; a < k; ++a)
        for (std::size_t bcol = 0; bcol < k; ++bcol) {
            Cplx acc = (a == bcol) ? Cplx(1.0, 0.0) : Cplx(0.0, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                if (Vt[a][i] == Cplx(0.0, 0.0)) continue;
                acc += Vt[a][i] * bf.QU[i][bcol];
                wlcost::g_macs += 4u;
            }
            S[a][bcol] = acc;
        }
    auto const sf = lu_factor(S);
    if (!sf.ok) { r.macs = wlcost::g_macs - t0; return r; }
    r.small_growth = sf.growth;

    // rhs: V^T Q_0^{-1} b
    CVec rhs(k, Cplx(0.0, 0.0));
    for (std::size_t a = 0; a < k; ++a) {
        Cplx acc(0.0, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (Vt[a][i] == Cplx(0.0, 0.0)) continue;
            acc += Vt[a][i] * bf.Qb[i];
            wlcost::g_macs += 4u;
        }
        rhs[a] = acc;
    }
    auto const y = lu_solve(sf, rhs);
    Cplx acc = bf.cQb;
    for (std::size_t a = 0; a < k; ++a) {
        acc -= bf.cQU[a] * y[a];
        wlcost::g_macs += 4u;
    }
    r.value = acc;
    r.ok = true;
    r.macs = wlcost::g_macs - t0;
    return r;
}

// ------------------------------------------------------- Woodbury, stacked

// The same damping change on the 2n x 2n temporal operator. Correct, and
// priced here only to compare against the spatial route.
inline Correction woodbury_stacked(Spatial const& s0, Cplx z, std::size_t src,
                                   std::size_t prb,
                                   std::vector<std::size_t> const& cells,
                                   std::vector<double> const& delta) {
    Correction r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const n = s0.n, k = cells.size();
    if (n == 0u || k == 0u || delta.size() != k) return r;
    auto const R0 = stacked_resolvent_matrix(s0, z);
    auto const f = lu_factor(R0);
    if (!f.ok) { r.macs = wlcost::g_macs - t0; return r; }

    // dA = [U; 0] Delta [-U^T, U^T]; so (zI - A) = (zI - A_0) - E F^T with
    // E = [U; 0] Delta and F^T = [-U^T, U^T].
    CMtx EcolQ(k, CVec(2u * n, Cplx(0.0, 0.0)));
    std::vector<CVec> Qe(k);
    for (std::size_t a = 0; a < k; ++a) {
        CVec e(2u * n, Cplx(0.0, 0.0));
        e.at(cells[a]) = delta[a];
        Qe[a] = lu_solve(f, e);
    }
    CVec bvec(2u * n, Cplx(0.0, 0.0));
    bvec.at(src) = 1.0;
    auto const Qb = lu_solve(f, bvec);
    CVec cvec(2u * n, Cplx(0.0, 0.0));
    cvec.at(prb) = 1.0;
    // cQ = M_0^{-T} c, so cQ . x = c^T M_0^{-1} x for any x.
    auto const cQ = lu_solve_transpose(R0, cvec);

    // Inner system I - F^T Q_0^{-1} E, with F^T x = -x[cell] + x[n + cell].
    CMtx S(k, CVec(k, Cplx(0.0, 0.0)));
    for (std::size_t a = 0; a < k; ++a) {
        for (std::size_t bcol = 0; bcol < k; ++bcol) {
            Cplx const v = -Qe.at(bcol).at(cells[a])
                         + Qe.at(bcol).at(n + cells[a]);
            S[a][bcol] = (a == bcol ? Cplx(1.0, 0.0) : Cplx(0.0, 0.0)) - v;
            wlcost::g_macs += 4u;
        }
    }
    auto const sf = lu_factor(S);
    if (!sf.ok) { r.macs = wlcost::g_macs - t0; return r; }
    r.small_growth = sf.growth;
    CVec rhs(k, Cplx(0.0, 0.0));
    for (std::size_t a = 0; a < k; ++a)
        rhs.at(a) = -Qb.at(cells[a]) + Qb.at(n + cells[a]);
    auto const y = lu_solve(sf, rhs);
    Cplx acc = Qb.at(prb);
    for (std::size_t a = 0; a < k; ++a) {
        // c^T M_0^{-1} E_a, and E_a is delta[a] on one row -- NOT
        // cQ . Qe[a], which is c^T M_0^{-1} M_0^{-1} E_a, one inverse too
        // many. The first draft had that, and it showed up as a relative
        // error near 1 while the spatial route sat at 5e-16.
        Cplx const dot = cQ.at(cells[a]) * delta.at(a);
        wlcost::g_macs += 4u;
        acc += dot * y[a];
        wlcost::g_macs += 4u;
    }
    (void)EcolQ;
    // c^T (zI - A)^{-1} b = z c^T Q(z)^{-1} b. Dividing by z here makes the
    // two routes return the SAME quantity, so they can be compared directly;
    // the identity itself is checked in the test.
    if (z == Cplx(0.0, 0.0)) { r.macs = wlcost::g_macs - t0; return r; }
    r.value = acc / z;
    r.ok = true;
    r.macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------- helpers

inline double max_abs_diff(CMtx const& A, CMtx const& B) {
    double m = 0.0;
    for (std::size_t i = 0; i < A.size(); ++i)
        for (std::size_t j = 0; j < A[i].size(); ++j)
            m = std::max(m, std::abs(A[i][j] - B[i][j]));
    return m;
}

inline double max_abs(CMtx const& A) {
    double m = 0.0;
    for (auto const& row : A)
        for (auto const& v : row) m = std::max(m, std::abs(v));
    return m;
}

// Impulse response of the damped stencil, read at one probe.
inline std::vector<double> impulse(Spatial const& s, std::size_t src,
                                   std::size_t prb, std::size_t steps) {
    if (s.n == 0u || steps == 0u) return {};
    std::vector<double> u(s.n, 0.0), up(s.n, 0.0), un(s.n, 0.0);
    std::vector<double> out(steps, 0.0);
    for (std::size_t t = 0; t < steps; ++t) {
        for (std::size_t i = 0; i < s.n; ++i) {
            double acc = (2.0 - s.d[i]) * u[i] - (1.0 - s.d[i]) * up[i];
            for (std::size_t j = 0; j < s.n; ++j)
                if (s.K[i][j] != 0.0) acc += s.K[i][j] * u[j];
            un[i] = acc;
        }
        if (t == 0u) un.at(src) += 1.0;
        up = u;
        u = un;
        out.at(t) = u.at(prb);
    }
    return out;
}

} // namespace wlpc
