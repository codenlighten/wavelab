#pragma once

// WL-OP-002E5 -- the quadratic pencil's cancellation factor.
//
// For the stacked damped wave operator
//
//     A = [[M, -N], [I, 0]],   M = 2I + K - D,   N = I - D,
//     B = (b, 0),
//
// the resolvent satisfies
//
//     (zI - A)^{-1} B = ( z Q(z)^{-1} b ,  Q(z)^{-1} b ),    Q(z) = z^2 I - zM + N
//
// so the least common denominator of its entries -- the input-dependent
// minimal polynomial p_b -- is det Q(z) divided by whatever the adjugate
// shares with it:
//
//     p_b(z) = det Q(z) / g(z),
//     g(z)   = gcd( det Q(z), [adj Q(z) b]_1, ..., [adj Q(z) b]_n ).
//
// Restricted to the joint closure V (dim d), det Q_V has degree 2d, so
//
//     dim R(A,B) = 2 dim V - deg g_V.
//
// This header computes g_V without ever forming a polynomial matrix: it
// builds A restricted to V (+) V as a 2d x 2d matrix over F_p, takes its
// characteristic polynomial (which IS det Q_V up to sign), and divides by the
// certified p_b. Exact division with zero remainder is itself a check of the
// identity above.
//
// LIMITATIONS. Everything is over F_p. A modular computation can only
// understate a rank and can only overstate a gcd, so a factor found here is
// evidence about the rational factor, not proof of it; agreement across
// several primes is reported, and the headline degrees are cross-checked
// against the rational certificates of 002E4. Single input only.

#include "exact_reach.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

namespace wlpf {

using Mat = std::vector<std::vector<long long>>;
using Poly = std::vector<long long>;   // ascending powers

// ---------------------------------------------------------------- utilities

// Takes a const reference and rebuilds by reserve + push_back rather than
// copying the vector. Copy-constructing one std::vector from another is what
// GCC reports as a potential null dereference under the
// -Werror=null-dereference that CI enforces, so this header avoids it
// everywhere.
inline Poly poly_trim(Poly const& in, long long p) {
    Poly a;
    a.reserve(in.size() + 1u);
    for (std::size_t i = 0; i < in.size(); ++i)
        a.push_back(((in[i] % p) + p) % p);
    if (a.empty()) a.push_back(0);
    while (a.size() > 1 && a.back() == 0) a.pop_back();
    return a;
}

inline std::size_t poly_degree(Poly const& a) {
    return a.empty() ? 0 : a.size() - 1;
}

inline Poly poly_mul(Poly const& a, Poly const& b, long long p) {
    if (a.empty() || b.empty()) return Poly{0};
    Poly out(a.size() + b.size() - 1, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i] == 0) continue;
        for (std::size_t j = 0; j < b.size(); ++j) {
            if (b[j] == 0) continue;
            out[i + j] = wlxr::addm(out[i + j],
                                    wlxr::mulm(a[i], b[j], p), p);
        }
    }
    return poly_trim(out, p);
}

inline Poly poly_sub(Poly const& a_in, Poly const& b, long long p) {
    Poly a;
    a.reserve(a_in.size() > b.size() ? a_in.size() + 1u : b.size() + 1u);
    for (std::size_t i = 0; i < a_in.size(); ++i) a.push_back(a_in[i]);
    if (b.size() > a.size()) a.resize(b.size(), 0);
    for (std::size_t i = 0; i < b.size(); ++i)
        a[i] = wlxr::subm(a[i], b[i], p);
    return poly_trim(a, p);
}

inline Poly poly_scale(Poly const& in, long long s, long long p) {
    Poly a;
    a.reserve(in.size() + 1u);
    for (std::size_t i = 0; i < in.size(); ++i)
        a.push_back(wlxr::mulm(((in[i] % p) + p) % p, s, p));
    return poly_trim(a, p);
}

// Quotient and remainder of a by b, b nonzero. Returns {q, r}.
inline std::pair<Poly, Poly> poly_divmod(Poly const& a_in, Poly const& b,
                                        long long p) {
    Poly a = poly_trim(a_in, p);
    Poly bb = poly_trim(b, p);
    if (bb.size() == 1 && bb[0] == 0) return {Poly{0}, a};
    if (a.size() < bb.size()) return {Poly{0}, a};
    long long const inv = wlxr::invm(bb.back(), p);
    Poly q(a.size() - bb.size() + 1, 0);
    for (std::size_t k = q.size(); k-- > 0;) {
        long long const f = wlxr::mulm(a[k + bb.size() - 1], inv, p);
        q[k] = f;
        if (f == 0) continue;
        for (std::size_t i = 0; i < bb.size(); ++i)
            a[k + i] = wlxr::subm(a[k + i], wlxr::mulm(f, bb[i], p), p);
    }
    return {poly_trim(q, p), poly_trim(a, p)};
}

inline Poly poly_gcd(Poly a, Poly b, long long p) {
    // std::move into poly_trim's by-value parameter: passing by name copies
    // the vector, and that copy is what GCC flags under
    // -Werror=null-dereference, which CI enforces.
    a = poly_trim(a, p);
    b = poly_trim(b, p);
    // Swap rather than copy-assign: a vector copy here is what GCC flags as a
    // potential null dereference under -Werror=null-dereference, and CI
    // enforces that warning.
    while (!(b.size() == 1 && b[0] == 0)) {
        Poly r = poly_divmod(a, b, p).second;
        a.swap(b);
        b.swap(r);
    }
    if (!(a.size() == 1 && a[0] == 0))
        a = poly_scale(a, wlxr::invm(a.back(), p), p);   // monic
    return a;
}

// z^deg * a(1/z): the reversal. Roots of a and of its reversal are mutual
// reciprocals, so a == reversal (up to a constant) means the roots come in
// reciprocal pairs.
inline Poly poly_reverse(Poly const& in, long long p) {
    Poly const a = poly_trim(in, p);
    Poly out;
    out.reserve(a.size());
    for (std::size_t i = a.size(); i-- > 0;) out.push_back(a[i]);
    return poly_trim(out, p);
}

inline long long poly_eval(Poly const& a, long long z, long long p) {
    long long acc = 0;
    for (std::size_t i = a.size(); i-- > 0;)
        acc = wlxr::addm(wlxr::mulm(acc, z, p), a[i], p);
    return acc;
}

// ------------------------------------------------- the restricted operator

struct Restricted {
    std::size_t d = 0;          // dim V
    Mat A;                      // A restricted to V (+) V, size 2d x 2d
    Mat M;                      // M = 2I + K - D restricted to V, size d x d
    Mat N;                      // N = I - D restricted to V, size d x d
    bool invariant = false;     // M V and N V really lie inside V
    bool ok = false;
};

// A basis of V in reduced row echelon form, together with its pivots; the
// coordinates of any v in V are then simply v[pivots[i]].
inline Restricted restrict_to_closure(wlxr::Model const& m,
                                      std::vector<long long> const& b) {
    Restricted out;
    if (!m.ok || b.size() != m.n) return out;
    long long const p = m.p;

    wlxr::Echelon ech(p);
    std::vector<std::vector<long long>> queue;
    if (ech.insert(b)) queue.push_back(b);
    for (std::size_t q = 0; q < queue.size(); ++q) {
        auto const kv = wlxr::apply_K(m, queue[q]);
        if (ech.insert(kv)) queue.push_back(kv);
        auto const dv = wlxr::apply_D(m, queue[q]);
        if (ech.insert(dv)) queue.push_back(dv);
    }
    auto const basis = ech.canonical();
    std::vector<std::size_t> piv = ech.pivots;
    std::sort(piv.begin(), piv.end());
    std::size_t const d = basis.size();
    out.d = d;
    if (d == 0) return out;

    // Coordinates of w in V, and a check that w really is in V.
    auto coords = [&](std::vector<long long> const& w, bool& inside) {
        std::vector<long long> c(d, 0);
        for (std::size_t i = 0; i < d; ++i) c[i] = w[piv[i]];
        // Rebuild and compare: sum_i c_i * basis_i must be w exactly.
        std::vector<long long> back(m.n, 0);
        for (std::size_t i = 0; i < d; ++i) {
            if (c[i] == 0) continue;
            for (std::size_t j = 0; j < m.n; ++j)
                if (basis[i][j] != 0)
                    back[j] = wlxr::addm(back[j],
                                         wlxr::mulm(c[i], basis[i][j], p), p);
        }
        for (std::size_t j = 0; j < m.n; ++j)
            if (back[j] != w[j]) inside = false;
        return c;
    };

    bool inside = true;
    Mat MV(d, std::vector<long long>(d, 0));
    Mat NV(d, std::vector<long long>(d, 0));
    for (std::size_t col = 0; col < d; ++col) {
        // M = 2I + K - D, N = I - D, applied to the col-th basis vector.
        auto const kv = wlxr::apply_K(m, basis[col]);
        auto const dv = wlxr::apply_D(m, basis[col]);
        std::vector<long long> mv(m.n, 0), nv(m.n, 0);
        for (std::size_t j = 0; j < m.n; ++j) {
            long long const two_u = wlxr::addm(basis[col][j], basis[col][j], p);
            mv[j] = wlxr::subm(wlxr::addm(two_u, kv[j], p), dv[j], p);
            nv[j] = wlxr::subm(basis[col][j], dv[j], p);
        }
        auto const cm = coords(mv, inside);
        auto const cn = coords(nv, inside);
        for (std::size_t r = 0; r < d; ++r) {
            MV[r][col] = cm[r];
            NV[r][col] = cn[r];
        }
    }
    out.invariant = inside;
    out.M = MV;
    out.N = NV;

    // A|_{V+V} = [[M, -N], [I, 0]]
    out.A.assign(2 * d, std::vector<long long>(2 * d, 0));
    for (std::size_t r = 0; r < d; ++r) {
        for (std::size_t c = 0; c < d; ++c) {
            out.A[r][c] = MV[r][c];
            out.A[r][d + c] = wlxr::subm(0, NV[r][c], p);
        }
        out.A[d + r][r] = 1 % p;
    }
    out.ok = true;
    return out;
}

// ------------------------------------------- characteristic polynomial

// Upper Hessenberg form by similarity over F_p, then the standard Hessenberg
// recurrence. O(n^3).
inline Poly charpoly(Mat a, long long p) {
    std::size_t const n = a.size();
    if (n == 0) return Poly{1};
    for (std::size_t k = 0; k + 2 < n; ++k) {
        // Find a nonzero pivot at or below row k+1 in column k.
        std::size_t piv = n;
        for (std::size_t r = k + 1; r < n; ++r)
            if (a[r][k] != 0) { piv = r; break; }
        if (piv == n) continue;
        if (piv != k + 1) {
            std::swap(a[piv], a[k + 1]);
            for (std::size_t r = 0; r < n; ++r)
                std::swap(a[r][piv], a[r][k + 1]);
        }
        long long const inv = wlxr::invm(a[k + 1][k], p);
        for (std::size_t r = k + 2; r < n; ++r) {
            if (a[r][k] == 0) continue;
            long long const f = wlxr::mulm(a[r][k], inv, p);
            for (std::size_t c = 0; c < n; ++c)
                a[r][c] = wlxr::subm(a[r][c], wlxr::mulm(f, a[k + 1][c], p), p);
            for (std::size_t rr = 0; rr < n; ++rr)
                a[rr][k + 1] = wlxr::addm(a[rr][k + 1],
                                          wlxr::mulm(f, a[rr][r], p), p);
        }
    }
    std::vector<Poly> pp(n + 1);
    pp[0] = Poly{1 % p};
    for (std::size_t m = 1; m <= n; ++m) {
        Poly const lin{wlxr::subm(0, a[m - 1][m - 1], p), 1 % p};
        pp[m] = poly_mul(lin, pp[m - 1], p);
        long long prod = 1 % p;
        for (std::size_t i = 1; i < m; ++i) {
            prod = wlxr::mulm(prod, a[m - i][m - i - 1], p);
            if (prod == 0) break;
            long long const h = a[m - i - 1][m - 1];
            if (h == 0) continue;
            pp[m] = poly_sub(pp[m],
                             poly_scale(pp[m - i - 1],
                                        wlxr::mulm(h, prod, p), p), p);
        }
    }
    return poly_trim(pp[n], p);
}

// ------------------------------------------------ the cancellation factor

struct Factor {
    std::size_t dim_v = 0;
    std::size_t dim_r = 0;
    Poly charpoly_v;     // det Q_V, degree 2 dim V
    Poly p_b;            // the input-dependent minimal polynomial
    Poly g;              // the cancellation factor
    bool divides = false;      // p_b divides charpoly_v with zero remainder
    bool invariant = false;
    bool ok = false;
};

inline Factor cancellation_factor(wlxr::Model const& m, std::size_t src) {
    Factor f;
    std::vector<long long> b(m.n, 0);
    if (!m.ok || src >= m.n) return f;
    b[src] = 1 % m.p;

    auto const res = restrict_to_closure(m, b);
    if (!res.ok) return f;
    f.dim_v = res.d;
    f.invariant = res.invariant;
    f.charpoly_v = charpoly(res.A, m.p);

    auto const dep = wlxr::krylov_dependence(m, src);
    if (!dep.ok) return f;
    f.dim_r = dep.degree;
    // coeffs holds a_0..a_{r-1} of the MONIC p(x) = x^r + sum a_j x^j, so the
    // leading 1 has to be put back before it is a polynomial.
    f.p_b.clear();
    f.p_b.reserve(dep.coeffs.size() + 1u);
    for (std::size_t i = 0; i < dep.coeffs.size(); ++i)
        f.p_b.push_back(dep.coeffs[i]);
    f.p_b.push_back(1 % m.p);
    f.p_b = poly_trim(f.p_b, m.p);

    auto const qr = poly_divmod(f.charpoly_v, f.p_b, m.p);
    f.divides = (qr.second.size() == 1 && qr.second[0] == 0);
    f.g = qr.first;
    f.ok = true;
    return f;
}

// ------------------------------------------- explicit matrices and solving

// The full stacked operator as a dense matrix, by probing it with unit
// vectors -- never assumed from its intended form.
inline Mat stacked_matrix(wlxr::Model const& m) {
    std::size_t const dim = 2u * m.n;
    Mat a(dim, std::vector<long long>(dim, 0));
    for (std::size_t c = 0; c < dim; ++c) {
        std::vector<long long> e(dim, 0);
        e[c] = 1 % m.p;
        auto const col = wlxr::apply_stacked(m, e);
        for (std::size_t r = 0; r < dim; ++r) a[r][c] = col[r];
    }
    return a;
}

// Q(z) = z^2 I - z M + N on the interior, again by probing.
inline Mat pencil_at(wlxr::Model const& m, long long z) {
    Mat q(m.n, std::vector<long long>(m.n, 0));
    long long const z2 = wlxr::mulm(z, z, m.p);
    for (std::size_t c = 0; c < m.n; ++c) {
        std::vector<long long> e(m.n, 0);
        e[c] = 1 % m.p;
        auto const kv = wlxr::apply_K(m, e);
        auto const dv = wlxr::apply_D(m, e);
        for (std::size_t r = 0; r < m.n; ++r) {
            long long const two_u = wlxr::addm(e[r], e[r], m.p);
            long long const mv =
                wlxr::subm(wlxr::addm(two_u, kv[r], m.p), dv[r], m.p);
            long long const nv = wlxr::subm(e[r], dv[r], m.p);
            long long v = wlxr::subm(nv, wlxr::mulm(z, mv, m.p), m.p);
            if (r == c) v = wlxr::addm(v, z2, m.p);
            q[r][c] = v;
        }
    }
    return q;
}

// Solve a x = rhs over F_p by Gaussian elimination. ok is false if singular.
inline std::vector<long long> solve_mod(Mat a, std::vector<long long> rhs,
                                        long long p, bool& ok) {
    ok = false;
    std::size_t const n = a.size();
    if (n == 0 || rhs.size() != n) return {};
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t piv = n;
        for (std::size_t r = col; r < n; ++r)
            if (a[r][col] != 0) { piv = r; break; }
        if (piv == n) return {};
        std::swap(a[piv], a[col]);
        std::swap(rhs[piv], rhs[col]);
        long long const inv = wlxr::invm(a[col][col], p);
        for (std::size_t c = col; c < n; ++c)
            a[col][c] = wlxr::mulm(a[col][c], inv, p);
        rhs[col] = wlxr::mulm(rhs[col], inv, p);
        for (std::size_t r = 0; r < n; ++r) {
            if (r == col || a[r][col] == 0) continue;
            long long const f = a[r][col];
            for (std::size_t c = col; c < n; ++c)
                a[r][c] = wlxr::subm(a[r][c], wlxr::mulm(f, a[col][c], p), p);
            rhs[r] = wlxr::subm(rhs[r], wlxr::mulm(f, rhs[col], p), p);
        }
    }
    ok = true;
    return rhs;
}

// -------------------------------------------- repeated-eigenvalue counting

inline Poly poly_derivative(Poly const& a, long long p) {
    if (a.size() <= 1) return Poly{0};
    Poly d(a.size() - 1, 0);
    for (std::size_t i = 1; i < a.size(); ++i)
        d[i - 1] = wlxr::mulm(
            a[i], static_cast<long long>(i) % p, p);
    return poly_trim(d, p);
}

// The number of DISTINCT roots of a, counted in the algebraic closure of F_p:
// the degree of a / gcd(a, a'). Over F_p this is exact for the polynomial it
// is handed; whether that polynomial's repeated roots are also repeated over
// Q is a separate question, which is why every figure is taken on several
// primes.
inline std::size_t distinct_roots(Poly const& a, long long p) {
    Poly const g = poly_gcd(a, poly_derivative(a, p), p);
    return poly_degree(poly_divmod(a, g, p).first);
}

} // namespace wlpf
