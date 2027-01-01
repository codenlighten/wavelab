// WL-OP-002E6 -- exact classification of structure-preserving perturbations.
//
// 002E4 established that the realized spatial operator is K_realized = a L + e I
// for a uniform e, and that this changes nothing structural. That is one
// instance of a general fact, and this header is the general fact made
// checkable.
//
// The claim under test is that "structure preserving" is a statement about ONE
// subspace: the unperturbed spatial Krylov space V = K(K, b) with b = e_s. A
// perturbation K' = K + dK is harmless exactly when V survives as a K'-
// invariant subspace containing b, and there are two separate sufficient
// mechanisms for that:
//
//   (1) POLYNOMIAL.  K' = q(K). Every power of q(K) is a polynomial in K, so
//       K(q(K), b) is contained in V unconditionally. Equality is not
//       automatic: for diagonalizable K with distinct accessible eigenvalues
//       lambda_1..lambda_k the exact dimension is the number of DISTINCT
//       values among q(lambda_1)..q(lambda_k), so the cost of q is exactly the
//       number of eigenvalue collisions it creates. An affine q with nonzero
//       leading coefficient is injective on any set and therefore collides
//       nothing -- which is why a uniform shift and a uniform rescaling are
//       the same fact rather than two.
//
//   (2) RANGE CONTAINMENT.  ran(dK) is contained in V. Then K' V is contained
//       in V and b lies in V, so K(K', b) is contained in V no matter what dK
//       does to the dynamics. Source-aligned feedback is the special case
//       ran(dK) inside span(b).
//
// Mechanism (2) is SUFFICIENT, not necessary: a perturbation that fails it may
// still turn out harmless, and nothing here claims otherwise.
//
// Everything is exact over F_p. Subspaces are compared by their reduced row
// echelon canonical form, so "same dimension" and "same space" stay distinct
// claims; they are reported separately because a similarity transform
// satisfies the first and not the second.
#pragma once

#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>

#include "cyclotomic.hpp"
#include "exact_reach.hpp"

namespace wlpb {

using Rows = std::vector<std::vector<long long>>;

// --------------------------------------------------------------------------
// Dense operators over F_p. The grids here are small enough (n <= 121) that a
// dense representation is the honest choice: these routines exist to apply
// ARBITRARY perturbations, which the matrix-free Model cannot express.
// --------------------------------------------------------------------------

inline Rows identity_rows(std::size_t n, long long p) {
    Rows a;
    a.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<long long> row(n, 0);
        row[i] = 1 % p;
        a.push_back(std::move(row));
    }
    return a;
}

// K as dense rows, read straight out of the matrix-free action so that the two
// cannot drift apart.
inline Rows dense_K(wlxr::Model const& m) {
    Rows a;
    if (!m.ok) return a;
    a.reserve(m.n);
    for (std::size_t i = 0; i < m.n; ++i) a.push_back(std::vector<long long>(m.n, 0));
    for (std::size_t j = 0; j < m.n; ++j) {
        std::vector<long long> e(m.n, 0);
        e[j] = 1 % m.p;
        auto const col = wlxr::apply_K(m, e);
        for (std::size_t i = 0; i < m.n; ++i) a[i][j] = col[i];
    }
    return a;
}

// The stacked 2n x 2n operator built from an ARBITRARY spatial block:
//
//     A = [[ 2I + K - D , -(I - D) ],
//          [     I      ,     0    ]]
//
// With K = dense_K(m) and the model's own damping this reproduces
// wlxr::apply_stacked exactly; that agreement is asserted in the tests.
inline Rows dense_stacked(wlxr::Model const& m, Rows const& K) {
    Rows a;
    if (!m.ok || K.size() != m.n) return a;
    std::size_t const n = m.n;
    a.reserve(2u * n);
    for (std::size_t i = 0; i < 2u * n; ++i) a.push_back(std::vector<long long>(2u * n, 0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) a[i][j] = K[i][j];
        a[i][i] = wlxr::addm(a[i][i], wlxr::subm(2 % m.p, m.d[i], m.p), m.p);
        a[i][n + i] = wlxr::subm(0, wlxr::subm(1 % m.p, m.d[i], m.p), m.p);
        a[n + i][i] = 1 % m.p;
    }
    return a;
}

inline std::vector<long long> apply_rows(Rows const& a,
                                         std::vector<long long> const& v,
                                         long long p) {
    std::vector<long long> out(a.size(), 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        long long acc = 0;
        for (std::size_t j = 0; j < v.size(); ++j) {
            if (a[i][j] != 0 && v[j] != 0) {
                acc = wlxr::addm(acc, wlxr::mulm(a[i][j], v[j], p), p);
            }
        }
        out[i] = acc;
    }
    return out;
}

inline Rows mat_mul(Rows const& a, Rows const& b, long long p) {
    Rows c;
    if (a.empty() || b.empty()) return c;
    std::size_t const n = a.size(), k = b.size(), w = b[0].size();
    c.reserve(n);
    for (std::size_t i = 0; i < n; ++i) c.push_back(std::vector<long long>(w, 0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t t = 0; t < k; ++t) {
            long long const f = a[i][t];
            if (f == 0) continue;
            for (std::size_t j = 0; j < w; ++j) {
                if (b[t][j] != 0) {
                    c[i][j] = wlxr::addm(c[i][j], wlxr::mulm(f, b[t][j], p), p);
                }
            }
        }
    }
    return c;
}

// q(K) = c_0 I + c_1 K + ... + c_deg K^deg, coefficients ASCENDING, by Horner.
inline Rows poly_matrix(Rows const& k, std::vector<long long> const& c,
                        long long p) {
    Rows acc;
    if (k.empty() || c.empty()) return acc;
    std::size_t const n = k.size();
    acc = identity_rows(n, p);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            acc[i][j] = wlxr::mulm(acc[i][j], ((c.back() % p) + p) % p, p);
        }
    }
    for (std::size_t s = c.size() - 1u; s-- > 0u;) {
        acc = mat_mul(acc, k, p);
        long long const cs = ((c[s] % p) + p) % p;
        if (cs != 0) {
            for (std::size_t i = 0; i < n; ++i) {
                acc[i][i] = wlxr::addm(acc[i][i], cs, p);
            }
        }
    }
    return acc;
}

// --------------------------------------------------------------------------
// Subspaces
// --------------------------------------------------------------------------

// The Krylov space of a dense operator from an explicit start vector, returned
// as the echelon itself so that the CANONICAL FORM is available and not only
// the rank.
inline wlxr::Echelon krylov_echelon(Rows const& a,
                                    std::vector<long long> const& v0,
                                    long long p) {
    wlxr::Echelon ech(p);
    std::vector<long long> v = v0;
    std::size_t guard = 0;
    while (ech.insert(v)) {
        v = apply_rows(a, v, p);
        if (++guard > a.size()) break;
    }
    return ech;
}

// Equality of two subspaces of the same ambient space: identical reduced row
// echelon canonical forms. Equal rank is necessary and not sufficient.
inline bool subspace_equal(wlxr::Echelon const& a, wlxr::Echelon const& b) {
    auto const ca = a.canonical();
    auto const cb = b.canonical();
    if (ca.size() != cb.size()) return false;
    for (std::size_t i = 0; i < ca.size(); ++i) {
        if (ca[i].size() != cb[i].size()) return false;
        for (std::size_t j = 0; j < ca[i].size(); ++j) {
            if (ca[i][j] != cb[i][j]) return false;
        }
    }
    return true;
}

// Is every row of `vs` in the span of `basis`? Rebuilds the echelon rather
// than copying one, so the caller's space is untouched.
inline bool spans_contained(Rows const& basis, Rows const& vs, long long p) {
    wlxr::Echelon ech(p);
    for (auto const& r : basis) ech.insert(r);
    std::size_t const rank_before = ech.rank();
    for (auto const& v : vs) {
        if (ech.insert(v)) return false;
    }
    return ech.rank() == rank_before;
}

// --------------------------------------------------------------------------
// The accessible spectrum, in closed form.
//
// lambda_{m,n} = mu (z^m + z^-m + z^n + z^-n - 4) with z a primitive 2L-th root
// of unity, which exists in F_p exactly when p = 1 (mod 2L). A mode is
// accessible from grid position (si, sj) when neither axis puts the source on
// a node (002B). Returned sorted and deduplicated: these are the DISTINCT
// accessible eigenvalues, whose count is dim V when K is diagonalizable.
// --------------------------------------------------------------------------
inline std::vector<long long> accessible_eigenvalues(
        std::size_t l, std::size_t si, std::size_t sj, long long mu,
        long long p) {
    std::vector<long long> vals;
    std::size_t const q = 2u * l;
    long long const z = wlxr::root_of_unity(p, q);
    if (z == 0) return vals;
    for (std::size_t m = 1; m < l; ++m) {
        if ((m * si) % l == 0u) continue;
        for (std::size_t n = 1; n < l; ++n) {
            if ((n * sj) % l == 0u) continue;
            long long v = wlxr::subm(0, 4 % p, p);
            for (std::size_t const e : {m, q - m, n, q - n}) {
                v = wlxr::addm(v, wlxr::powm(z, static_cast<long long>(e % q), p), p);
            }
            vals.push_back(wlxr::mulm(mu, v, p));
        }
    }
    std::sort(vals.begin(), vals.end());
    vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
    return vals;
}

// #{ distinct q(lambda) : lambda in lam } -- the right-hand side of Law A.
inline std::size_t distinct_poly_values(std::vector<long long> const& lam,
                                        std::vector<long long> const& c,
                                        long long p) {
    std::vector<long long> out;
    out.reserve(lam.size());
    for (long long const x : lam) {
        long long acc = 0;
        for (std::size_t s = c.size(); s-- > 0u;) {
            acc = wlxr::addm(wlxr::mulm(acc, x, p), ((c[s] % p) + p) % p, p);
        }
        out.push_back(acc);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out.size();
}

// How many unordered pairs of distinct accessible eigenvalues share the sum
// `target`. With q(x) = x^2 + c x the collisions are exactly the pairs with
// lambda_i + lambda_j = -c, so this is the predicted drop in dim V -- and the
// reason a shifted square need not cost only one dimension.
inline std::size_t pairs_with_sum(std::vector<long long> const& lam,
                                  long long target, long long p) {
    std::size_t count = 0;
    for (std::size_t i = 0; i < lam.size(); ++i) {
        for (std::size_t j = i + 1u; j < lam.size(); ++j) {
            if (wlxr::addm(lam[i], lam[j], p) == target) ++count;
        }
    }
    return count;
}

// --------------------------------------------------------------------------
// The accessible spectrum EXACTLY, over Z, by the 002C2 cyclotomic reduction.
//
// Sorting F_p residues is not a canonical order on the eigenvalues: it names a
// different element on every prime, so a pair selected that way is not the
// same pair twice. Everything that has to NAME an eigenvalue is therefore done
// here, in Z[x]/Phi_Q, and only then evaluated in F_p.
// --------------------------------------------------------------------------
struct ExactSpectrum {
    std::vector<wlcy::Poly> distinct;   // one reduced polynomial per class
    std::vector<std::pair<std::size_t, std::size_t>> rep;  // a mode in each
    std::size_t modes = 0;
    bool ok = false;
};

inline wlcy::Poly poly_add(wlcy::Poly const& a, wlcy::Poly const& b) {
    wlcy::Poly r;
    std::size_t const n = a.size() > b.size() ? a.size() : b.size();
    r.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        long long v = 0;
        if (i < a.size()) v += a[i];
        if (i < b.size()) v += b[i];
        r.push_back(v);
    }
    return wlcy::trim(r);
}

// The distinct accessible eigenvalue classes of a square grid, in a canonical
// order that does not depend on any prime.
inline ExactSpectrum exact_spectrum(std::size_t l, std::size_t si,
                                    std::size_t sj) {
    ExactSpectrum r;
    std::size_t const q = 2u * l;
    wlcy::Poly const phi = wlcy::cyclotomic(q);
    std::vector<std::pair<wlcy::Poly, std::pair<std::size_t, std::size_t>>> seen;
    for (std::size_t m = 1; m < l; ++m) {
        if ((m * si) % l == 0u) continue;
        for (std::size_t n = 1; n < l; ++n) {
            if ((n * sj) % l == 0u) continue;
            ++r.modes;
            wlcy::Poly const e = wlcy::rem_monic(
                wlcy::eigen_poly(q, {{m, q}, {n, q}}), phi);
            bool found = false;
            for (auto const& s : seen) {
                if (s.first == e) { found = true; break; }
            }
            if (!found) seen.push_back({e, {m, n}});
        }
    }
    std::sort(seen.begin(), seen.end(),
              [](auto const& a, auto const& b) { return a.first < b.first; });
    for (auto const& s : seen) {
        r.distinct.push_back(s.first);
        r.rep.push_back(s.second);
    }
    r.ok = !r.distinct.empty();
    return r;
}

// How many unordered pairs of distinct classes sum to `target`, decided in Z.
// With q(x) = x^2 + c x the collisions are exactly the pairs summing to -c, so
// this is the exact drop in dim V that Law A predicts.
inline std::size_t exact_pairs_with_sum(ExactSpectrum const& sp,
                                        wlcy::Poly const& target,
                                        std::size_t q) {
    wlcy::Poly const phi = wlcy::cyclotomic(q);
    std::size_t count = 0;
    for (std::size_t i = 0; i < sp.distinct.size(); ++i) {
        for (std::size_t j = i + 1u; j < sp.distinct.size(); ++j) {
            if (wlcy::rem_monic(poly_add(sp.distinct[i], sp.distinct[j]), phi)
                == target) {
                ++count;
            }
        }
    }
    return count;
}

// The pair sum attained by the MOST pairs, and how many. The sine spectrum is
// additively degenerate, so this is far from 1: it is the largest number of
// dimensions a single shifted square can cost.
inline std::size_t heaviest_pair_sum(ExactSpectrum const& sp, std::size_t q,
                                     std::pair<std::size_t, std::size_t>& a,
                                     std::pair<std::size_t, std::size_t>& b) {
    wlcy::Poly const phi = wlcy::cyclotomic(q);
    std::size_t best = 0;
    for (std::size_t i = 0; i < sp.distinct.size(); ++i) {
        for (std::size_t j = i + 1u; j < sp.distinct.size(); ++j) {
            wlcy::Poly const t = wlcy::rem_monic(
                poly_add(sp.distinct[i], sp.distinct[j]), phi);
            std::size_t const c = exact_pairs_with_sum(sp, t, q);
            if (c > best) { best = c; a = sp.rep[i]; b = sp.rep[j]; }
        }
    }
    return best;
}

// lambda_{m,n} in F_p for a NAMED mode, so a class chosen in Z can be used in
// the modular computation.
inline long long mode_value_fp(std::size_t l, std::size_t m, std::size_t n,
                               long long mu, long long p) {
    std::size_t const q = 2u * l;
    long long const z = wlxr::root_of_unity(p, q);
    if (z == 0) return 0;
    long long v = wlxr::subm(0, 4 % p, p);
    for (std::size_t const e : {m, q - m, n, q - n}) {
        v = wlxr::addm(v, wlxr::powm(z, static_cast<long long>(e % q), p), p);
    }
    return wlxr::mulm(mu, v, p);
}

} // namespace wlpb
