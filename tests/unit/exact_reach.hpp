#pragma once
//
// WL-OP-002E2 -- exact reachable dimension of the locally damped stencil.
//
// 002E's P7 asked whether one damped cell drives the reachable dimension to
// its maximum while the interaction stays rank one. It could not be settled,
// and the reason was the instrument: wlop::krylov_dim is a floating-point
// Arnoldi with a relative tolerance, and at 242 dimensions it returned 228
// for the damped operator AND 228 for the undamped one, where the exact
// integer accessibility law of 002B says the undamped answer is 144. A probe
// that misses a known answer by 84 cannot carry an unknown one.
//
// The fix is not a better tolerance. Over a FIELD, Krylov termination is an
// exact predicate: the space closes at the first k with A^k b in the span of
// its predecessors, and "in the span" is decided by Gaussian elimination with
// no threshold anywhere. So this header computes the reachable dimension of
// the SAME stencil over F_p instead of over the doubles.
//
// What that costs, and it is the one thing to keep straight:
//
//   * F_p arithmetic needs RATIONAL operator entries, so this header builds
//     the stencil from its closed form rather than probing the stepper, which
//     is the opposite of the practice everywhere else in these tests. The
//     model is exactly the intended one: with h = 1, c = 1 and
//     dt = 0.4 * cfl_dt_max = 0.4 / sqrt(2),
//
//         mu = (c dt / h)^2 = 0.16 / 2 = 2/25
//
//     exactly, and K = mu * L for the 5-point Dirichlet Laplacian L. The
//     damping enters as d_i = alpha_i * dt, taken here as a rational directly.
//
//   * A theorem about the intended model does not certify the realized
//     floating-point operator -- 002E's P2 is the standing example, where an
//     exact identity held only to half an ulp. So X8 measures the gap between
//     this rational K and the one extract_spatial probes out of the actual
//     stepper, and the exact results below are claims about an operator
//     within that measured distance of the realized one, not about the
//     realized one itself.
//
//   * rank over F_p <= rank over Q always, with equality unless p divides a
//     relevant minor. So an exact dimension computed here is a LOWER bound on
//     the rational one, which is the useful direction for "the space is full":
//     a modular computation reaching 2n proves the rational space is 2n. The
//     undamped case has a known closed form, so agreement there tests the
//     method rather than assuming it, and every figure is computed over
//     several primes.
//
// Nothing here uses a tolerance, a norm or a threshold.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace wlxr {

// --------------------------------------------------------------------------
// Modular arithmetic. Every prime used is below 2^31, so a product of two
// residues fits in a signed 64-bit integer and no wider type is needed.
// --------------------------------------------------------------------------
inline std::size_t g_mulmod = 0;   // cost counter: modular multiplications

inline long long addm(long long a, long long b, long long p) {
    long long const s = a + b;
    return s >= p ? s - p : s;
}

inline long long subm(long long a, long long b, long long p) {
    long long const s = a - b;
    return s < 0 ? s + p : s;
}

inline long long mulm(long long a, long long b, long long p) {
    ++g_mulmod;
    return (a * b) % p;
}

inline long long powm(long long a, long long e, long long p) {
    long long r = 1 % p;
    long long base = a % p;
    while (e > 0) {
        if ((e & 1) != 0) r = mulm(r, base, p);
        base = mulm(base, base, p);
        e >>= 1;
    }
    return r;
}

// p prime, a not divisible by p.
inline long long invm(long long a, long long p) { return powm(a, p - 2, p); }

// --------------------------------------------------------------------------
// The exact model.
//
// Interior cells of an nx x ny pinned grid, indexed exactly as
// wltc::interior_index: cell (i,j) with 1 <= i <= nx-2, 1 <= j <= ny-2 sits at
// (i-1)*(ny-2) + (j-1). The stepper pins every edge cell each step, so the
// interior is closed and edge neighbours contribute nothing.
// --------------------------------------------------------------------------
struct Model {
    std::size_t nx = 0, ny = 0;   // ambient grid
    std::size_t inx = 0, iny = 0; // interior extent
    std::size_t n = 0;            // interior cells
    long long p = 0;              // the prime
    long long mu = 0;             // mu mod p
    std::vector<long long> d;     // per-cell damping d_i = alpha_i dt, mod p
    bool ok = false;
};

inline std::size_t idx_of(Model const& m, std::size_t i, std::size_t j) {
    return (i - 1u) * m.iny + (j - 1u);
}

// mu = mu_num/mu_den and d_i = d_num[i]/d_den, all reduced mod p.
inline Model make_model(std::size_t nx, std::size_t ny, long long p,
                        long long mu_num, long long mu_den,
                        std::vector<long long> const& d_num,
                        long long d_den) {
    Model m;
    if (nx < 3u || ny < 3u || p <= 2 || mu_den % p == 0 || d_den % p == 0) {
        return m;
    }
    m.nx = nx;
    m.ny = ny;
    m.inx = nx - 2u;
    m.iny = ny - 2u;
    m.n = m.inx * m.iny;
    if (d_num.size() != m.n) return m;
    m.p = p;
    m.mu = mulm(((mu_num % p) + p) % p, invm(((mu_den % p) + p) % p, p), p);
    long long const inv_dd = invm(((d_den % p) + p) % p, p);
    m.d.assign(m.n, 0);
    for (std::size_t i = 0; i < m.n; ++i) {
        m.d[i] = mulm(((d_num[i] % p) + p) % p, inv_dd, p);
    }
    m.ok = true;
    return m;
}

// K u = mu * L u, L the 5-point Dirichlet Laplacian on the interior.
inline std::vector<long long> apply_K(Model const& m,
                                      std::vector<long long> const& u) {
    std::vector<long long> out(m.n, 0);
    for (std::size_t i = 1; i <= m.inx; ++i) {
        for (std::size_t j = 1; j <= m.iny; ++j) {
            std::size_t const c = idx_of(m, i, j);
            long long acc = subm(0, mulm(4 % m.p, u[c], m.p), m.p);
            if (i > 1u) acc = addm(acc, u[idx_of(m, i - 1u, j)], m.p);
            if (i < m.inx) acc = addm(acc, u[idx_of(m, i + 1u, j)], m.p);
            if (j > 1u) acc = addm(acc, u[idx_of(m, i, j - 1u)], m.p);
            if (j < m.iny) acc = addm(acc, u[idx_of(m, i, j + 1u)], m.p);
            out[c] = mulm(m.mu, acc, m.p);
        }
    }
    return out;
}

// D u, the diagonal damping action.
inline std::vector<long long> apply_D(Model const& m,
                                      std::vector<long long> const& u) {
    std::vector<long long> out(m.n, 0);
    for (std::size_t i = 0; i < m.n; ++i) out[i] = mulm(m.d[i], u[i], m.p);
    return out;
}

// The stacked step, x = [u_cur ; u_prev] of length 2n:
//
//     u_next = (2I + K - D) u_cur - (I - D) u_prev
//
// which is exactly the A of 002E written out, never formed as a matrix.
inline std::vector<long long> apply_stacked(Model const& m,
                                            std::vector<long long> const& x) {
    std::size_t const n = m.n;
    std::vector<long long> cur(x.begin(),
                               x.begin() + static_cast<std::ptrdiff_t>(n));
    auto const ku = apply_K(m, cur);
    std::vector<long long> out(2u * n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        long long const two_d = subm(2 % m.p, m.d[i], m.p);
        long long v = addm(mulm(two_d, cur[i], m.p), ku[i], m.p);
        long long const one_d = subm(1 % m.p, m.d[i], m.p);
        v = subm(v, mulm(one_d, x[n + i], m.p), m.p);
        out[i] = v;
        out[n + i] = cur[i];
    }
    return out;
}

// --------------------------------------------------------------------------
// Exact span tracking: rows in REDUCED row echelon form with recorded pivot
// columns. insert() returns true when the vector was independent of
// everything seen so far. There is no tolerance: a residual is either the
// zero vector or it is not.
//
// The rows are kept fully reduced -- every row zero at every other row's
// pivot column -- which is what makes the single elimination pass in insert()
// sound. With rows merely normalized, a row could carry a nonzero entry at an
// earlier row's pivot column and reducing in order would reintroduce it.
// --------------------------------------------------------------------------
struct Echelon {
    std::vector<std::vector<long long>> rows;
    std::vector<std::size_t> pivots;
    long long p = 0;

    explicit Echelon(long long prime) : p(prime) {}

    bool insert(std::vector<long long> v) {
        for (std::size_t r = 0; r < rows.size(); ++r) {
            std::size_t const pc = pivots[r];
            if (v[pc] == 0) continue;
            long long const f = v[pc];
            for (std::size_t c = 0; c < v.size(); ++c) {
                if (rows[r][c] != 0) {
                    v[c] = subm(v[c], mulm(f, rows[r][c], p), p);
                }
            }
        }
        std::size_t pc = v.size();
        for (std::size_t c = 0; c < v.size(); ++c) {
            if (v[c] != 0) { pc = c; break; }
        }
        if (pc == v.size()) return false;
        long long const inv = invm(v[pc], p);
        for (std::size_t c = 0; c < v.size(); ++c) {
            if (v[c] != 0) v[c] = mulm(v[c], inv, p);
        }
        // Restore reduced form: clear column pc from every existing row.
        for (std::size_t r = 0; r < rows.size(); ++r) {
            long long const f = rows[r][pc];
            if (f == 0) continue;
            for (std::size_t c = 0; c < v.size(); ++c) {
                if (v[c] != 0) {
                    rows[r][c] = subm(rows[r][c], mulm(f, v[c], p), p);
                }
            }
        }
        rows.push_back(std::move(v));
        pivots.push_back(pc);
        return true;
    }

    std::size_t rank() const { return rows.size(); }

    // The rows in reduced row echelon form, ordered by pivot column. Two
    // subspaces of the same ambient space are EQUAL iff their canonical
    // forms are identical, so this is what distinguishes "same dimension"
    // from "same space".
    std::vector<std::vector<long long>> canonical() const {
        std::vector<std::size_t> order(rows.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(),
                  [this](std::size_t a, std::size_t b) {
                      return pivots[a] < pivots[b];
                  });
        std::vector<std::vector<long long>> out;
        out.reserve(rows.size());
        for (auto const i : order) out.push_back(rows[i]);
        return out;
    }
};

struct ExactDim {
    std::size_t dim = 0;
    std::size_t steps = 0;    // operator applications
    std::size_t mulmod = 0;   // modular multiplications
};

// dim R(A, b) over F_p. Exact: the Krylov space is A-invariant the moment a
// new iterate falls in the span of its predecessors, so the first dependent
// vector terminates the computation with no residual to judge.
inline ExactDim krylov_dim_exact(Model const& m,
                                 std::vector<long long> const& b) {
    ExactDim r;
    if (!m.ok || b.size() != 2u * m.n) return r;
    std::size_t const before = g_mulmod;
    Echelon ech(m.p);
    std::vector<long long> v = b;
    while (ech.insert(v)) {
        ++r.steps;
        v = apply_stacked(m, v);
        if (r.steps > 2u * m.n) break;   // cannot happen; guard anyway
    }
    r.dim = ech.rank();
    r.mulmod = g_mulmod - before;
    return r;
}

// dim K(K, v), the SPATIAL Krylov space of one vector under K alone.
inline ExactDim krylov_K_dim(Model const& m,
                             std::vector<long long> const& v0) {
    ExactDim r;
    if (!m.ok || v0.size() != m.n) return r;
    std::size_t const before = g_mulmod;
    Echelon ech(m.p);
    std::vector<long long> v = v0;
    while (ech.insert(v)) {
        ++r.steps;
        v = apply_K(m, v);
        if (r.steps > m.n) break;
    }
    r.dim = ech.rank();
    r.mulmod = g_mulmod - before;
    return r;
}

// dim of the SUM of the spatial Krylov spaces of several vectors,
// sum_i K(K, v_i). That sum is exactly the smallest K-invariant subspace
// containing every v_i, so it is computed as a closure under K from all
// seeds at once -- not by running each Krylov sequence to its own
// termination, which would stop early on a seed that already lies in the
// span accumulated so far while still having directions to contribute.
inline ExactDim span_sum_dim(Model const& m,
                             std::vector<std::vector<long long>> const& vs) {
    ExactDim r;
    if (!m.ok) return r;
    std::size_t const before = g_mulmod;
    Echelon ech(m.p);
    std::vector<std::vector<long long>> queue;
    for (auto const& v0 : vs) {
        if (v0.size() != m.n) return ExactDim{};
        if (ech.insert(v0)) queue.push_back(v0);
    }
    for (std::size_t q = 0; q < queue.size(); ++q) {
        auto const kv = apply_K(m, queue[q]);
        ++r.steps;
        if (ech.insert(kv)) queue.push_back(kv);
    }
    r.dim = ech.rank();
    r.mulmod = g_mulmod - before;
    return r;
}

// dim span{ w(K, D) b : w a word } over F_p -- the joint operator closure of
// 001N, whose bound is dim R(A, B) <= 2 dim V. Computed as the closure of a
// spanning set under both generators.
inline ExactDim joint_closure_dim(Model const& m,
                                  std::vector<long long> const& b) {
    ExactDim r;
    if (!m.ok || b.size() != m.n) return r;
    std::size_t const before = g_mulmod;
    Echelon ech(m.p);
    std::vector<std::vector<long long>> queue;
    if (ech.insert(b)) queue.push_back(b);
    for (std::size_t q = 0; q < queue.size(); ++q) {
        std::vector<long long> const cur = queue[q];
        auto const kv = apply_K(m, cur);
        ++r.steps;
        if (ech.insert(kv)) queue.push_back(kv);
        auto const dv = apply_D(m, cur);
        ++r.steps;
        if (ech.insert(dv)) queue.push_back(dv);
    }
    r.dim = ech.rank();
    r.mulmod = g_mulmod - before;
    return r;
}

// --------------------------------------------------------------------------
// The closed-form undamped answer, for checking the method against something
// known. 002B's accessibility law on a separable grid: a tensor mode (m,n) is
// reachable from a source at grid position (si,sj) exactly when neither axis
// puts the source on a node, and the stacked dimension is twice the count.
// --------------------------------------------------------------------------
inline std::size_t accessible_modes(std::size_t nx, std::size_t ny,
                                    std::size_t si, std::size_t sj) {
    std::size_t const lx = nx - 1u, ly = ny - 1u;
    std::size_t count = 0;
    for (std::size_t mm = 1; mm < lx; ++mm) {
        if ((mm * si) % lx == 0u) continue;
        for (std::size_t nn = 1; nn < ly; ++nn) {
            if ((nn * sj) % ly == 0u) continue;
            ++count;
        }
    }
    return count;
}


// --------------------------------------------------------------------------
// WL-OP-002E3 -- the spectral interaction bound.
//
// For a diagonalizable spatial operator the smallest K-invariant subspace
// containing the columns of J is the sum of the spectral projections, so
//
//     dim K(K, J) = sum_lambda rank(P_lambda J),
//
// which can be SHARPER than adding each column's own Krylov dimension because
// it charges overlapping spectral directions once. Computing it needs the
// eigenvectors, and the eigenvectors are sines, so the arithmetic is done in
// a prime for which the relevant root of unity EXISTS: p = 1 (mod Q) makes
// Phi_Q split in F_p and gives a genuine zeta of order Q there.
//
// phi_{m,n}(i,j) is proportional to S(m i) S(n j) with S(k) = zeta^k -
// zeta^-k; the omitted factor (2i)^-2 is shared by every entry of every
// matrix below and so cannot change any rank.
// --------------------------------------------------------------------------

// An element of order exactly Q in F_p, or 0 if p is not 1 mod Q.
inline long long root_of_unity(long long p, std::size_t Q) {
    if (Q == 0u || (p - 1) % static_cast<long long>(Q) != 0) return 0;
    long long const cofactor = (p - 1) / static_cast<long long>(Q);
    for (long long a = 2; a < 1000; ++a) {
        long long const z = powm(a, cofactor, p);
        if (z == 1) continue;
        // Order divides Q; reject anything whose order is a proper divisor.
        bool proper = false;
        for (std::size_t r = 2; r <= Q; ++r) {
            if (Q % r != 0u) continue;
            if (powm(z, static_cast<long long>(Q / r), p) == 1) {
                proper = true;
                break;
            }
        }
        if (!proper && powm(z, static_cast<long long>(Q), p) == 1) return z;
    }
    return 0;
}

// S(k) = zeta^k - zeta^-k.
inline long long sine_fp(long long zeta, std::size_t Q, std::size_t k,
                         long long p) {
    std::size_t const e = k % Q;
    long long const a = powm(zeta, static_cast<long long>(e), p);
    long long const b = powm(zeta, static_cast<long long>((Q - e) % Q), p);
    return subm(a, b, p);
}

struct SpectralBound {
    std::size_t dim = 0;          // sum_lambda rank(P_lambda J)
    std::size_t classes = 0;      // distinct eigenvalues considered
    std::size_t modes = 0;        // modes enumerated
    std::size_t mulmod = 0;       // cost of the rank work
    bool distinct_in_fp = false;  // the class values stay distinct mod p
    bool ok = false;
};

// sum_lambda rank(P_lambda J) for a SQUARE grid, J = [e_s, e_c...].
// `classes` must map each mode (m,n) to a class id; it is supplied by the
// caller so that class identification stays exact over Z and independent of
// p (the cyclotomic reduction of 002C2), while only the ranks use F_p.
inline SpectralBound spectral_bound(
        std::size_t L, long long p,
        std::vector<std::pair<std::size_t, std::size_t>> const& cells,
        std::vector<std::size_t> const& class_of,
        std::size_t class_count) {
    SpectralBound r;
    std::size_t const Q = 2u * L;
    long long const zeta = root_of_unity(p, Q);
    if (zeta == 0) return r;
    std::size_t const nmodes = (L - 1u) * (L - 1u);
    if (class_of.size() != nmodes) return r;

    // Group the modes by class.
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>>
            members(class_count);
    for (std::size_t m = 1; m < L; ++m)
        for (std::size_t n = 1; n < L; ++n) {
            std::size_t const id = class_of[(m - 1u) * (L - 1u) + (n - 1u)];
            if (id >= class_count) return r;
            members[id].push_back({m, n});
        }

    // The eigenvalues must stay distinct in F_p for the projections to be
    // well defined there. lambda/mu = z^m + z^-m + z^n + z^-n - 4.
    std::vector<long long> vals;
    vals.reserve(class_count);
    for (auto const& mem : members) {
        if (mem.empty()) return r;
        auto const& f = mem.front();
        long long v = subm(0, 4 % p, p);
        for (std::size_t const e : {f.first, Q - f.first, f.second,
                                    Q - f.second}) {
            v = addm(v, powm(zeta, static_cast<long long>(e % Q), p), p);
        }
        vals.push_back(v);
    }
    std::vector<long long> sorted = vals;
    std::sort(sorted.begin(), sorted.end());
    r.distinct_in_fp = std::adjacent_find(sorted.begin(), sorted.end())
                       == sorted.end();

    std::size_t const before = g_mulmod;
    std::size_t total = 0;
    for (auto const& mem : members) {
        // The g x (1+k) matrix of mode amplitudes at the source and at each
        // damped cell; its rank is rank(P_lambda J).
        Echelon ech(p);
        for (auto const& c : cells) {
            std::vector<long long> col;
            col.reserve(mem.size());
            for (auto const& mn : mem) {
                col.push_back(mulm(sine_fp(zeta, Q, mn.first * c.first, p),
                                   sine_fp(zeta, Q, mn.second * c.second, p),
                                   p));
            }
            ech.insert(col);
        }
        total += ech.rank();
    }
    r.dim = total;
    r.classes = class_count;
    r.modes = nmodes;
    r.mulmod = g_mulmod - before;
    r.ok = true;
    return r;
}


// --------------------------------------------------------------------------
// WL-OP-002E4 -- annihilating-polynomial verification, and the exact image of
// the REALIZED floating-point operator.
// --------------------------------------------------------------------------

// Horner evaluation of a monic p(x) = x^r + a_{r-1}x^{r-1} + ... + a_0 at the
// operator, applied to the unit source vector: returns p(A)b mod p. The
// certificate is that this is the zero vector.
inline std::vector<long long> annihilator_residual(
        Model const& m, std::size_t src,
        std::vector<long long> const& coeffs) {
    std::vector<long long> v(2u * m.n, 0);
    if (src >= 2u * m.n) return v;
    v[src] = 1 % m.p;
    for (std::size_t t = coeffs.size(); t-- > 0;) {
        v = apply_stacked(m, v);
        v[src] = addm(v[src], ((coeffs[t] % m.p) + m.p) % m.p, m.p);
    }
    return v;
}

// The dependence that terminates the Krylov recurrence: the monic relation
// A^r b + sum_j a_j A^j b = 0, with the coefficients returned. Over a field
// this is exact, and it is the object 002E4 reconstructs over Z by CRT.
struct Dependence {
    std::size_t degree = 0;
    std::vector<long long> coeffs;   // a_0 .. a_{r-1}
    bool ok = false;
};

inline Dependence krylov_dependence(Model const& m, std::size_t src) {
    Dependence r;
    if (!m.ok || src >= 2u * m.n) return r;
    std::size_t const dim = 2u * m.n;
    std::vector<std::vector<long long>> basis, expr;
    std::vector<std::size_t> pivots;
    std::vector<long long> v(dim, 0);
    v[src] = 1 % m.p;
    for (std::size_t t = 0; t <= dim; ++t) {
        std::vector<long long> w = v;
        std::vector<long long> c(t + 1u, 0);
        c[t] = 1 % m.p;
        for (std::size_t i = 0; i < basis.size(); ++i) {
            long long const f = w[pivots[i]];
            if (f == 0) continue;
            for (std::size_t k = 0; k < dim; ++k)
                if (basis[i][k] != 0)
                    w[k] = subm(w[k], mulm(f, basis[i][k], m.p), m.p);
            for (std::size_t k = 0; k < expr[i].size(); ++k)
                if (expr[i][k] != 0)
                    c[k] = subm(c[k], mulm(f, expr[i][k], m.p), m.p);
        }
        std::size_t pc = dim;
        for (std::size_t k = 0; k < dim; ++k)
            if (w[k] != 0) { pc = k; break; }
        if (pc == dim) {
            r.degree = t;
            r.coeffs.assign(c.begin(), c.begin()
                            + static_cast<std::ptrdiff_t>(t));
            r.ok = true;
            return r;
        }
        long long const inv = invm(w[pc], m.p);
        for (auto& x : w) if (x != 0) x = mulm(x, inv, m.p);
        for (auto& x : c) if (x != 0) x = mulm(x, inv, m.p);
        for (std::size_t i = 0; i < basis.size(); ++i) {
            long long const f = basis[i][pc];
            if (f == 0) continue;
            for (std::size_t k = 0; k < dim; ++k)
                if (w[k] != 0)
                    basis[i][k] = subm(basis[i][k], mulm(f, w[k], m.p), m.p);
            expr[i].resize(c.size(), 0);
            for (std::size_t k = 0; k < c.size(); ++k)
                if (c[k] != 0)
                    expr[i][k] = subm(expr[i][k], mulm(f, c[k], m.p), m.p);
        }
        basis.push_back(std::move(w));
        pivots.push_back(pc);
        expr.push_back(std::move(c));
        v = apply_stacked(m, v);
    }
    return r;
}

// The exact image in F_p of a double. Every finite double is m * 2^k with m a
// 53-bit integer, so this conversion is EXACT -- it introduces no rounding of
// its own, which is the whole point: it lets the realized floating-point
// operator be treated as the exact dyadic-rational object it actually is,
// rather than as an approximation to the intended one.
inline long long double_mod(double x, long long p) {
    if (x == 0.0) return 0;
    int e = 0;
    double const f = std::frexp(x, &e);
    double const scaled = std::ldexp(f, 53);        // exact: |scaled| < 2^53
    long long const mant = static_cast<long long>(scaled);
    int const k = e - 53;
    long long r = ((mant % p) + p) % p;
    if (k >= 0) {
        r = mulm(r, powm(2 % p, k, p), p);
    } else {
        r = mulm(r, powm(invm(2 % p, p), -static_cast<long long>(k), p), p);
    }
    return r;
}

// Exact reachable dimension of an operator given as dense rows already
// reduced mod p -- used for the realized operator, which is not a Model.
inline ExactDim krylov_dim_rows(std::vector<std::vector<long long>> const& A,
                                std::size_t src, long long p) {
    ExactDim r;
    std::size_t const dim = A.size();
    if (dim == 0u || src >= dim) return r;
    std::size_t const before = g_mulmod;
    Echelon ech(p);
    std::vector<long long> v(dim, 0);
    v[src] = 1 % p;
    while (ech.insert(v)) {
        ++r.steps;
        std::vector<long long> out(dim, 0);
        for (std::size_t i = 0; i < dim; ++i) {
            long long acc = 0;
            for (std::size_t j = 0; j < dim; ++j)
                if (A[i][j] != 0 && v[j] != 0)
                    acc = addm(acc, mulm(A[i][j], v[j], p), p);
            out[i] = acc;
        }
        v = out;
        if (r.steps > dim) break;
    }
    r.dim = ech.rank();
    r.mulmod = g_mulmod - before;
    return r;
}

// --------------------------------------------------------------------------
// WL-OP-002E5. The joint closure's growth BY WORD LENGTH, and the temporal
// Krylov's growth BY STEP. The bound dim R <= 2 dim V compares the end points
// of these two sequences; the deficit, when there is one, has to be visible
// somewhere in how they grow.
// --------------------------------------------------------------------------

// dims[L] = dim span{ w(K,D) b : |w| <= L }. Level L+1 is generated only from
// the vectors first admitted at level L, which is enough: any word of length
// L+1 is a generator applied to a word of length L, and a word of length L
// already in the span of shorter ones contributes nothing new under either
// generator that is not already reachable from those shorter words.
inline std::vector<std::size_t> joint_closure_profile(
        Model const& m, std::vector<long long> const& b,
        std::size_t max_len) {
    std::vector<std::size_t> dims;
    if (!m.ok || b.size() != m.n) return dims;
    Echelon ech(m.p);
    std::vector<std::vector<long long>> level;
    if (ech.insert(b)) level.push_back(b);
    dims.push_back(ech.rank());
    for (std::size_t L = 0; L < max_len && !level.empty(); ++L) {
        std::vector<std::vector<long long>> next;
        for (auto const& cur : level) {
            auto const kv = apply_K(m, cur);
            if (ech.insert(kv)) next.push_back(kv);
            auto const dv = apply_D(m, cur);
            if (ech.insert(dv)) next.push_back(dv);
        }
        dims.push_back(ech.rank());
        level.swap(next);
    }
    return dims;
}

// dims[t] = dim span{ b, Ab, ..., A^t b }. Terminates at the first dependent
// iterate, so the last entry is dim R.
inline std::vector<std::size_t> krylov_profile(
        Model const& m, std::vector<long long> const& b) {
    std::vector<std::size_t> dims;
    if (!m.ok || b.size() != 2u * m.n) return dims;
    Echelon ech(m.p);
    std::vector<long long> v = b;
    std::size_t guard = 0;
    while (ech.insert(v)) {
        dims.push_back(ech.rank());
        v = apply_stacked(m, v);
        if (++guard > 2u * m.n) break;
    }
    return dims;
}

} // namespace wlxr
