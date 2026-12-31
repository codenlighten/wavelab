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

} // namespace wlxr
