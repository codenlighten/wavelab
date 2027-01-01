#pragma once
// WL-OP-002C2 -- exact spectral degeneracy by cyclotomic reduction.
//
// 002C merged modes by two integer identities (swap and complement) and
// measured that the rule is sound but incomplete: at coprime geometries a
// bit-exact comparison found degeneracies the rule could not prove. This
// header replaces both with an exact algebraic test.
//
// With zeta = exp(i*pi/L), a primitive 2L-th root of unity,
//
//     lambda_{m,n} / mu = zeta^m + zeta^-m + zeta^n + zeta^-n - 4,
//
// so every eigenvalue is an integer Laurent polynomial evaluated at zeta.
// Since the minimal polynomial of zeta over Q is the cyclotomic polynomial
// Phi_{2L}, two modes carry the same eigenvalue EXACTLY when
//
//     Phi_{2L}(x)  divides  P_1(x) - P_2(x)   in Z[x].
//
// Equivalently their remainders modulo Phi_{2L} agree. That is a decision
// procedure in integer arithmetic: no tolerance, no reliance on rounding
// agreeing, and -- unlike the bit-exact test used in 002C -- it is a proof
// rather than evidence.
//
// For axes of different length the exponents are carried into a common
// conductor Q = lcm(2L_x, 2L_y, ...); zeta_{2L}^m becomes zeta_Q^{m*Q/(2L)}.
// The degree of Phi_Q is phi(Q), which is what the method actually costs, so
// it is measured and reported rather than assumed small.
//
// Integer multiplications and multiply-subtracts are charged to wlcost so the
// setup cost of this method is comparable with the eigensolver and analytic
// paths on the same scale used since 001J.

#include "op_cost.hpp"
#include "tensor_closure.hpp"

#include <cstddef>
#include <vector>

namespace wlcy {

using Poly = std::vector<long long>;   // dense; index is the exponent

inline Poly& trim(Poly& a) {
    while (a.size() > 1u && a.back() == 0) a.pop_back();
    return a;
}

inline Poly mul(Poly const& a, Poly const& b) {
    Poly r(a.size() + b.size() - 1u, 0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i] == 0) continue;
        for (std::size_t j = 0; j < b.size(); ++j) {
            r[i + j] += a[i] * b[j];
            ++wlcost::g_macs;
        }
    }
    return trim(r);
}

inline Poly sub(Poly const& a, Poly const& b) {
    Poly r(a.size() > b.size() ? a.size() : b.size(), 0);
    for (std::size_t i = 0; i < r.size(); ++i)
        r[i] = (i < a.size() ? a[i] : 0) - (i < b.size() ? b[i] : 0);
    return trim(r);
}

inline bool is_zero(Poly const& a) { return a.size() == 1u && a[0] == 0; }

// Division by a MONIC divisor, so the quotient and remainder stay integral.
inline Poly rem_monic(Poly a, Poly const& d) {
    std::size_t const dd = d.size() - 1u;
    if (a.size() <= dd) return trim(a);
    for (std::size_t i = a.size(); i-- > dd;) {
        long long const c = a[i];
        if (c == 0) continue;
        for (std::size_t j = 0; j <= dd; ++j) {
            a[i - dd + j] -= c * d[j];
            ++wlcost::g_macs;
        }
    }
    a.resize(dd);
    return trim(a);
}

// Exact division, used only where the quotient is known to be integral.
inline Poly div_monic(Poly a, Poly const& d) {
    std::size_t const dd = d.size() - 1u;
    if (a.size() <= dd) return Poly{0};
    Poly q(a.size() - dd, 0);
    for (std::size_t i = a.size(); i-- > dd;) {
        long long const c = a[i];
        if (c == 0) continue;
        q[i - dd] = c;
        for (std::size_t j = 0; j <= dd; ++j) {
            a[i - dd + j] -= c * d[j];
            ++wlcost::g_macs;
        }
    }
    return trim(q);
}

// Phi_n(x), from x^n - 1 = prod_{d | n} Phi_d(x). Integer coefficients, monic.
inline Poly cyclotomic(std::size_t n) {
    // Phi_0 is not defined; n + 1 would also wrap for n == SIZE_MAX. Both are
    // guarded so the indexing below is provably in range -- newer GCC in CI
    // enforces -Werror=null-dereference here, as it did on 001L's eigensolver.
    if (n == 0u) return Poly{1};
    Poly num(n + 1u, 0);
    if (num.size() < 2u) return Poly{1};
    num[0] = -1;
    num[n] = 1;
    for (std::size_t d = 1; d < n; ++d)
        if (n % d == 0u) num = div_monic(num, cyclotomic(d));
    return num;
}

inline std::size_t gcd_sz(std::size_t a, std::size_t b) {
    while (b != 0u) { std::size_t const t = a % b; a = b; b = t; }
    return a;
}
inline std::size_t lcm_sz(std::size_t a, std::size_t b) {
    return a / gcd_sz(a, b) * b;
}

// x^e + x^-e - 2, with the exponent reduced into [0, Q).
inline void add_axis_term(Poly& p, std::size_t Q, std::size_t e) {
    p[e % Q] += 1;
    p[(Q - (e % Q)) % Q] += 1;
    p[0] -= 2;
}

// The eigenvalue polynomial of one tensor mode, in conductor Q.
// `axes` gives (mode index, 2L) per axis; mu is factored out, so this is
// lambda / mu and any positive common factor is irrelevant to equality.
inline Poly eigen_poly(std::size_t Q,
                       std::vector<std::pair<std::size_t, std::size_t>> const& axes) {
    Poly p(Q, 0);
    for (auto const& ax : axes)
        add_axis_term(p, Q, ax.first * (Q / ax.second));
    return trim(p);
}

// x^a - x^-a, the numerator of 2i*sin(a*pi/L) once the exponent is in Q.
inline Poly sine_factor(std::size_t Q, std::size_t e) {
    Poly p(Q, 0);
    p[e % Q] += 1;
    p[(Q - (e % Q)) % Q] -= 1;
    return trim(p);
}

// The observable gain of one mode, up to a POSITIVE constant shared by every
// mode of the same grid: the product of its four source/probe sine factors.
//
//   (c^T phi)(phi^T b) = N * sin(m sx pi/Lx) sin(n sy pi/Ly)
//                          * sin(m px pi/Lx) sin(n py pi/Ly)
//
// and sin(a pi/L) = (zeta^a - zeta^-a) / (2i), so the product carries
// (2i)^-4 = 1/16 > 0. Sign and vanishing are therefore decided entirely by
// the integer polynomial, which is what makes exact cancellation detectable.
inline Poly gain_poly(std::size_t Q, std::size_t Lx, std::size_t Ly,
                      std::size_t m, std::size_t n,
                      std::size_t sx, std::size_t sy,
                      std::size_t px, std::size_t py) {
    std::size_t const qx = Q / (2u * Lx), qy = Q / (2u * Ly);
    Poly r{1};
    r = mul(r, sine_factor(Q, m * sx * qx));
    r = mul(r, sine_factor(Q, n * sy * qy));
    r = mul(r, sine_factor(Q, m * px * qx));
    r = mul(r, sine_factor(Q, n * py * qy));
    return r;
}

// Same for three axes.
inline Poly gain_poly3(std::size_t Q, std::size_t L,
                       std::size_t m, std::size_t n, std::size_t k,
                       std::size_t sx, std::size_t sy, std::size_t sz,
                       std::size_t px, std::size_t py, std::size_t pz) {
    std::size_t const q = Q / (2u * L);
    Poly r{1};
    std::size_t const a[6] = {m * sx, n * sy, k * sz, m * px, n * py, k * pz};
    for (std::size_t i = 0; i < 6u; ++i) r = mul(r, sine_factor(Q, a[i] * q));
    return r;
}

// --------------------------------------------------------------------------
// Exact merging, and exact cancellation.
//
// Modes are grouped by their eigenvalue polynomial's remainder modulo Phi_Q,
// which is a proof of equality rather than evidence of it. When `cancel` is
// set, a whole class whose combined observable gain reduces to the zero
// polynomial is dropped: its modes contribute nothing to this source/probe
// pair even though individual members may have large gains, and no amount of
// floating-point inspection could establish that safely -- the 3x3 example in
// the test measures 1.1e-16 numerically, which is indistinguishable from
// rounding noise.
//
// The merged section takes its coefficient from the first member of the
// class. Within a class the members' floating-point coefficients can differ
// in the last bit even though the values are provably equal, so the choice is
// arbitrary to within one ulp; it is recorded here rather than hidden.
struct ExactMerge {
    wltc::Sections out;
    std::size_t classes = 0;        // distinct eigenvalues found
    std::size_t cancelled = 0;      // classes removed by exact cancellation
    std::size_t conductor = 0;      // Q
    std::size_t phi_degree = 0;     // deg Phi_Q, what the method costs
    unsigned long long macs = 0;    // integer arithmetic charged
};

inline ExactMerge merge_exact(wltc::Sections const& S,
                              std::size_t Lx, std::size_t Ly, std::size_t Lz,
                              std::size_t sx, std::size_t sy, std::size_t sz,
                              std::size_t px, std::size_t py, std::size_t pz,
                              bool cancel) {
    ExactMerge E;
    unsigned long long const t0 = wlcost::g_macs;
    bool const three = (Lz != 0u);
    std::size_t Q = lcm_sz(2u * Lx, 2u * Ly);
    if (three) Q = lcm_sz(Q, 2u * Lz);
    E.conductor = Q;
    Poly const phi = cyclotomic(Q);
    E.phi_degree = phi.size() - 1u;

    std::vector<Poly> key(S.sections);
    for (std::size_t i = 0; i < S.sections; ++i) {
        std::vector<std::pair<std::size_t, std::size_t>> axes;
        axes.push_back({S.mx[i], 2u * Lx});
        axes.push_back({S.ny[i], 2u * Ly});
        if (three) axes.push_back({S.nz[i], 2u * Lz});
        key[i] = rem_monic(eigen_poly(Q, axes), phi);
    }

    std::vector<bool> used(S.sections, false);
    for (std::size_t i = 0; i < S.sections; ++i) {
        if (used[i]) continue;
        std::vector<std::size_t> cls{i};
        used[i] = true;
        for (std::size_t j = i + 1u; j < S.sections; ++j)
            if (!used[j] && key[j] == key[i]) { used[j] = true; cls.push_back(j); }
        ++E.classes;

        double gain = 0.0;
        for (std::size_t k : cls) gain += S.win[k] * S.wout[k];

        if (cancel) {
            Poly tot{0};
            for (std::size_t k : cls) {
                Poly g = three
                    ? gain_poly3(Q, Lx, S.mx[k], S.ny[k], S.nz[k],
                                 sx, sy, sz, px, py, pz)
                    : gain_poly(Q, Lx, Ly, S.mx[k], S.ny[k], sx, sy, px, py);
                tot = sub(tot, sub(Poly{0}, g));   // tot += g
            }
            if (is_zero(rem_monic(tot, phi))) { ++E.cancelled; continue; }
        }

        E.out.coeff.push_back(S.coeff[cls[0]]);
        E.out.decay.push_back(S.decay[cls[0]]);
        E.out.win.push_back(1.0);
        E.out.wout.push_back(gain);
        E.out.mx.push_back(S.mx[cls[0]]);
        E.out.ny.push_back(S.ny[cls[0]]);
        E.out.nz.push_back(S.nz.empty() ? 0u : S.nz[cls[0]]);
    }
    E.out.sections = E.out.coeff.size();
    E.out.modes_before_merge = S.sections;
    E.macs = wlcost::g_macs - t0;
    E.out.setup_macs = E.macs;
    return E;
}

} // namespace wlcy
