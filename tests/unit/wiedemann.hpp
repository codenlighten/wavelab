// WL-OP-002E4B -- Berlekamp-Massey discovery of the input-dependent minimal
// polynomial, as an alternative to the dense Krylov elimination of 002E2/E4.
//
// For a projection u, the scalar sequence
//
//     s_j = u^T A^j b
//
// is linearly recurrent, and its minimal recurrence L_u divides p_b: if
// p_b(A)b = 0 then the sequence obeys that recurrence, so the shortest one
// divides it. The lcm over several projections is still a divisor of p_b, and
// a divisor that annihilates b IS p_b. That last check (annihilator_residual)
// is what makes the result exact over F_p rather than probabilistic: a bad
// projection costs another pass, never a wrong degree.
//
// Cost, per prime, against the dense route:
//
//     dense elimination   O(r^2 * dim) work and O(r * dim) memory
//     Berlekamp-Massey    O(r) matvecs + O(r^2) scalar work, O(dim) memory
//
// Limitations, the same family as the rest of this work:
//   - everything is over F_p; an unlucky prime can understate a degree. The
//     certificate over Z is still 002E4's CRT reconstruction plus exact
//     integer Horner, which this header does not replace.
//   - single input only: p_b belongs to one b.
//   - the projections come from a deterministic xorshift, so a run is
//     reproducible; that makes it repeatable, not adversarially safe.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "exact_reach.hpp"
#include "pencil_factor.hpp"

namespace wlwd {

using Poly = wlpf::Poly;   // ascending powers

inline Poly poly_lcm(Poly const& a, Poly const& b, long long p) {
    Poly const g = wlpf::poly_gcd(a, b, p);
    if (g.size() == 1u && g[0] == 0) return a;
    return wlpf::poly_divmod(wlpf::poly_mul(a, b, p), g, p).first;
}

// xorshift64*, so the projections are reproducible without <random>.
struct Rng {
    std::uint64_t s;
    explicit Rng(std::uint64_t seed)
        : s(seed != 0u ? seed : 0x2545F4914F6CDD1Dull) {}
    std::uint64_t next() {
        s ^= s >> 12;
        s ^= s << 25;
        s ^= s >> 27;
        return s * 0x2545F4914F6CDD1Dull;
    }
};

// Berlekamp-Massey, fed one term at a time. The algorithm is already online,
// so early termination costs nothing extra: after n terms, the current degree
// is the shortest recurrence consistent with everything seen.
class BM {
public:
    explicit BM(long long prime) : p_(prime) {
        c_.push_back(1 % prime);
        b_.push_back(1 % prime);
    }

    void update(long long value) {
        std::size_t const n = s_.size();
        s_.push_back(((value % p_) + p_) % p_);
        long long d = s_[n];
        for (std::size_t i = 1; i <= ll_; ++i)
            if (i < c_.size() && c_[i])
                d = wlxr::addm(d, wlxr::mulm(c_[i], s_[n - i], p_), p_);
        if (d == 0) {
            ++m_;
            ++stable_;
            return;
        }
        long long const coef = wlxr::mulm(d, wlxr::invm(bconst_, p_), p_);
        Poly shifted;
        shifted.reserve(m_ + b_.size());
        for (std::size_t i = 0; i < m_; ++i) shifted.push_back(0);
        for (std::size_t i = 0; i < b_.size(); ++i)
            shifted.push_back(wlxr::mulm(coef, b_[i], p_));

        Poly grown;
        grown.reserve(shifted.size() > c_.size() ? shifted.size() : c_.size());
        for (std::size_t i = 0; i < c_.size(); ++i) grown.push_back(c_[i]);
        while (grown.size() < shifted.size()) grown.push_back(0);

        Poly next;
        next.reserve(grown.size());
        for (std::size_t i = 0; i < grown.size(); ++i)
            next.push_back(i < shifted.size()
                               ? wlxr::subm(grown[i], shifted[i], p_)
                               : grown[i]);

        if (2u * ll_ <= n) {
            b_.swap(grown);          // the previous c, grown to length
            c_.swap(next);
            ll_ = n + 1u - ll_;
            bconst_ = d;
            m_ = 1;
            stable_ = 0;
        } else {
            c_.swap(next);
            ++m_;
            ++stable_;
        }
    }

    // Enough terms to trust the current degree.
    bool settled(std::size_t slack = 8u) const {
        return ll_ > 0u && s_.size() >= 2u * ll_ + slack && stable_ >= slack;
    }

    // The minimal polynomial: the reciprocal of the connection polynomial,
    // monic, in ascending powers.
    Poly poly() const {
        Poly rev;
        rev.reserve(ll_ + 1u);
        for (std::size_t i = 0; i <= ll_; ++i) {
            std::size_t const k = ll_ - i;
            rev.push_back(k < c_.size() ? c_[k] : 0);
        }
        return wlpf::poly_trim(rev, p_);
    }

    std::size_t degree() const { return ll_; }

private:
    long long p_;
    std::vector<long long> s_;
    Poly c_, b_;
    std::size_t ll_ = 0, m_ = 1, stable_ = 0;
    long long bconst_ = 1;
};

inline Poly berlekamp_massey(std::vector<long long> const& s, long long p) {
    BM bm(p);
    for (std::size_t i = 0; i < s.size(); ++i) bm.update(s[i]);
    return bm.poly();
}

struct Discovery {
    std::size_t degree = 0;
    std::vector<long long> coeffs;   // a_0 .. a_{r-1} of the monic p_b
    std::size_t projections = 0;
    std::size_t steps = 0;           // matrix-vector products performed
    std::size_t mulmod = 0;
    bool ok = false;
};

// The same object krylov_dependence returns, found without a dense basis.
inline Discovery wiedemann_dependence(wlxr::Model const& m, std::size_t src,
                                      std::size_t projections = 1u,
                                      std::size_t max_rounds = 5u) {
    Discovery out;
    if (!m.ok || src >= 2u * m.n) return out;
    std::size_t const dim = 2u * m.n;
    std::size_t const mul0 = wlxr::g_mulmod;

    for (std::size_t round = 0; round < max_rounds; ++round) {
        std::size_t const nproj = projections << round;
        Rng rng(0x9E3779B97F4A7C15ull
                ^ static_cast<std::uint64_t>(m.p)
                ^ (static_cast<std::uint64_t>(nproj) << 40));
        std::vector<std::vector<long long>> us(
                nproj, std::vector<long long>(dim, 0));
        for (std::size_t t = 0; t < nproj; ++t)
            for (std::size_t i = 0; i < dim; ++i)
                us[t][i] = static_cast<long long>(
                        rng.next() % static_cast<std::uint64_t>(m.p));
        std::vector<BM> bms(nproj, BM(m.p));

        std::vector<long long> v(dim, 0);
        v[src] = 1 % m.p;
        for (std::size_t step = 0; step < 2u * dim; ++step) {
            for (std::size_t t = 0; t < nproj; ++t) {
                long long acc = 0;
                for (std::size_t i = 0; i < dim; ++i)
                    if (v[i])
                        acc = wlxr::addm(
                                acc, wlxr::mulm(us[t][i], v[i], m.p), m.p);
                bms[t].update(acc);
            }
            bool all_settled = true;
            for (std::size_t t = 0; t < nproj; ++t)
                if (!bms[t].settled()) {
                    all_settled = false;
                    break;
                }
            if (all_settled) {
                Poly cand;
                cand.push_back(1 % m.p);
                for (std::size_t t = 0; t < nproj; ++t)
                    cand = poly_lcm(cand, bms[t].poly(), m.p);
                std::size_t const r = wlpf::poly_degree(cand);
                if (r > 0u) {
                    std::vector<long long> coeffs;
                    coeffs.reserve(r);
                    for (std::size_t j = 0; j < r; ++j)
                        coeffs.push_back(cand[j]);
                    auto const resid =
                            wlxr::annihilator_residual(m, src, coeffs);
                    bool zero = true;
                    for (std::size_t i = 0; i < resid.size(); ++i)
                        if (resid[i]) {
                            zero = false;
                            break;
                        }
                    if (zero) {
                        out.degree = r;
                        out.coeffs.swap(coeffs);
                        out.projections = nproj;
                        out.steps = step + 1u;
                        out.mulmod = wlxr::g_mulmod - mul0;
                        out.ok = true;
                        return out;
                    }
                }
            }
            if (step + 1u < 2u * dim) v = wlxr::apply_stacked(m, v);
        }
    }
    out.mulmod = wlxr::g_mulmod - mul0;
    return out;
}

}  // namespace wlwd
