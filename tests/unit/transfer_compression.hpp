#pragma once
//
// WL-OP-001L: the three ways of spending a cached impulse response.
//
// WL-OP-001J measured that the cached impulse response (its J6) was the only
// method that beat the native stencil, and that its single limit was the
// quadratic cost of direct convolution: it wins only while T < 2*nnz(A) - 1.
// This header implements the two compressions that can lift that ceiling, so
// the unit test and the bench sweep price the identical code:
//
//   L1  direct convolution            T(T+1)/2 multiply-accumulates
//   L2  FFT convolution               two transforms of length N >= 2T
//   L3  order-r linear recurrence     2r per step, independent of T
//
// L3 is the one that can remove the ceiling rather than raise it, because its
// per-step cost does not depend on the horizon at all. Whether the recurrence
// it fits is numerically usable over a long horizon is a measurement, not an
// assumption, and the test reports it either way.
//
// Everything here charges its arithmetic into wlcost::g_macs at the point of
// execution. Transcendental calls (the twiddle factors' cos/sin) are NOT
// charged as multiply-accumulates; the results note where that matters.

#include "op_cost.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace wltf {

// --------------------------------------------------------------------------
// A complex FFT of our own, so its cost can be instrumented. Correctness is
// certified against PocketFFT in the test rather than taken on trust.
// --------------------------------------------------------------------------

struct Cpx {
    double re = 0.0;
    double im = 0.0;
};

inline std::size_t next_pow2(std::size_t n) {
    std::size_t p = 1;
    while (p < n) p <<= 1;
    return p;
}

// Iterative radix-2 Cooley-Tukey, decimation in time.
//
// Cost charged: four multiply-accumulates per butterfly that actually applies
// a twiddle factor (a complex multiply is four real products), plus the final
// scaling of the inverse transform. The butterfly's own sum and difference are
// additions, which 001J did not charge either.
inline void fft_inplace(std::vector<Cpx>& a, bool inverse) {
    std::size_t const n = a.size();
    if (n < 2) return;

    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1;
        for (; (j & bit) != 0u; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }

    double const two_pi = 6.283185307179586476925286766559;
    for (std::size_t len = 2; len <= n; len <<= 1) {
        double const ang = two_pi / static_cast<double>(len)
                         * (inverse ? 1.0 : -1.0);
        std::size_t const half = len >> 1;
        for (std::size_t i = 0; i < n; i += len) {
            for (std::size_t j = 0; j < half; ++j) {
                Cpx const u = a[i + j];
                Cpx const v = a[i + j + half];
                Cpx t = v;
                if (j != 0u) {
                    double const wr = std::cos(ang * static_cast<double>(j));
                    double const wi = std::sin(ang * static_cast<double>(j));
                    t.re = v.re * wr - v.im * wi;
                    t.im = v.re * wi + v.im * wr;
                    wlcost::g_macs += 4;
                }
                a[i + j] = Cpx{u.re + t.re, u.im + t.im};
                a[i + j + half] = Cpx{u.re - t.re, u.im - t.im};
            }
        }
    }

    if (inverse) {
        double const inv = 1.0 / static_cast<double>(n);
        for (auto& z : a) {
            z.re *= inv;
            z.im *= inv;
        }
        wlcost::g_macs += 2u * n;
    }
}

// --------------------------------------------------------------------------
// L1: direct convolution, carried over from 001J so the comparison is exact.
// --------------------------------------------------------------------------

struct Conv {
    std::vector<double> obs;
    unsigned long long exec_macs = 0;
};

inline Conv conv_direct(std::vector<double> const& h,
                        std::vector<double> const& u) {
    Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        double acc = 0.0;
        for (std::size_t j = 0; j <= t && j < h.size(); ++j)
            acc += h[t - j] * u[j];
        wlcost::g_macs += std::min(t + 1, h.size());
        r.obs[t] = acc;
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------------------
// L2: FFT convolution. The kernel's spectrum is part of the cache, so a query
// pays one forward transform, one pointwise product and one inverse.
// --------------------------------------------------------------------------

struct FftKernel {
    std::vector<Cpx> spectrum;
    std::size_t n = 0;
    unsigned long long setup_macs = 0;
};

inline FftKernel fft_kernel(std::vector<double> const& h, std::size_t horizon) {
    FftKernel k;
    unsigned long long const t0 = wlcost::g_macs;
    k.n = next_pow2(2u * horizon);
    k.spectrum.assign(k.n, Cpx{});
    for (std::size_t i = 0; i < h.size() && i < k.n; ++i)
        k.spectrum[i].re = h[i];
    fft_inplace(k.spectrum, false);
    k.setup_macs = wlcost::g_macs - t0;
    return k;
}

inline Conv conv_fft(FftKernel const& k, std::vector<double> const& u) {
    Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<Cpx> x(k.n, Cpx{});
    for (std::size_t i = 0; i < u.size() && i < k.n; ++i) x[i].re = u[i];
    fft_inplace(x, false);
    for (std::size_t i = 0; i < k.n; ++i) {
        double const pr = x[i].re * k.spectrum[i].re - x[i].im * k.spectrum[i].im;
        double const pi = x[i].re * k.spectrum[i].im + x[i].im * k.spectrum[i].re;
        x[i] = Cpx{pr, pi};
    }
    wlcost::g_macs += 4u * k.n;
    fft_inplace(x, true);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t i = 0; i < u.size(); ++i) r.obs[i] = x[i].re;
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------------------
// L3: the order-r linear recurrence the impulse response satisfies.
//
// If h_j = sum_{i=1..r} a_i h_{j-i} for every j >= r, then the transfer
// function is rational of degree r and the output obeys
//
//     y_t = sum_{i=1..r} a_i y_{t-i} + sum_{i=0..r-1} b_i u_{t-i},
//
// which costs 2r multiply-accumulates per step whatever the horizon. The
// coefficients are fitted to the MEASURED impulse response by least squares
// on its Hankel system; the fit's own residual is returned so the quality of
// the compression is reported rather than assumed.
// --------------------------------------------------------------------------

struct Recurrence {
    std::vector<double> a;        // denominator, length r
    std::vector<double> b;        // numerator, length r
    std::size_t order = 0;
    double fit_residual = 0.0;    // worst |A(z)H(z)| coefficient beyond r
    double cond_estimate = 0.0;   // max/min |R_ii| of the least-squares QR
    bool ok = false;
    unsigned long long setup_macs = 0;
};

// Least squares by modified Gram-Schmidt with one reorthogonalisation pass,
// priced. Columns are the shifted impulse response, so the system is a Hankel
// system and its conditioning is reported alongside the answer.
inline std::vector<double> lsq_mgs(std::vector<std::vector<double>> cols,
                                   std::vector<double> const& rhs,
                                   double& cond_estimate) {
    std::size_t const k = cols.size();
    std::vector<std::vector<double>> R(k, std::vector<double>(k, 0.0));
    std::vector<double> y(k, 0.0);
    double rmax = 0.0, rmin = 0.0;
    bool first = true;

    for (std::size_t j = 0; j < k; ++j) {
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t i = 0; i < j; ++i) {
                double const p = wlcost::dot_counted(cols[i], cols[j]);
                R[i][j] += p;
                wlcost::axpy_sub_counted(cols[j], p, cols[i]);
            }
        double const nv = wlcost::norm_counted(cols[j]);
        R[j][j] = nv;
        if (first) {
            rmax = rmin = std::abs(nv);
            first = false;
        } else {
            rmax = std::max(rmax, std::abs(nv));
            rmin = std::min(rmin, std::abs(nv));
        }
        if (nv <= 1e-300) return {};
        wlcost::scale_counted(cols[j], 1.0 / nv);
        y[j] = wlcost::dot_counted(cols[j], rhs);
    }
    cond_estimate = (rmin > 0.0) ? rmax / rmin : 0.0;

    std::vector<double> a(k, 0.0);
    for (std::size_t ii = k; ii-- > 0;) {
        double acc = y[ii];
        for (std::size_t j = ii + 1; j < k; ++j) acc -= R[ii][j] * a[j];
        wlcost::g_macs += k - ii - 1;
        a[ii] = acc / R[ii][ii];
    }
    return a;
}

inline Recurrence fit_recurrence(std::vector<double> const& h,
                                 std::size_t order) {
    Recurrence rec;
    rec.order = order;
    unsigned long long const t0 = wlcost::g_macs;
    if (order == 0 || h.size() < 2u * order + 2u) return rec;

    std::size_t const rows = h.size() - order;
    std::vector<std::vector<double>> cols(order, std::vector<double>(rows, 0.0));
    std::vector<double> rhs(rows, 0.0);
    for (std::size_t t = 0; t < rows; ++t) {
        rhs[t] = h[t + order];
        for (std::size_t i = 1; i <= order; ++i)
            cols[i - 1][t] = h[t + order - i];
    }

    rec.a = lsq_mgs(cols, rhs, rec.cond_estimate);
    if (rec.a.size() != order) {
        rec.setup_macs = wlcost::g_macs - t0;
        return rec;
    }

    // b = (A * h) truncated to its first r coefficients; the coefficients
    // beyond r are exactly what the recurrence promises to annihilate, so
    // their largest magnitude is the fit's residual.
    rec.b.assign(order, 0.0);
    for (std::size_t i = 0; i < h.size(); ++i) {
        double acc = h[i];
        std::size_t const m_hi = std::min(i, order);
        for (std::size_t m = 1; m <= m_hi; ++m) acc -= rec.a[m - 1] * h[i - m];
        wlcost::g_macs += m_hi;
        if (i < order) rec.b[i] = acc;
        else rec.fit_residual = std::max(rec.fit_residual, std::abs(acc));
    }
    rec.ok = true;
    rec.setup_macs = wlcost::g_macs - t0;
    return rec;
}

inline Conv run_recurrence(Recurrence const& rec,
                           std::vector<double> const& u) {
    Conv r;
    std::size_t const k = rec.order;
    unsigned long long const t0 = wlcost::g_macs;
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        double acc = 0.0;
        std::size_t const ya = std::min(t, k);
        for (std::size_t i = 1; i <= ya; ++i) acc += rec.a[i - 1] * r.obs[t - i];
        std::size_t const ub = std::min(t + 1, k);
        for (std::size_t i = 0; i < ub; ++i) acc += rec.b[i] * u[t - i];
        wlcost::g_macs += ya + ub;
        r.obs[t] = acc;
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------------------
// L3b: the same rational model in a parallel second-order realization.
//
// The companion form above recovers the denominator polynomial from the
// measured response. A degree-42 polynomial whose roots all sit on the unit
// circle has famously ill-conditioned coefficients, and the fit's own QR
// reports the damage. The alternative is to never form that polynomial: the
// spatial operator restricted to the observable region is symmetric, so its
// eigenvectors decouple the recursion into independent second-order sections,
// each of which keeps its pole pair exactly where the operator put it.
//
//     alpha_m^{t+1} = (2 + lambda_m) alpha_m^t - alpha_m^{t-1} + w_m u_t
//     y_t           = sum_m o_m alpha_m^{t+1}
//
// Three multiply-accumulates per retained mode per step, independent of the
// horizon, and no polynomial coefficients anywhere.
// --------------------------------------------------------------------------

struct Eigen {
    std::vector<double> values;
    std::vector<std::vector<double>> vectors;   // vectors[j] is the j-th one
    unsigned long long macs = 0;
};

// Cyclic Jacobi with vector accumulation, priced. S must be symmetric; the
// caller is expected to have checked that rather than assumed it.
inline Eigen jacobi_sym(std::vector<std::vector<double>> S, int sweeps = 80) {
    Eigen e;
    std::size_t const n = S.size();
    if (n == 0u) return e;
    unsigned long long const t0 = wlcost::g_macs;
    std::vector<std::vector<double>> V(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) V[i][i] = 1.0;

    for (int sw = 0; sw < sweeps; ++sw) {
        double off = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j) off += S[i][j] * S[i][j];
        if (off <= 1e-300) break;
        for (std::size_t p = 0; p < n; ++p)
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
                for (std::size_t k = 0; k < n; ++k) {
                    double const vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - sn * vkq;
                    V[k][q] = sn * vkp + c * vkq;
                }
                wlcost::g_macs += 6u * n;
            }
    }

    // Built by construction rather than by assign(): on the project's warning
    // settings a later GCC cannot prove the resized buffers are non-null and
    // reports -Werror=null-dereference inside libstdc++'s fill. Not a
    // reachable branch -- n is nonzero here.
    std::vector<double> vals(n, 0.0);
    std::vector<std::vector<double>> vecs(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) {
        vals[j] = S[j][j];
        for (std::size_t i = 0; i < n; ++i) vecs[j][i] = V[i][j];
    }
    e.values = std::move(vals);
    e.vectors = std::move(vecs);
    e.macs = wlcost::g_macs - t0;
    return e;
}

struct Modal {
    std::vector<double> coeff;   // 2 + lambda_m
    std::vector<double> win;     // w_m, the source amplitude
    std::vector<double> wout;    // o_m, the probe amplitude
    std::size_t modes = 0;
    unsigned long long setup_macs = 0;
};

// Keep a mode only when it has nonzero gain into the observable: |o_m w_m|
// above `gate` times the largest such product. `gate` is the accuracy budget
// knob, so the frontier is measured rather than fixed.
inline Modal build_modal(Eigen const& e, std::size_t src_idx,
                         std::size_t probe_idx, double gate) {
    Modal m;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const n = e.values.size();
    double top = 0.0;
    for (std::size_t j = 0; j < n; ++j)
        top = std::max(top, std::abs(e.vectors[j][src_idx]
                                   * e.vectors[j][probe_idx]));
    wlcost::g_macs += n;
    for (std::size_t j = 0; j < n; ++j) {
        double const w = e.vectors[j][src_idx];
        double const o = e.vectors[j][probe_idx];
        if (std::abs(w * o) <= gate * top) continue;
        m.coeff.push_back(2.0 + e.values[j]);
        m.win.push_back(w);
        m.wout.push_back(o);
    }
    wlcost::g_macs += n;
    m.modes = m.coeff.size();
    m.setup_macs = wlcost::g_macs - t0;
    return m;
}

inline Conv run_modal(Modal const& m, std::vector<double> const& u) {
    Conv r;
    unsigned long long const t0 = wlcost::g_macs;
    std::size_t const M = m.modes;
    std::vector<double> cur(M, 0.0), prev(M, 0.0);
    r.obs.assign(u.size(), 0.0);
    for (std::size_t t = 0; t < u.size(); ++t) {
        double y = 0.0;
        for (std::size_t j = 0; j < M; ++j) {
            double const nxt = m.coeff[j] * cur[j] - prev[j] + m.win[j] * u[t];
            prev[j] = cur[j];
            cur[j] = nxt;
            y += m.wout[j] * nxt;
        }
        wlcost::g_macs += 3u * M;
        r.obs[t] = y;
    }
    r.exec_macs = wlcost::g_macs - t0;
    return r;
}

// --------------------------------------------------------------------------
// The Hankel spectrum, which is what says whether an order-r compression can
// exist at all.
// --------------------------------------------------------------------------

inline std::vector<std::vector<double>> hankel_block(
        std::vector<double> const& h, std::size_t rows, std::size_t cols) {
    std::vector<std::vector<double>> H(rows, std::vector<double>(cols, 0.0));
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < cols; ++j) {
            std::size_t const idx = i + j;
            H[i][j] = (idx < h.size()) ? h[idx] : 0.0;
        }
    return H;
}

} // namespace wltf
