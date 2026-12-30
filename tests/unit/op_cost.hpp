#pragma once
//
// Counted arithmetic: the cost unit WL-OP-001J settled on, factored out so a
// later experiment can be priced on the same scale.
//
// Every routine here charges its multiply-accumulates into one counter at the
// point where the arithmetic actually happens, so a reported cost is measured
// rather than derived from a complexity formula. Additions that are not part
// of a multiply-accumulate (source injection, FFT butterfly sums) are not
// charged, exactly as in 001J, so the numbers remain comparable with that
// experiment's tables.
//
// WL-OP-001J's own file keeps its private copies of these; it is a finished
// artifact and is not edited to depend on this header.

#include "operator_probe.hpp"

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace wlcost {

inline unsigned long long g_macs = 0;

struct Sparse {
    std::vector<std::vector<std::pair<std::size_t, double>>> rows;
    std::size_t nnz = 0;
    std::size_t dim = 0;
};

// The sparsity pattern is READ OFF the probed operator: an entry is stored
// exactly when the implementation put a nonzero there.
inline Sparse to_sparse(std::vector<std::vector<double>> const& A) {
    Sparse s;
    s.dim = A.size();
    s.rows.resize(A.size());
    for (std::size_t i = 0; i < A.size(); ++i)
        for (std::size_t j = 0; j < A[i].size(); ++j)
            if (A[i][j] != 0.0) {
                s.rows[i].emplace_back(j, A[i][j]);
                ++s.nnz;
            }
    return s;
}

inline std::vector<double> sparse_apply(Sparse const& S,
                                        std::vector<double> const& x) {
    g_macs += S.nnz;
    std::vector<double> y(S.rows.size(), 0.0);
    for (std::size_t i = 0; i < S.rows.size(); ++i) {
        double acc = 0.0;
        for (auto const& e : S.rows[i]) acc += e.second * x[e.first];
        y[i] = acc;
    }
    return y;
}

inline double dot_counted(std::vector<double> const& a,
                          std::vector<double> const& b) {
    g_macs += a.size();
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

// y <- y - a x
inline void axpy_sub_counted(std::vector<double>& y, double a,
                             std::vector<double> const& x) {
    g_macs += y.size();
    for (std::size_t i = 0; i < y.size(); ++i) y[i] -= a * x[i];
}

inline double norm_counted(std::vector<double> const& v) {
    g_macs += v.size();
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

inline void scale_counted(std::vector<double>& v, double a) {
    g_macs += v.size();
    for (double& x : v) x *= a;
}

inline std::vector<double> excitation(std::size_t steps,
                                      unsigned long long seed) {
    std::vector<double> u(steps);
    for (std::size_t t = 0; t < steps; ++t) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        u[t] = 2.0 * (static_cast<double>((seed >> 33) % 100000u) / 100000.0)
             - 1.0;
    }
    return u;
}

inline double worst_diff(std::vector<double> const& a,
                         std::vector<double> const& b) {
    double w = 0.0;
    for (std::size_t i = 0; i < a.size() && i < b.size(); ++i)
        w = std::max(w, std::abs(a[i] - b[i]));
    return w;
}

inline double worst_abs(std::vector<double> const& a) {
    double w = 0.0;
    for (double x : a) w = std::max(w, std::abs(x));
    return w;
}

} // namespace wlcost
