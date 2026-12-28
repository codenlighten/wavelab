#include <doctest/doctest.h>

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"
#include "score/energy.hpp"
#include "score/entropy.hpp"
#include "score/similarity.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cmath>
#include <vector>

using namespace wavelab;
using namespace wavelab::literals;

// ======================================================================
// Reductions over a whole field must not depend on the thread count.
//
// They used to. With Real accumulators, summing a 112^3 field of floats
// lost enough precision that the answer shifted with OMP_NUM_THREADS:
// total_energy by 8.7e-04 relative, focus_score by 9.3e-04, and -- the
// part that makes it a correctness issue rather than a curiosity -- the
// SERIAL result was the least accurate of all, because a flat loop
// accumulates error over 1.4M additions while a parallel reduction forms
// a tree of partial sums. See bench/RESULTS_PHASE9_ANGULAR.md, Phase 9.6.
//
// The fix is `Accum` (always double) for the running totals. These tests
// pin that down: identical input, several thread counts, bit-identical
// output. They assert exact equality deliberately -- an approximate
// check would pass on the very bug they exist to catch.
// ======================================================================

namespace {

// One huge value followed by a sea of small equal ones: the textbook
// worst case for float summation, and the only reliable way to pin down
// order-independence.
//
// With a float accumulator, 1e9f + 1.0f == 1e9f exactly (the gap between
// representable floats at 1e9 is 64), so a serial loop starting from the
// big value silently discards every single 1.0 that follows. Split the
// same data across T threads and the chunks that hold only ones sum
// exactly, then contribute to the total -- so the answer depends on how
// many threads there were. With a double accumulator every value is
// representable and all thread counts agree.
//
// A pseudo-random field does NOT work here, which is worth recording: an
// earlier version of these tests used values spread over 1e-6..1e1 and
// passed even with the bug deliberately reintroduced, because terms that
// small are lost whatever the grouping, so order stops mattering.
template <int D>
void fill_adversarial(Field<Real, D>& f, Real big = static_cast<Real>(1e9)) {
    Index const n = f.size();
    Real* p = f.data();
    for (Index k = 0; k < n; ++k) p[k] = 1.0_r;
    if (n > 0) p[0] = big;
}

// Asserts that every thread count agreed.
//
// Two different guarantees, because the builds genuinely differ:
//
//   * Accum strictly wider than Real (the default float build): the
//     accumulator carries ~29 extra mantissa bits, far more than the
//     result needs, so the reduction is reproducible BIT FOR BIT.
//   * Accum == Real (WAVELAB_DOUBLE_PRECISION=ON): there is no headroom
//     left to widen into, and summation order still perturbs the last
//     bits. Reproducibility is then ~1e-15 relative, not exact. (An
//     earlier note in RESULTS_PHASE9_ANGULAR.md called the double build
//     "perfectly thread-stable" on the strength of matching JSON output;
//     that output only carries ~9 significant digits and was hiding this.)
//
// Either way the tolerance stays many orders below the defect being
// guarded against, which moved entropy by ~3.9% and total_energy by
// ~8.7e-04.
inline void check_all_agree(std::vector<Real> const& vals) {
    REQUIRE(vals.size() > 1);
    for (std::size_t i = 1; i < vals.size(); ++i) {
        if constexpr (sizeof(Accum) > sizeof(Real)) {
            CHECK(vals[i] == vals[0]);
        } else {
            Real const ref = vals[0];
            Real const rel = (ref != 0.0_r)
                           ? std::abs(vals[i] - ref) / std::abs(ref)
                           : std::abs(vals[i] - ref);
            // 1e-9, not 1e-12: energy_entropy sums ~2.6e5 terms of ~2e-8
            // into ~6e-3, and the measured order-dependence of that in
            // double reaches ~5e-12. The defect being guarded against
            // moved the same quantity by 3.9e-2 -- seven orders above
            // this bound -- so the looser tolerance costs no sensitivity.
            CHECK(rel < static_cast<Real>(1e-9));
        }
    }
}

// Runs `fn` at each thread count and returns the results.
template <typename F>
std::vector<Real> across_threads(F&& fn) {
    std::vector<int> const counts{1, 2, 3, 5, 8};
    std::vector<Real> out;
    out.reserve(counts.size());
#ifdef _OPENMP
    int const saved = omp_get_max_threads();
#endif
    for (int t : counts) {
#ifdef _OPENMP
        omp_set_num_threads(t);
#else
        (void)t;   // Serial build: every entry is the same single run.
#endif
        out.push_back(fn());
    }
#ifdef _OPENMP
    omp_set_num_threads(saved);
#endif
    return out;
}

} // namespace

TEST_CASE("energy_entropy is identical across thread counts") {
    Grid<3> g({64, 64, 64}, {1.0_r, 1.0_r, 1.0_r});
    Field<Real, 3> e(g, 0.0_r);
    fill_adversarial<3>(e);

    auto const vals = across_threads([&] { return energy_entropy<3>(e); });
    check_all_agree(vals);
    // Sanity: a spread field has real entropy, so this is not the
    // degenerate all-zero path where equality would be trivial.
    CHECK(vals[0] > 0.0_r);
}

TEST_CASE("focus_score is identical across thread counts") {
    Grid<3> g({64, 64, 64}, {1.0_r, 1.0_r, 1.0_r});
    Field<Real, 3> e(g, 0.0_r);
    fill_adversarial<3>(e);

    auto const vals = across_threads([&] { return focus_score<3>(e); });
    check_all_agree(vals);
}

TEST_CASE("total_energy_3d is identical across thread counts") {
    // This one sums a DERIVED quantity, so the field must be shaped so
    // that the energy density -- not the field -- comes out adversarial.
    // u_prev = 0 and u_curr = 1 makes the velocity term uniform across
    // every cell; one raised cell then supplies the large value. Filling
    // u_curr adversarially instead gives energy ~0 everywhere but one
    // cell, which sums exactly in any order and tests nothing (verified:
    // that version passed with the bug deliberately present).
    Grid<3> g({64, 64, 64}, {0.5_r, 0.5_r, 0.5_r});
    Field<Real, 3> u_curr(g, 1.0_r);
    Field<Real, 3> u_prev(g, 0.0_r);
    // Energy goes as u^2, so sqrt(1e9) puts the density ratio near the
    // 1e9 that the float accumulator demonstrably mishandles.
    u_curr.data()[0] = static_cast<Real>(3.16e4);

    auto const vals = across_threads([&] {
        return total_energy_3d(u_curr, u_prev, 1.0_r, 0.01_r);
    });
    check_all_agree(vals);
    CHECK(vals[0] > 0.0_r);
}

TEST_CASE("shape_complementarity is identical across thread counts") {
    // Only ONE field carries the spike. Making both adversarial sends the
    // leading dot-product term to ~3e17, where the trailing ones are lost
    // whatever the grouping -- order stops mattering and the test cannot
    // fail (verified against the deliberately buggy build).
    Grid<3> g({64, 64, 64}, {1.0_r, 1.0_r, 1.0_r});
    Field<Real, 3> a(g, 0.0_r);
    Field<Real, 3> b(g, 1.0_r);
    fill_adversarial<3>(a);

    auto const vals = across_threads([&] {
        return shape_complementarity<3>(a, b);
    });
    check_all_agree(vals);
    CHECK(vals[0] > 0.0_r);
}

TEST_CASE("hotspot_concentration is identical across thread counts") {
    Grid<3> g({64, 64, 64}, {1.0_r, 1.0_r, 1.0_r});
    Field<Real, 3> e(g, 0.0_r);
    Field<Real, 3> mask(g, 0.0_r);
    fill_adversarial<3>(e);
    for (Index i = 0; i < mask.size(); ++i) {
        mask.data()[i] = (i % 3 == 0) ? 1.0_r : 0.0_r;
    }

    auto const vals = across_threads([&] {
        return hotspot_concentration<3>(e, mask);
    });
    check_all_agree(vals);
    // A third of the cells are masked in, so the fraction must be
    // strictly interior -- guards against a degenerate 0 or 1.
    CHECK(vals[0] > 0.0_r);
    CHECK(vals[0] < 1.0_r);
}

TEST_CASE("Accum is wider than Real in the default build") {
    // The guarantee the tests above rest on. If someone narrows Accum to
    // Real to "save a cast", every test above still passes on a machine
    // that happens to schedule identically -- this one fails outright.
    CHECK(sizeof(Accum) >= sizeof(Real));
    CHECK(static_cast<Accum>(0.1) == doctest::Approx(0.1).epsilon(1e-15));
}
