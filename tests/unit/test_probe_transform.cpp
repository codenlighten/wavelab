// WL-INV-002: probe-array rotation and multilinear sampling.
//
// These two mechanisms exist to separate three things that the rotation
// experiment conflated:
//   1. the structure's actual change,
//   2. where the measurement apparatus sits in the lab frame,
//   3. where the lattice happens to put the sample point.
//
// (2) is removed by co-rotating the probes; (3) is reduced by sampling the
// field at the requested position rather than the nearest grid point.

#include <doctest/doctest.h>

#include "core/field.hpp"
#include "core/grid.hpp"
#include "score/probe_array.hpp"

#include <cmath>
#include <vector>

using namespace wavelab;

namespace {

Grid<3> make_grid(Index n, Real h) {
    Grid<3> g;
    g.shape   = IVec<3>{n, n, n};
    g.spacing = Vec<3>{h, h, h};
    g.origin  = Vec<3>{0.0_r, 0.0_r, 0.0_r};
    return g;
}

Real dist(Vec<3> const& a, Vec<3> const& b) {
    double s = 0.0;
    for (std::size_t d = 0; d < 3; ++d) {
        double const t = static_cast<double>(a[d]) - static_cast<double>(b[d]);
        s += t * t;
    }
    return static_cast<Real>(std::sqrt(s));
}

}  // namespace

TEST_CASE("probe rotation by zero degrees changes nothing") {
    Vec<3> const c{10.0_r, 10.0_r, 10.0_r};
    auto const before = probe_positions<3>(c, 7.0_r, 26);
    auto after = before;
    rotate_probe_positions<3>(after, c, 0.0_r, Vec<3>{0, 0, 1});
    REQUIRE(after.size() == before.size());
    for (std::size_t i = 0; i < after.size(); ++i) {
        for (std::size_t d = 0; d < 3; ++d) {
            // Bit-exact: the early return must not touch the data at all.
            CHECK(after[i][d] == before[i][d]);
        }
    }
}

TEST_CASE("probe rotation preserves every probe's radius") {
    Vec<3> const c{10.0_r, -3.0_r, 4.0_r};
    auto pts = probe_positions<3>(c, 7.0_r, 26);
    auto const before = pts;
    rotate_probe_positions<3>(pts, c, 37.5_r, Vec<3>{1, 2, -3});
    for (auto const& p : pts) {
        CHECK(dist(p, c) == doctest::Approx(7.0).epsilon(1e-5));
    }
    // Preserving the radius is necessary but nowhere near sufficient: a
    // rotation that silently did nothing would satisfy it perfectly. Demand
    // that the points actually moved.
    double moved = 0.0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        moved = std::fmax(moved, static_cast<double>(dist(pts[i], before[i])));
    }
    CHECK(moved > 1.0);
}

TEST_CASE("probe rotation by 360 degrees returns to the start") {
    Vec<3> const c{0.0_r, 0.0_r, 0.0_r};
    auto const before = probe_positions<3>(c, 5.0_r, 16);
    auto after = before;
    rotate_probe_positions<3>(after, c, 360.0_r, Vec<3>{0, 1, 0});
    for (std::size_t i = 0; i < after.size(); ++i) {
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(static_cast<double>(after[i][d])
                  == doctest::Approx(static_cast<double>(before[i][d]))
                         .epsilon(1e-5));
        }
    }
    // Pair it with a case that must NOT be the identity, so a rotation
    // that does nothing cannot pass this test case.
    auto half = before;
    rotate_probe_positions<3>(half, c, 180.0_r, Vec<3>{0, 1, 0});
    double moved = 0.0;
    for (std::size_t i = 0; i < half.size(); ++i) {
        moved = std::fmax(moved, static_cast<double>(dist(half[i], before[i])));
    }
    CHECK(moved > 1.0);
}

TEST_CASE("probe rotation about z by 90 degrees maps (x,y) -> (-y,x)") {
    Vec<3> const c{1.0_r, 2.0_r, 3.0_r};
    std::vector<Vec<3>> pts{Vec<3>{c[0] + 5.0_r, c[1], c[2] + 1.0_r}};
    rotate_probe_positions<3>(pts, c, 90.0_r, Vec<3>{0, 0, 1});
    CHECK(static_cast<double>(pts[0][0]) == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(static_cast<double>(pts[0][1]) == doctest::Approx(7.0).epsilon(1e-6));
    // The axis component must be untouched.
    CHECK(static_cast<double>(pts[0][2]) == doctest::Approx(4.0).epsilon(1e-6));
}

TEST_CASE("co-rotating the probe array reproduces the rotated layout") {
    // The whole point of the flag: probe p of a co-rotated array must sit
    // exactly where R maps probe p of the original. If this drifts, the
    // "co-rotated" control is not actually comparing like with like.
    Vec<3> const c{20.0_r, 20.0_r, 20.0_r};
    Real const deg = 45.0_r;
    Vec<3> const axis{0, 0, 1};

    // The reference is computed HERE, by hand, not by calling
    // rotate_probe_positions again -- otherwise a rotation that silently
    // did nothing would satisfy the test on both sides and it could never
    // fail. For 45 deg about z: x' = (x-y)/sqrt2, y' = (x+y)/sqrt2.
    double const k = 0.70710678118654752440;
    auto expected = probe_positions<3>(c, 7.0_r, 26);
    for (Vec<3>& p : expected) {
        double const x = static_cast<double>(p[0]) - static_cast<double>(c[0]);
        double const y = static_cast<double>(p[1]) - static_cast<double>(c[1]);
        p[0] = static_cast<Real>(static_cast<double>(c[0]) + k * (x - y));
        p[1] = static_cast<Real>(static_cast<double>(c[1]) + k * (x + y));
    }

    auto const g = make_grid(64, 0.85_r);
    auto const pa = make_probe_array<3>(g, c, 7.0_r, 26, 0, false, deg, axis);

    REQUIRE(pa.world.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(static_cast<double>(pa.world[i][d])
                  == doctest::Approx(static_cast<double>(expected[i][d]))
                         .epsilon(1e-6));
        }
    }
}

TEST_CASE("multilinear sampling is exact on a linear field") {
    // u = 2x + 3y - z + 5. Multilinear interpolation reproduces any affine
    // function exactly; nearest-cell does not. This is the property that
    // makes the sampling error independent of lattice phase.
    auto const g = make_grid(32, 0.85_r);
    Field<Real, 3> u(g);
    for (Index k = 0; k < g.shape[2]; ++k)
        for (Index j = 0; j < g.shape[1]; ++j)
            for (Index i = 0; i < g.shape[0]; ++i) {
                double const x = static_cast<double>(i) * 0.85;
                double const y = static_cast<double>(j) * 0.85;
                double const z = static_cast<double>(k) * 0.85;
                u(IVec<3>{i, j, k}) =
                    static_cast<Real>(2.0 * x + 3.0 * y - z + 5.0);
            }

    // A deliberately off-lattice point: every coordinate lands mid-cell.
    Vec<3> const c{10.425_r, 9.0_r, 11.0_r};
    auto pa = make_probe_array<3>(g, c, 3.0_r, 8, 0, /*interp=*/true);
    REQUIRE(pa.interp);
    REQUIRE(pa.base.size() == 8);
    pa.record(u);

    for (std::size_t p = 0; p < pa.size(); ++p) {
        auto const& w = pa.world[p];
        double const want = 2.0 * static_cast<double>(w[0])
                          + 3.0 * static_cast<double>(w[1])
                          - static_cast<double>(w[2]) + 5.0;
        CHECK(static_cast<double>(pa.series[p][0])
              == doctest::Approx(want).epsilon(1e-4));
    }
}

TEST_CASE("multilinear sampling reproduces a constant field exactly") {
    // Guards the interpolation weights: they must sum to one at every
    // fractional offset, or the probe series acquires a position-dependent
    // gain and the anisotropy measures the weights, not the wave.
    auto const g = make_grid(32, 0.6_r);
    Field<Real, 3> u(g);
    for (Index k = 0; k < g.shape[2]; ++k)
        for (Index j = 0; j < g.shape[1]; ++j)
            for (Index i = 0; i < g.shape[0]; ++i)
                u(IVec<3>{i, j, k}) = 7.25_r;

    auto pa = make_probe_array<3>(g, Vec<3>{9.37_r, 8.11_r, 10.93_r},
                                  4.0_r, 26, 0, /*interp=*/true);
    pa.record(u);
    for (std::size_t p = 0; p < pa.size(); ++p) {
        CHECK(static_cast<double>(pa.series[p][0])
              == doctest::Approx(7.25).epsilon(1e-6));
    }
}

TEST_CASE("multilinear and nearest-cell agree when probes sit on grid points") {
    // dx = 1.0 and integer coordinates put every probe exactly on a node,
    // so the two samplers must coincide. Disagreement here would mean the
    // base-cell/offset arithmetic is off by a cell.
    auto const g = make_grid(40, 1.0_r);
    Field<Real, 3> u(g);
    for (Index k = 0; k < g.shape[2]; ++k)
        for (Index j = 0; j < g.shape[1]; ++j)
            for (Index i = 0; i < g.shape[0]; ++i)
                u(IVec<3>{i, j, k}) = static_cast<Real>((i * 7 + j * 13 + k * 3) % 11);

    Vec<3> const c{20.0_r, 20.0_r, 20.0_r};
    // Axis-aligned probes at integer radius land on nodes.
    std::vector<Vec<3>> pts{Vec<3>{25.0_r, 20.0_r, 20.0_r},
                            Vec<3>{20.0_r, 15.0_r, 20.0_r},
                            Vec<3>{20.0_r, 20.0_r, 23.0_r}};
    for (auto const& w : pts) {
        auto near = make_probe_array<3>(g, w, 0.0_r, 1, 0, false);
        auto lin  = make_probe_array<3>(g, w, 0.0_r, 1, 0, true);
        near.record(u);
        lin.record(u);
        CHECK(static_cast<double>(lin.series[0][0])
              == doctest::Approx(static_cast<double>(near.series[0][0]))
                     .epsilon(1e-6));
    }
    (void)c;
}

TEST_CASE("interpolated probes stay clear of the outermost ring") {
    // base[d]+1 must remain addressable, so base must be clamped one cell
    // further in than the nearest-cell path. An out-of-range corner would
    // read past the field.
    auto const g = make_grid(24, 0.85_r);
    // Radius deliberately larger than the domain: every probe is outside.
    auto const pa = make_probe_array<3>(g, Vec<3>{10.0_r, 10.0_r, 10.0_r},
                                        400.0_r, 26, 0, /*interp=*/true);
    REQUIRE(pa.base.size() == 26);
    for (auto const& b : pa.base) {
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(b[d] >= 1);
            CHECK(b[d] + 1 <= g.shape[d] - 2);
        }
    }
}
