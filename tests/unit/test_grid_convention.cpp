// WL-INV-002 addendum: the medium and the measurement must share a lattice.
//
// splat_density evaluates each atom's Gaussian at CELL CENTRES,
// origin + (i + 0.5)*h (see Grid::cell_center). make_probe_array and
// resolve_source historically resolved a world position to
// round((w - origin)/h), which treats cell i as sitting AT origin + i*h.
//
// The two conventions differ by half a cell in every axis -- 0.425 A per
// axis at h = 0.85, 0.736 A along the 3D diagonal. Every probe was therefore
// sampling the field half a cell away from the medium feature it was meant
// to measure, and an exactly rotated world position resolved to a cell that
// is NOT the exact rotation of the original cell. Measured consequence:
// 1.2% field non-equivariance at exactly 90 degrees, which vanishes to
// 3e-7 once the lattices agree (bench/RESULTS_WL_INV_002.md).

#include <doctest/doctest.h>

#include "core/grid.hpp"
#include "score/probe_array.hpp"

#include <cmath>

using namespace wavelab;

namespace {
Grid<3> make_grid(Index n, Real h, Real o) {
    Grid<3> g;
    g.shape   = IVec<3>{n, n, n};
    g.spacing = Vec<3>{h, h, h};
    g.origin  = Vec<3>{o, o, o};
    return g;
}
}  // namespace

TEST_CASE("cell-centred resolution lands a probe on the medium's own sample point") {
    Real const h = 0.85_r;
    Index const n = 64;
    auto const g = make_grid(n, h, -10.0_r);

    // The point the medium actually samples for cell (40, 41, 42).
    IVec<3> const want{40, 41, 42};
    Vec<3> const centre = g.cell_center(want);

    // Asking for exactly that point must give exactly that cell.
    auto const cc = make_probe_array<3>(g, centre, 0.0_r, 1, 0, false,
                                        Real{0}, Vec<3>{0, 0, 1},
                                        /*cell_centred=*/true);
    REQUIRE(cc.cells.size() == 1);
    for (std::size_t d = 0; d < 3; ++d) {
        CHECK(cc.cells[0][d] == want[d]);
    }

    // The node convention lands half a cell out. Exactly which neighbour it
    // picks is a rounding tie -- (centre - origin)/h is 40.5 give or take a
    // float ulp -- so asserting a particular index would be testing the tie
    // breaker. The property that matters is tie-robust: the cell it chooses
    // is NOT the one whose sample point was asked for, and the miss is half
    // a cell, not a rounding wobble.
    auto const nd = make_probe_array<3>(g, centre, 0.0_r, 1, 0, false,
                                        Real{0}, Vec<3>{0, 0, 1},
                                        /*cell_centred=*/false);
    Vec<3> const got = g.cell_center(nd.cells[0]);
    double worst = 0.0;
    for (std::size_t d = 0; d < 3; ++d) {
        worst = std::fmax(worst, std::fabs(static_cast<double>(got[d])
                                           - static_cast<double>(centre[d])));
    }
    CHECK(worst >= 0.4 * static_cast<double>(h));

    // And the cell-centred resolution misses by nothing at all.
    Vec<3> const got_cc = g.cell_center(cc.cells[0]);
    for (std::size_t d = 0; d < 3; ++d) {
        CHECK(static_cast<double>(got_cc[d])
              == doctest::Approx(static_cast<double>(centre[d])).epsilon(1e-6));
    }
}

TEST_CASE("the two grid conventions differ by exactly half a cell") {
    Real const h = 0.85_r;
    auto const g = make_grid(64, h, -10.0_r);
    IVec<3> const cell{30, 31, 32};
    Vec<3> const centre = g.cell_center(cell);
    for (std::size_t d = 0; d < 3; ++d) {
        double const node_pos = static_cast<double>(g.origin[d])
                              + static_cast<double>(cell[d]) * static_cast<double>(h);
        double const diff = static_cast<double>(centre[d]) - node_pos;
        // Tolerance must suit float: `centre` and `node_pos` are both ~15,
        // so differencing them loses most of a float's significand.
        CHECK(diff == doctest::Approx(0.5 * static_cast<double>(h)).epsilon(1e-5));
    }
}

TEST_CASE("on the medium's lattice an exact 90 degree rotation permutes probe cells") {
    // With an even grid and the rotation centre on a node, the cell-centre
    // offsets from that centre are half-integers, and a 90-degree rotation
    // maps index i -> (n-1) - j exactly. This is the property that makes the
    // exact-symmetry test meaningful; under the node convention it fails by
    // one cell.
    Index const n = 64;
    Real const h = 0.85_r;
    Real const o = -10.0_r;
    auto const g = make_grid(n, h, o);
    // Grid centre on a node: origin + (n/2)*h.
    Vec<3> const C{o + static_cast<Real>(n / 2) * h,
                   o + static_cast<Real>(n / 2) * h,
                   o + static_cast<Real>(n / 2) * h};

    // A probe at a half-integer cell offset from C, i.e. on the medium's
    // own sample lattice.
    Vec<3> const p{C[0] + 6.5_r * h, C[1] + 2.5_r * h, C[2] + 4.5_r * h};

    auto const base = make_probe_array<3>(g, p, 0.0_r, 1, 0, false,
                                          Real{0}, Vec<3>{0, 0, 1}, true);

    // Rotate the same world point 90 degrees about C around z: (x,y)->(-y,x).
    Vec<3> const pr{C[0] - (p[1] - C[1]), C[1] + (p[0] - C[0]), p[2]};
    auto const rot = make_probe_array<3>(g, pr, 0.0_r, 1, 0, false,
                                         Real{0}, Vec<3>{0, 0, 1}, true);

    IVec<3> const b = base.cells[0];
    IVec<3> const r = rot.cells[0];
    // Expected exact index permutation on a cell-centred lattice.
    CHECK(r[0] == (n - 1) - b[1]);
    CHECK(r[1] == b[0]);
    CHECK(r[2] == b[2]);
}

TEST_CASE("cell-centred interpolation has zero fractional offset at a cell centre") {
    // A probe placed exactly on a medium sample point should need no
    // interpolation at all; a nonzero fraction here means the base cell and
    // the offset disagree about where the lattice is.
    Real const h = 0.6_r;
    auto const g = make_grid(48, h, 3.0_r);
    Vec<3> const centre = g.cell_center(IVec<3>{20, 21, 22});
    auto const pa = make_probe_array<3>(g, centre, 0.0_r, 1, 0,
                                        /*interp=*/true, Real{0},
                                        Vec<3>{0, 0, 1}, /*cell_centred=*/true);
    REQUIRE(pa.base.size() == 1);
    for (std::size_t d = 0; d < 3; ++d) {
        CHECK(static_cast<double>(pa.frac[0][d])
              == doctest::Approx(0.0).epsilon(1e-6));
    }
}
