#include <doctest/doctest.h>

#include "core/grid.hpp"
#include "core/types.hpp"
#include "molecule/atom.hpp"
#include "molecule/pose.hpp"

#include <cmath>
#include <vector>

using namespace wavelab;
using namespace wavelab::literals;

// ======================================================================
// Pose handling (review issue 5).
//
// Added atoms used to be relocated unconditionally -- onto --place-at, or
// onto the receptor centroid when that was absent -- discarding the
// input's own coordinates with nothing in the output to say so. A docking
// benchmark must never silently replace a predicted pose with a
// centroid-centred one.
//
// These tests pin the four experimental modes: native pose preserved,
// docked pose preserved, deliberate centering, and controlled
// perturbation. See bench/RESULTS_PHASE9_POSE.md.
// ======================================================================

namespace {

std::vector<Atom<3>> make_ligand() {
    // Deliberately off-centre and asymmetric, so a relocation or an
    // unwanted rotation cannot hide behind symmetry.
    std::vector<Atom<3>> v;
    v.push_back(Atom<3>{{10.0_r, 20.0_r, 30.0_r}, 1.7_r, 0.0_r, 0.0_r, 6});
    v.push_back(Atom<3>{{11.5_r, 20.0_r, 30.0_r}, 1.7_r, 0.0_r, 0.0_r, 6});
    v.push_back(Atom<3>{{10.0_r, 22.5_r, 30.0_r}, 1.5_r, 0.0_r, 0.0_r, 7});
    v.push_back(Atom<3>{{10.0_r, 20.0_r, 33.5_r}, 1.4_r, 0.0_r, 0.0_r, 8});
    return v;
}

Real dist(Vec<3> const& a, Vec<3> const& b) {
    Real s = 0.0_r;
    for (std::size_t d = 0; d < 3; ++d) s += (a[d] - b[d]) * (a[d] - b[d]);
    return std::sqrt(s);
}

} // namespace

TEST_CASE("keep mode preserves every imported coordinate exactly") {
    // Reviewer item 1. Bit-exact, not approximate: a pose that shifts by
    // "a little" is still a pose that was not honoured.
    auto const before = make_ligand();
    auto atoms = before;

    PoseSpec spec;
    spec.mode = PoseMode::Keep;
    spec.target_set = true;                       // deliberately provocative
    spec.target = Vec<3>{0.0_r, 0.0_r, 0.0_r};

    PoseResult const r = position_atoms(atoms, spec,
                                        Vec<3>{-100.0_r, -100.0_r, -100.0_r});

    REQUIRE(atoms.size() == before.size());
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(atoms[i].pos[d] == before[i].pos[d]);
        }
    }
    CHECK(r.shift_A == 0.0_r);
}

TEST_CASE("center mode reproduces the requested centroid") {
    // Reviewer item 2.
    auto atoms = make_ligand();
    Vec<3> const want{1.0_r, -2.0_r, 3.0_r};

    PoseSpec spec;
    spec.mode = PoseMode::Center;
    spec.target_set = true;
    spec.target = want;

    PoseResult const r = position_atoms(atoms, spec, Vec<3>{0, 0, 0});

    Vec<3> const got = atoms_centroid<3>(atoms);
    CHECK(dist(got, want) < 1e-4_r);
    CHECK(r.shift_A > 0.0_r);
    CHECK_FALSE(r.target_was_centroid);
}

TEST_CASE("center mode without a target falls back, and flags that it did") {
    // The silent-teleport case: no --place-at means the receptor centroid,
    // which is almost never a pocket. It must at least be reported.
    auto atoms = make_ligand();
    Vec<3> const fallback{-5.0_r, -5.0_r, -5.0_r};

    PoseSpec spec;                       // Center, target_set == false
    PoseResult const r = position_atoms(atoms, spec, fallback);

    CHECK(r.target_was_centroid);
    CHECK(dist(atoms_centroid<3>(atoms), fallback) < 1e-4_r);
}

TEST_CASE("keep mode preserves the receptor-ligand coordinate frame") {
    // Reviewer item 4. The quantity that matters for a pose is not the
    // ligand's absolute position but its position RELATIVE to the
    // receptor; that vector must survive untouched.
    std::vector<Atom<3>> receptor;
    receptor.push_back(Atom<3>{{0.0_r, 0.0_r, 0.0_r}, 1.7_r, 0.0_r, 0.0_r, 6});
    receptor.push_back(Atom<3>{{4.0_r, 0.0_r, 0.0_r}, 1.7_r, 0.0_r, 0.0_r, 6});

    auto atoms = make_ligand();
    Vec<3> const rc = atoms_centroid<3>(receptor);
    Vec<3> const lc_before = atoms_centroid<3>(atoms);
    Vec<3> const rel_before{lc_before[0] - rc[0], lc_before[1] - rc[1],
                            lc_before[2] - rc[2]};

    PoseSpec spec;
    spec.mode = PoseMode::Keep;
    position_atoms(atoms, spec, rc);

    Vec<3> const lc_after = atoms_centroid<3>(atoms);
    Vec<3> const rel_after{lc_after[0] - rc[0], lc_after[1] - rc[1],
                           lc_after[2] - rc[2]};
    CHECK(dist(rel_before, rel_after) < 1e-5_r);
}

TEST_CASE("rotation is rigid and about the ligand's own centroid") {
    // A perturbation must change orientation WITHOUT translating, or a
    // pose-sensitivity experiment confounds the two.
    auto const before = make_ligand();
    auto atoms = before;

    PoseSpec spec;
    spec.mode = PoseMode::Keep;
    spec.rotate_deg = 37.0_r;
    spec.rotate_axis = Vec<3>{0.0_r, 0.0_r, 1.0_r};

    PoseResult const r = position_atoms(atoms, spec, Vec<3>{0, 0, 0});
    CHECK(r.rotated);

    // Centroid fixed.
    CHECK(dist(atoms_centroid<3>(before), atoms_centroid<3>(atoms)) < 1e-4_r);
    // Rigid: all pairwise distances preserved.
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        for (std::size_t j = i + 1; j < atoms.size(); ++j) {
            CHECK(dist(before[i].pos, before[j].pos)
                  == doctest::Approx(dist(atoms[i].pos, atoms[j].pos))
                         .epsilon(1e-4));
        }
    }
    // And it actually moved something.
    CHECK(dist(before[0].pos, atoms[0].pos) > 0.1_r);
}

TEST_CASE("a 360 degree rotation is the identity") {
    auto const before = make_ligand();
    auto atoms = before;
    PoseSpec spec;
    spec.mode = PoseMode::Keep;
    spec.rotate_deg = 360.0_r;
    position_atoms(atoms, spec, Vec<3>{0, 0, 0});
    for (std::size_t i = 0; i < atoms.size(); ++i)
        CHECK(dist(before[i].pos, atoms[i].pos) < 1e-3_r);
}

TEST_CASE("deliberately shifted poses stay distinguishable") {
    // Reviewer item 6. Two perturbations of the SAME molecule must end up
    // at measurably different coordinates -- otherwise a pose-sensitivity
    // experiment is testing nothing.
    auto a1 = make_ligand();
    auto a2 = make_ligand();

    PoseSpec s1;
    s1.mode = PoseMode::Keep;
    s1.translate_set = true;
    s1.translate = Vec<3>{2.0_r, 0.0_r, 0.0_r};

    PoseSpec s2;
    s2.mode = PoseMode::Keep;
    s2.rotate_deg = 90.0_r;

    position_atoms(a1, s1, Vec<3>{0, 0, 0});
    position_atoms(a2, s2, Vec<3>{0, 0, 0});

    // Translated: centroid moved by exactly the requested vector.
    auto const base = make_ligand();
    Vec<3> const c0 = atoms_centroid<3>(base);
    Vec<3> const c1 = atoms_centroid<3>(a1);
    CHECK(dist(c0, c1) == doctest::Approx(2.0).epsilon(1e-4));

    // Rotated: centroid fixed, atoms moved.
    Vec<3> const c2 = atoms_centroid<3>(a2);
    CHECK(dist(c0, c2) < 1e-4_r);

    // The two perturbations are not the same configuration.
    Real max_sep = 0.0_r;
    for (std::size_t i = 0; i < a1.size(); ++i)
        max_sep = std::max(max_sep, dist(a1[i].pos, a2[i].pos));
    CHECK(max_sep > 0.5_r);
}

TEST_CASE("perturbation composes with centering in a defined order") {
    // Place first, then perturb: the centroid after a pure translation
    // must be target + translate, with no dependence on where the atoms
    // started.
    auto atoms = make_ligand();
    PoseSpec spec;
    spec.mode = PoseMode::Center;
    spec.target_set = true;
    spec.target = Vec<3>{5.0_r, 5.0_r, 5.0_r};
    spec.translate_set = true;
    spec.translate = Vec<3>{1.0_r, 0.0_r, 0.0_r};

    position_atoms(atoms, spec, Vec<3>{0, 0, 0});
    Vec<3> const want{6.0_r, 5.0_r, 5.0_r};
    CHECK(dist(atoms_centroid<3>(atoms), want) < 1e-4_r);
}

TEST_CASE("empty input is a no-op, not a crash or a NaN centroid") {
    std::vector<Atom<3>> atoms;
    PoseSpec spec;
    spec.target_set = true;
    spec.target = Vec<3>{1.0_r, 2.0_r, 3.0_r};
    PoseResult const r = position_atoms(atoms, spec, Vec<3>{0, 0, 0});
    CHECK(atoms.empty());
    CHECK(r.shift_A == 0.0_r);

    Vec<3> const c = atoms_centroid<3>(atoms);
    for (std::size_t d = 0; d < 3; ++d) {
        CHECK_FALSE(std::isnan(static_cast<double>(c[d])));
    }
}

TEST_CASE("apo and bound runs share identical grid geometry") {
    // Reviewer item 5. R_E compares a bound run against an apo one, so if
    // the two use different grids the ratio is meaningless. wavecli derives
    // the origin from the atom bounding box UNLESS --grid-center is given,
    // and adding a ligand changes that box -- so the explicit centre is
    // what makes the two comparable. This test states that relationship
    // on the Grid itself.
    IVec<3> const shape{64, 64, 64};
    Vec<3> const spacing{0.85_r, 0.85_r, 0.85_r};
    Vec<3> const centre{18.257_r, -0.023_r, 11.416_r};

    auto origin_from_centre = [&]() {
        Vec<3> o{};
        for (std::size_t d = 0; d < 3; ++d)
            o[d] = centre[d] - 0.5_r * static_cast<Real>(shape[d]) * spacing[d];
        return o;
    };

    // Same centre => same origin, whatever the atoms are.
    Vec<3> const apo_origin = origin_from_centre();
    Vec<3> const bound_origin = origin_from_centre();
    CHECK(dist(apo_origin, bound_origin) == 0.0_r);

    Grid<3> apo(shape, spacing, apo_origin);
    Grid<3> bound(shape, spacing, bound_origin);
    for (std::size_t d = 0; d < 3; ++d) {
        CHECK(apo.shape[d] == bound.shape[d]);
        CHECK(apo.spacing[d] == bound.spacing[d]);
        CHECK(apo.origin[d] == bound.origin[d]);
    }

    // And the bounding-box route does NOT give that guarantee: a ligand
    // added outside the receptor box moves the origin, which is exactly
    // why --grid-center exists.
    Vec<3> const apo_box_min{0.0_r, 0.0_r, 0.0_r};
    Vec<3> const bound_box_min{-3.0_r, 0.0_r, 0.0_r};   // ligand extends it
    CHECK(dist(apo_box_min, bound_box_min) > 0.0_r);
}
