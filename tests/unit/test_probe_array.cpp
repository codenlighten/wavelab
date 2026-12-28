#include <doctest/doctest.h>

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"
#include "molecule/scene.hpp"
#include "score/probe_array.hpp"

#include <cmath>
#include <vector>

using namespace wavelab;
using namespace wavelab::literals;

namespace {

Real radius_of(Vec<3> p, Vec<3> c) {
    Real s = Real{0};
    for (std::size_t d = 0; d < 3; ++d) {
        Real const t = p[d] - c[d];
        s += t * t;
    }
    return std::sqrt(s);
}

} // namespace

// ---------------------------------------------------------------- placement

TEST_CASE("probe_positions<3>: all points land on the requested sphere") {
    Vec<3> const c{1.0_r, -2.0_r, 0.5_r};
    Real const   r = 7.0_r;
    auto const   pts = probe_positions<3>(c, r, 32);

    REQUIRE(pts.size() == 32u);
    for (auto const& p : pts) {
        CHECK(static_cast<double>(radius_of(p, c)) == doctest::Approx(7.0).epsilon(1e-5));
    }
}

TEST_CASE("probe_positions<3>: Fibonacci spiral spreads over both hemispheres") {
    Vec<3> const c{0.0_r, 0.0_r, 0.0_r};
    auto const   pts = probe_positions<3>(c, 5.0_r, 64);

    int above = 0, below = 0;
    for (auto const& p : pts) (p[2] > Real{0} ? ++above : ++below);
    // A correct spiral is balanced; a broken one piles up at a pole.
    CHECK(above > 20);
    CHECK(below > 20);
}

TEST_CASE("probe_positions<3>: deterministic across calls") {
    Vec<3> const c{0.0_r, 0.0_r, 0.0_r};
    auto const a = probe_positions<3>(c, 3.0_r, 17);
    auto const b = probe_positions<3>(c, 3.0_r, 17);
    REQUIRE(a.size() == b.size());
    for (std::size_t i = 0; i < a.size(); ++i) CHECK(a[i] == b[i]);
}

TEST_CASE("probe_positions<2>: evenly spaced on a circle") {
    Vec<2> const c{0.0_r, 0.0_r};
    auto const   pts = probe_positions<2>(c, 4.0_r, 8);
    REQUIRE(pts.size() == 8u);
    for (auto const& p : pts) {
        Real const rr = std::sqrt(p[0] * p[0] + p[1] * p[1]);
        CHECK(static_cast<double>(rr) == doctest::Approx(4.0).epsilon(1e-5));
    }
    // First point on +x axis.
    CHECK(static_cast<double>(pts[0][0]) == doctest::Approx(4.0).epsilon(1e-5));
    CHECK(static_cast<double>(pts[0][1]) == doctest::Approx(0.0).epsilon(1e-5));
}

TEST_CASE("probe_positions: zero probes yields empty array") {
    CHECK(probe_positions<3>(Vec<3>{0, 0, 0}, 1.0_r, 0).empty());
}

// ------------------------------------------------------------- array/clamping

TEST_CASE("make_probe_array: probes inside the grid are not clamped") {
    Grid<3> g{IVec<3>{64, 64, 64}, Vec<3>{1.0_r, 1.0_r, 1.0_r},
              Vec<3>{0.0_r, 0.0_r, 0.0_r}};
    Vec<3> const center{32.0_r, 32.0_r, 32.0_r};
    auto const pa = make_probe_array<3>(g, center, 10.0_r, 24);

    REQUIRE(pa.size() == 24u);
    CHECK(pa.clamped == 0u);
    for (auto const& cell : pa.cells) {
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(cell[d] >= 1);
            CHECK(cell[d] <= g.shape[d] - 2);
        }
    }
}

TEST_CASE("make_probe_array: oversized radius is clamped and reported") {
    Grid<3> g{IVec<3>{16, 16, 16}, Vec<3>{1.0_r, 1.0_r, 1.0_r},
              Vec<3>{0.0_r, 0.0_r, 0.0_r}};
    // Radius 40 Å on a 16 Å box: every probe must be pulled inside.
    auto const pa = make_probe_array<3>(g, Vec<3>{8.0_r, 8.0_r, 8.0_r},
                                        40.0_r, 16);
    CHECK(pa.clamped == 16u);
    for (auto const& cell : pa.cells) {
        for (std::size_t d = 0; d < 3; ++d) {
            CHECK(cell[d] >= 1);
            CHECK(cell[d] <= g.shape[d] - 2);
        }
    }
}

TEST_CASE("make_probe_array: sub-cell radius collapses probes and reports it") {
    Grid<3> g{IVec<3>{64, 64, 64}, Vec<3>{1.0_r, 1.0_r, 1.0_r},
              Vec<3>{0.0_r, 0.0_r, 0.0_r}};
    // Radius far below dx: every probe rounds to the same cell. Silently
    // accepting this would make the pattern look perfectly isotropic.
    auto const pa = make_probe_array<3>(g, Vec<3>{32.0_r, 32.0_r, 32.0_r},
                                        0.01_r, 12);
    CHECK(pa.duplicates == 11u);
}

TEST_CASE("ProbeArray::record appends one sample per probe per call") {
    Grid<2> g{IVec<2>{32, 32}, Vec<2>{1.0_r, 1.0_r}, Vec<2>{0.0_r, 0.0_r}};
    auto pa = make_probe_array<2>(g, Vec<2>{16.0_r, 16.0_r}, 5.0_r, 6);
    Field<Real, 2> u(g, 2.5_r);

    pa.record(u);
    pa.record(u);
    pa.record(u);

    REQUIRE(pa.series.size() == 6u);
    for (auto const& s : pa.series) {
        REQUIRE(s.size() == 3u);
        for (Real v : s) CHECK(static_cast<double>(v) == doctest::Approx(2.5));
    }
}

// ------------------------------------------------------- angular invariance
//
// These are the load-bearing claims of Fingerprint v2: the angular
// features must NOT move when every probe dims by a common factor, since
// that common factor is precisely the atom-count/blocking signal that
// Phase 9.4 showed was swamping discrimination.

TEST_CASE("angular_anisotropy: zero for an isotropic pattern") {
    std::vector<Real> const e{4.0_r, 4.0_r, 4.0_r, 4.0_r};
    CHECK(static_cast<double>(angular_anisotropy(e)) == doctest::Approx(0.0));
}

TEST_CASE("angular_anisotropy: invariant under uniform attenuation") {
    std::vector<Real> const e{1.0_r, 2.0_r, 3.0_r, 6.0_r};
    Real const base = angular_anisotropy(e);

    for (Real alpha : {0.001_r, 0.5_r, 2.0_r, 1000.0_r}) {
        std::vector<Real> scaled;
        for (Real v : e) scaled.push_back(v * alpha);
        CHECK(static_cast<double>(angular_anisotropy(scaled))
              == doctest::Approx(static_cast<double>(base)).epsilon(1e-5));
    }
}

TEST_CASE("angular_anisotropy: grows as scattering concentrates") {
    std::vector<Real> const spread{3.0_r, 3.0_r, 4.0_r, 2.0_r};
    std::vector<Real> const focused{0.1_r, 0.1_r, 11.0_r, 0.8_r};
    CHECK(angular_anisotropy(focused) > angular_anisotropy(spread));
}

TEST_CASE("angular_anisotropy: degenerate inputs are zero, not NaN") {
    CHECK(static_cast<double>(angular_anisotropy({})) == doctest::Approx(0.0));
    CHECK(static_cast<double>(angular_anisotropy({5.0_r})) == doctest::Approx(0.0));
    CHECK(static_cast<double>(angular_anisotropy({0.0_r, 0.0_r})) == doctest::Approx(0.0));
}

TEST_CASE("angular_entropy: maximal (ln n) for an isotropic pattern") {
    std::vector<Real> const e{2.0_r, 2.0_r, 2.0_r, 2.0_r, 2.0_r, 2.0_r, 2.0_r, 2.0_r};
    CHECK(static_cast<double>(angular_entropy(e))
          == doctest::Approx(std::log(8.0)).epsilon(1e-5));
    CHECK(static_cast<double>(angular_entropy_normalized(e))
          == doctest::Approx(1.0).epsilon(1e-5));
}

TEST_CASE("angular_entropy: invariant under uniform attenuation") {
    std::vector<Real> const e{1.0_r, 5.0_r, 2.0_r, 0.25_r};
    Real const base = angular_entropy(e);
    for (Real alpha : {0.002_r, 3.0_r, 500.0_r}) {
        std::vector<Real> scaled;
        for (Real v : e) scaled.push_back(v * alpha);
        CHECK(static_cast<double>(angular_entropy(scaled))
              == doctest::Approx(static_cast<double>(base)).epsilon(1e-5));
    }
}

TEST_CASE("angular_entropy: falls when energy concentrates in one direction") {
    std::vector<Real> const even{1.0_r, 1.0_r, 1.0_r, 1.0_r};
    std::vector<Real> const spike{100.0_r, 0.01_r, 0.01_r, 0.01_r};
    CHECK(angular_entropy(spike) < angular_entropy(even));
    CHECK(angular_entropy_normalized(spike) < 0.2_r);
}

TEST_CASE("angular_entropy: handles zeros and empty input") {
    CHECK(static_cast<double>(angular_entropy({})) == doctest::Approx(0.0));
    CHECK(static_cast<double>(angular_entropy({0.0_r, 0.0_r})) == doctest::Approx(0.0));
    // A zero probe contributes no entropy term (0 ln 0 == 0), not NaN.
    Real const h = angular_entropy({1.0_r, 0.0_r, 1.0_r});
    CHECK(std::isfinite(static_cast<double>(h)));
    CHECK(static_cast<double>(h) == doctest::Approx(std::log(2.0)).epsilon(1e-5));
}

TEST_CASE("angular_contrast: sums to n so uniform attenuation cancels") {
    std::vector<Real> const e{1.0_r, 3.0_r, 5.0_r, 7.0_r};
    auto const a = angular_contrast(e);
    REQUIRE(a.size() == 4u);
    Real sum = Real{0};
    for (Real v : a) sum += v;
    CHECK(static_cast<double>(sum) == doctest::Approx(4.0).epsilon(1e-5));

    // Scaling the input leaves the contrast vector untouched.
    std::vector<Real> scaled;
    for (Real v : e) scaled.push_back(v * 42.0_r);
    auto const b = angular_contrast(scaled);
    for (std::size_t i = 0; i < a.size(); ++i) {
        CHECK(static_cast<double>(b[i])
              == doctest::Approx(static_cast<double>(a[i])).epsilon(1e-5));
    }
}

// ----------------------------------------------------------------- spectral

TEST_CASE("probe_band_energies: row sums") {
    std::vector<std::vector<Real>> const bins{
        {1.0_r, 2.0_r, 3.0_r},
        {0.5_r, 0.5_r, 0.0_r}};
    auto const e = probe_band_energies(bins);
    REQUIRE(e.size() == 2u);
    CHECK(static_cast<double>(e[0]) == doctest::Approx(6.0));
    CHECK(static_cast<double>(e[1]) == doctest::Approx(1.0));
}

TEST_CASE("spectral_centroid: a single populated bin returns that frequency") {
    std::vector<Real> const freqs{1.0_r, 2.0_r, 4.0_r, 8.0_r};
    std::vector<Real> const power{0.0_r, 0.0_r, 5.0_r, 0.0_r};
    CHECK(static_cast<double>(spectral_centroid(power, freqs))
          == doctest::Approx(4.0));
}

TEST_CASE("spectral_centroid: invariant under uniform scaling") {
    std::vector<Real> const freqs{1.0_r, 2.0_r, 4.0_r};
    std::vector<Real> const p{1.0_r, 2.0_r, 1.0_r};
    std::vector<Real> const q{10.0_r, 20.0_r, 10.0_r};
    CHECK(static_cast<double>(spectral_centroid(q, freqs))
          == doctest::Approx(static_cast<double>(spectral_centroid(p, freqs))));
}

TEST_CASE("spectral_centroid: empty power is zero, not NaN") {
    CHECK(static_cast<double>(spectral_centroid({}, {})) == doctest::Approx(0.0));
    CHECK(static_cast<double>(spectral_centroid({0.0_r, 0.0_r}, {1.0_r, 2.0_r}))
          == doctest::Approx(0.0));
}

TEST_CASE("spectral_centroid_spread: zero for a pure attenuator") {
    // Every probe sees the same spectral SHAPE at different magnitudes —
    // exactly what a uniform absorber produces. Spread must be zero.
    std::vector<Real> const freqs{1.0_r, 2.0_r, 4.0_r};
    std::vector<std::vector<Real>> const bins{
        {1.0_r, 2.0_r, 1.0_r},
        {10.0_r, 20.0_r, 10.0_r},
        {0.1_r, 0.2_r, 0.1_r}};
    CHECK(static_cast<double>(spectral_centroid_spread(bins, freqs))
          == doctest::Approx(0.0).epsilon(1e-5));
}

TEST_CASE("spectral_centroid_spread: nonzero when color varies by direction") {
    std::vector<Real> const freqs{1.0_r, 2.0_r, 4.0_r};
    std::vector<std::vector<Real>> const bins{
        {5.0_r, 0.0_r, 0.0_r},   // low-frequency probe
        {0.0_r, 0.0_r, 5.0_r}};  // high-frequency probe
    CHECK(spectral_centroid_spread(bins, freqs) > 1.0_r);
}

TEST_CASE("flatten_probe_spectra: probe-major layout, unnormalized") {
    std::vector<std::vector<Real>> const bins{
        {1.0_r, 2.0_r},
        {3.0_r, 4.0_r},
        {5.0_r, 6.0_r}};
    auto const flat = flatten_probe_spectra(bins, /*per_probe_normalize=*/false);
    REQUIRE(flat.size() == 6u);
    CHECK(static_cast<double>(flat[0]) == doctest::Approx(1.0));
    CHECK(static_cast<double>(flat[1]) == doctest::Approx(2.0));
    CHECK(static_cast<double>(flat[2]) == doctest::Approx(3.0));
    CHECK(static_cast<double>(flat[5]) == doctest::Approx(6.0));
}

TEST_CASE("flatten_probe_spectra: per-probe normalization gives unit blocks") {
    std::vector<std::vector<Real>> const bins{
        {3.0_r, 4.0_r},        // norm 5
        {100.0_r, 0.0_r}};     // norm 100
    auto const flat = flatten_probe_spectra(bins, /*per_probe_normalize=*/true);
    REQUIRE(flat.size() == 4u);
    CHECK(static_cast<double>(flat[0]) == doctest::Approx(0.6));
    CHECK(static_cast<double>(flat[1]) == doctest::Approx(0.8));
    CHECK(static_cast<double>(flat[2]) == doctest::Approx(1.0));
    CHECK(static_cast<double>(flat[3]) == doctest::Approx(0.0));

    // Each block has unit L2 norm.
    for (std::size_t p = 0; p < 2; ++p) {
        Real n2 = Real{0};
        for (std::size_t k = 0; k < 2; ++k) {
            Real const v = flat[p * 2 + k];
            n2 += v * v;
        }
        CHECK(static_cast<double>(n2) == doctest::Approx(1.0).epsilon(1e-5));
    }
}

TEST_CASE("flatten_probe_spectra: normalization removes the common mode") {
    // Two scenes identical in pattern but differing by a global factor of
    // 1000 (a bigger ligand blocking more). After per-probe normalization
    // their fingerprints must be IDENTICAL — that is the whole point.
    std::vector<std::vector<Real>> const bright{
        {1.0_r, 2.0_r}, {4.0_r, 1.0_r}};
    std::vector<std::vector<Real>> dim;
    for (auto const& row : bright) {
        std::vector<Real> r;
        for (Real v : row) r.push_back(v / 1000.0_r);
        dim.push_back(r);
    }
    auto const fa = flatten_probe_spectra(bright, true);
    auto const fb = flatten_probe_spectra(dim, true);
    REQUIRE(fa.size() == fb.size());
    for (std::size_t i = 0; i < fa.size(); ++i) {
        CHECK(static_cast<double>(fb[i])
              == doctest::Approx(static_cast<double>(fa[i])).epsilon(1e-4));
    }
}

TEST_CASE("flatten_probe_spectra: all-zero probe block stays zero") {
    std::vector<std::vector<Real>> const bins{{0.0_r, 0.0_r}, {1.0_r, 0.0_r}};
    auto const flat = flatten_probe_spectra(bins, true);
    REQUIRE(flat.size() == 4u);
    CHECK(std::isfinite(static_cast<double>(flat[0])));
    CHECK(static_cast<double>(flat[0]) == doctest::Approx(0.0));
    CHECK(static_cast<double>(flat[1]) == doctest::Approx(0.0));
    CHECK(static_cast<double>(flat[2]) == doctest::Approx(1.0));
}

TEST_CASE("flatten_probe_spectra: empty input is empty") {
    CHECK(flatten_probe_spectra({}, true).empty());
    CHECK(flatten_probe_spectra({}, false).empty());
}

TEST_CASE("count_silent_probes: detects probes the wave never reached") {
    CHECK(count_silent_probes({1.0_r, 2.0_r, 3.0_r}) == 0u);
    CHECK(count_silent_probes({1.0_r, 0.0_r, 3.0_r, 0.0_r}) == 2u);
    CHECK(count_silent_probes({0.0_r, 0.0_r}) == 2u);
    CHECK(count_silent_probes({}) == 0u);
}

// --- hydrogen filtering ---------------------------------------------------
//
// Crystal ligands (PDB) have no hydrogens; PubChem SDF conformers are
// ~half hydrogen. Mixing them in one density medium silently biases
// active-vs-decoy comparisons, so the filter has to be exact.

TEST_CASE("drop_hydrogens: removes only Z==1 and preserves order") {
    MolecularScene<3> s;
    auto add = [&](int z, Real x) {
        Atom<3> a{};
        a.element = z;
        a.pos = Vec<3>{x, 0.0_r, 0.0_r};
        s.atoms.push_back(a);
    };
    add(6, 0.0_r);   // C
    add(1, 1.0_r);   // H
    add(8, 2.0_r);   // O
    add(1, 3.0_r);   // H
    add(1, 4.0_r);   // H
    add(7, 5.0_r);   // N

    CHECK(drop_hydrogens<3>(s) == 3u);
    REQUIRE(s.atoms.size() == 3u);
    CHECK(s.atoms[0].element == 6);
    CHECK(s.atoms[1].element == 8);
    CHECK(s.atoms[2].element == 7);
    // Surviving atoms keep their coordinates (not just their count).
    CHECK(static_cast<double>(s.atoms[1].pos[0]) == doctest::Approx(2.0));
    CHECK(static_cast<double>(s.atoms[2].pos[0]) == doctest::Approx(5.0));
}

TEST_CASE("drop_hydrogens: no-op on a heavy-atom-only scene") {
    MolecularScene<3> s;
    for (int z : {6, 7, 8, 16}) {
        Atom<3> a{}; a.element = z; s.atoms.push_back(a);
    }
    CHECK(drop_hydrogens<3>(s) == 0u);
    CHECK(s.atoms.size() == 4u);
}

TEST_CASE("drop_hydrogens: all-hydrogen scene empties, empty stays empty") {
    MolecularScene<3> s;
    for (int i = 0; i < 4; ++i) { Atom<3> a{}; a.element = 1; s.atoms.push_back(a); }
    CHECK(drop_hydrogens<3>(s) == 4u);
    CHECK(s.atoms.empty());

    MolecularScene<3> e;
    CHECK(drop_hydrogens<3>(e) == 0u);
}
