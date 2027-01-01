#include <doctest/doctest.h>

#include "core/types.hpp"
#include "io/fingerprint.hpp"

#include <cmath>

using namespace wavelab;
using namespace wavelab::literals;

TEST_CASE("Fingerprint round-trip JSON") {
    Fingerprint fp;
    fp.scene_name        = "test scene \"with quotes\"";
    fp.scalars["S_wave"] = 0.875_r;
    fp.scalars["R_E"]    = 1.234_r;
    fp.scalars["H_E"]    = 3.14_r;
    fp.spectral          = {0.1_r, 0.2_r, 0.3_r, 0.4_r};
    fp.spectral_freqs    = {1.0_r, 2.0_r, 4.0_r, 8.0_r};
    fp.meta["engine"]    = "wavelab 0.0.1";
    fp.meta["date"]      = "2026-05-27";

    auto const text = fingerprint_to_json(fp);
    auto const rt   = fingerprint_from_json(text);

    CHECK(rt.scene_name == fp.scene_name);
    CHECK(rt.scalars.size() == fp.scalars.size());
    for (auto const& [k, v] : fp.scalars) {
        REQUIRE(rt.scalars.count(k) == 1u);
        CHECK(rt.scalars.at(k) == doctest::Approx(static_cast<double>(v)));
    }
    REQUIRE(rt.spectral.size() == fp.spectral.size());
    for (std::size_t i = 0; i < fp.spectral.size(); ++i) {
        CHECK(rt.spectral[i] == doctest::Approx(static_cast<double>(fp.spectral[i])));
    }
    CHECK(rt.meta.at("engine") == "wavelab 0.0.1");
    CHECK(rt.meta.at("date")   == "2026-05-27");
}

TEST_CASE("Fingerprint deterministic serialization (sorted keys)") {
    Fingerprint a;
    a.scalars["c"] = 3.0_r;
    a.scalars["a"] = 1.0_r;
    a.scalars["b"] = 2.0_r;
    a.meta["zz"]   = "z";
    a.meta["aa"]   = "a";

    Fingerprint b;
    b.scalars["b"] = 2.0_r;
    b.scalars["c"] = 3.0_r;
    b.scalars["a"] = 1.0_r;
    b.meta["aa"]   = "a";
    b.meta["zz"]   = "z";

    // Insertion order differs, but serialized output is the same.
    CHECK(fingerprint_to_json(a) == fingerprint_to_json(b));
}

TEST_CASE("Fingerprint handles NaN as null") {
    Fingerprint fp;
    fp.scalars["nan_val"] = static_cast<Real>(std::nan(""));
    auto const text = fingerprint_to_json(fp);
    CHECK(text.find("null") != std::string::npos);
    auto const rt = fingerprint_from_json(text);
    CHECK(std::isnan(static_cast<double>(rt.scalars.at("nan_val"))));
}

// --- Fingerprint v2: multi-probe schema -----------------------------------

TEST_CASE("Fingerprint v2: probes + angular round-trip") {
    Fingerprint fp;
    fp.scene_name = "multiprobe";
    fp.spectral   = {0.1_r, 0.2_r, 0.3_r, 0.4_r, 0.5_r, 0.6_r};
    fp.spectral_freqs = {1.0_r, 2.0_r, 4.0_r, 1.0_r, 2.0_r, 4.0_r};
    fp.angular    = {0.8_r, 1.2_r};
    fp.probes.n_probes = 2;
    fp.probes.n_bands  = 3;
    fp.probes.radius   = 7.5_r;
    fp.probes.per_probe_normalized = true;
    fp.probes.clamped    = 1;
    fp.probes.duplicates = 0;
    fp.probes.center    = {1.0_r, 2.0_r, 3.0_r};
    fp.probes.positions = {8.5_r, 2.0_r, 3.0_r, -6.5_r, 2.0_r, 3.0_r};

    auto const rt = fingerprint_from_json(fingerprint_to_json(fp));

    CHECK(rt.version == 2);
    CHECK(rt.probes.n_probes == 2);
    CHECK(rt.probes.n_bands == 3);
    CHECK(static_cast<double>(rt.probes.radius) == doctest::Approx(7.5));
    CHECK(rt.probes.per_probe_normalized == true);
    CHECK(rt.probes.clamped == 1);
    CHECK(rt.probes.duplicates == 0);
    CHECK(rt.probes.multi());

    REQUIRE(rt.probes.center.size() == 3u);
    CHECK(static_cast<double>(rt.probes.center[1]) == doctest::Approx(2.0));
    REQUIRE(rt.probes.positions.size() == 6u);
    CHECK(static_cast<double>(rt.probes.positions[0]) == doctest::Approx(8.5));
    CHECK(static_cast<double>(rt.probes.positions[3]) == doctest::Approx(-6.5));

    REQUIRE(rt.angular.size() == 2u);
    CHECK(static_cast<double>(rt.angular[0]) == doctest::Approx(0.8));
    CHECK(static_cast<double>(rt.angular[1]) == doctest::Approx(1.2));

    REQUIRE(rt.spectral.size() == fp.spectral.size());
    CHECK(static_cast<double>(rt.spectral[5]) == doctest::Approx(0.6));
}

TEST_CASE("Fingerprint v2: per_probe_normalized false round-trips as false") {
    Fingerprint fp;
    fp.spectral = {1.0_r, 2.0_r};
    fp.probes.n_probes = 1;
    fp.probes.n_bands  = 2;
    fp.probes.per_probe_normalized = false;
    auto const rt = fingerprint_from_json(fingerprint_to_json(fp));
    CHECK(rt.probes.per_probe_normalized == false);
    CHECK_FALSE(rt.probes.multi());
}

TEST_CASE("Fingerprint v1 files still parse (no probes block)") {
    // A verbatim v1 document, as written by the pre-8.3b engine.
    std::string const v1 = R"({
  "wavelab_fingerprint_version": 1,
  "scene_name": "legacy",
  "scalars": {
    "regional_energy": 0.41
  },
  "spectral": [0.1, 0.2, 0.3, 0.4],
  "spectral_freqs": [1, 2, 4, 8],
  "meta": {
    "dim": "3"
  }
})";
    auto const fp = fingerprint_from_json(v1);

    CHECK(fp.version == 1);
    CHECK(fp.scene_name == "legacy");
    REQUIRE(fp.spectral.size() == 4u);
    CHECK(static_cast<double>(fp.scalars.at("regional_energy"))
          == doctest::Approx(0.41));
    // Degenerate single-probe layout inferred, so downstream code that
    // reads probes.n_bands does not see a zero.
    CHECK(fp.probes.n_probes == 1);
    CHECK(fp.probes.n_bands == 4);
    CHECK_FALSE(fp.probes.multi());
    CHECK(fp.angular.empty());
}
