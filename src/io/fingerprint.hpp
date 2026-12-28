#pragma once
//
// Fingerprint serialization — a versioned JSON blob describing one
// simulated-light measurement (scene + scores + spectral vector + run
// metadata). Hand-rolled JSON writer/reader to avoid pulling in another
// dependency for what's a flat record.
//
//   {
//     "wavelab_fingerprint_version": 2,
//     "scene":   { ... source/grid/medium config ... },
//     "scalars": { name: value, ... },
//     "spectral": [v0, v1, ..., vN-1],
//     "spectral_freqs": [f0, f1, ..., fN-1],
//     "probes":  { n_probes, n_bands, radius, center, positions, ... },
//     "angular": [a0, ..., a_{n_probes-1}]
//   }
//
// VERSION 2 (Phase 8.3b, multi-probe): `spectral` may hold the
// concatenation of `n_probes` per-probe spectra of `n_bands` bins each,
// laid out probe-major. `probes` describes that layout and where the
// probes sat; `angular` is the per-probe energy contrast vector.
//
// v1 files remain readable: they carry no `probes` block, which is read
// back as the degenerate single-probe layout (n_probes = 1, n_bands =
// spectral.size()). Code that only wants the old behaviour can keep
// ignoring both new members.
//

#include "core/types.hpp"

#include <filesystem>
#include <iosfwd>
#include <string>
#include <unordered_map>
#include <vector>

namespace wavelab {

// Describes a v2 multi-probe `spectral` layout. For a v1 / single-probe
// fingerprint this is the degenerate case n_probes == 1.
struct ProbeLayout {
    Index             n_probes = 1;
    Index             n_bands  = 0;   // bins per probe; 0 == unknown (v1)
    Real              radius   = Real{0};
    std::vector<Real> center;         // D entries, world coords
    std::vector<Real> positions;      // n_probes × D, probe-major
    bool              per_probe_normalized = false;
    Index             clamped    = 0; // probes pushed inside the domain
    Index             duplicates = 0; // probes sharing a cell with an earlier one

    bool multi() const noexcept { return n_probes > 1; }
};

struct Fingerprint {
    static constexpr int kVersion = 2;

    int                                          version = kVersion;
    std::string                                  scene_name;
    std::unordered_map<std::string, Real>        scalars;       // R_E, S_wave, C_φ, H_E, etc.
    std::vector<Real>                            spectral;      // P(ω_k) bins (probe-major if multi)
    std::vector<Real>                            spectral_freqs;
    ProbeLayout                                  probes;        // v2 layout descriptor
    std::vector<Real>                            angular;       // v2 per-probe energy contrast
    std::unordered_map<std::string, std::string> meta;          // free-form (engine version, date)
};

// Serialize / deserialize. Throws std::runtime_error on I/O or parse error.
std::string fingerprint_to_json(Fingerprint const& fp);
Fingerprint fingerprint_from_json(std::string const& text);

void write_fingerprint(Fingerprint const& fp, std::filesystem::path const& path);
Fingerprint read_fingerprint(std::filesystem::path const& path);

// --- CSV export (one row per fingerprint) ----------------------------------
//
// Useful for batch analysis without Python — load with pandas, R, etc.
// Header: scene_name + sorted scalar keys + spectral_0..spectral_N-1.
// `append_fingerprint_csv` opens in append mode and writes a header only
// when the file is new/empty.

std::string fingerprint_csv_header(Fingerprint const& fp);
std::string fingerprint_csv_row(Fingerprint const& fp);

void append_fingerprint_csv(Fingerprint const& fp,
                            std::filesystem::path const& path);

// --- Directory loader ------------------------------------------------------
//
// Read every .fp.json under `dir` (non-recursive). Used by wavecli's
// --prototype flag to build a BinderPrototype from a directory.

std::vector<Fingerprint> load_fingerprints_dir(std::filesystem::path const& dir);

} // namespace wavelab
