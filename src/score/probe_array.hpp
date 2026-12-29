#pragma once
//
// Multi-probe arrays — Fingerprint v2 (overview §22, deferred Phase 8.3b).
//
// WHY THIS EXISTS
// ---------------
// Through Phase 9.4 every wavelab discriminator was derived from a single
// probe cell or from a regional energy sum. Both measure the same physical
// quantity: how much of the wave the ligand *blocks*. That scales with the
// number of atoms sitting in the beam, so a 24-atom non-binder (caffeine)
// out-scores a 9-atom specific binder (benzamidine). The engine measured
// physics, not biology — see bench/RESULTS_PHASE8.md.
//
// An ARRAY of probes distributed over the pocket boundary measures
// something strictly richer: the angular PATTERN of the scattered field.
// Two ligands with identical atom count but different shape and charge
// layout scatter differently in different directions.
//
// The key design constraint: a plain concatenation of per-probe spectra
// would still be dominated by the common mode (every probe dims together
// when a bigger molecule blocks more). So this header also derives
// features that are *invariant under uniform attenuation* by construction:
//
//   * angular_anisotropy  = std(E_p) / mean(E_p)     — scale-free
//   * angular_entropy     = -Σ q_p ln q_p,  q = E/ΣE — scale-free
//   * spectral_centroid_spread                       — color vs direction
//
// Multiplying every E_p by a constant leaves all three exactly unchanged.
// Whatever they measure, it is not "atoms in the way".
//

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace wavelab {

// --- Probe placement -------------------------------------------------------
//
// Deterministic, roughly-uniform placement of `n` points on a sphere
// (D == 3) or circle (D == 2) of radius `radius` about `center`.
//
// 3D uses the Fibonacci / golden-angle spiral: for any n the points are
// near-uniformly spread with no clustering at the poles, and the sequence
// is fully deterministic (no RNG, so fingerprints stay reproducible —
// the Phase 4 determinism test depends on this).

template <int D>
inline std::vector<Vec<D>> probe_positions(Vec<D> center, Real radius,
                                           std::size_t n) {
    std::vector<Vec<D>> out;
    out.reserve(n);
    if (n == 0) return out;

    // pi and the golden angle, evaluated once in double then narrowed.
    Real const pi = static_cast<Real>(3.14159265358979323846);
    Real const golden = static_cast<Real>(
        3.14159265358979323846 * (3.0 - 2.23606797749978969641));  // π(3−√5)

    if constexpr (D == 2) {
        for (std::size_t i = 0; i < n; ++i) {
            Real const t = Real{2} * pi * static_cast<Real>(i)
                         / static_cast<Real>(n);
            out.push_back(Vec<2>{center[0] + radius * std::cos(t),
                                 center[1] + radius * std::sin(t)});
        }
    } else if constexpr (D == 3) {
        for (std::size_t i = 0; i < n; ++i) {
            // z from +1 to -1 at cell centers of the n-interval split.
            Real const z = (n == 1)
                ? Real{0}
                : Real{1} - Real{2} * (static_cast<Real>(i) + Real{0.5})
                                    / static_cast<Real>(n);
            Real const r_xy = std::sqrt(std::fmax(Real{0}, Real{1} - z * z));
            Real const theta = golden * static_cast<Real>(i);
            out.push_back(Vec<3>{center[0] + radius * r_xy * std::cos(theta),
                                 center[1] + radius * r_xy * std::sin(theta),
                                 center[2] + radius * z});
        }
    } else {
        // D == 1: two probes, one either side.
        for (std::size_t i = 0; i < n; ++i) {
            Real const s = (i % 2 == 0) ? Real{1} : Real{-1};
            out.push_back(Vec<1>{center[0] + s * radius});
        }
    }
    return out;
}

// --- Probe-array rotation (WL-INV-002) -------------------------------------
//
// Rotate probe world positions about `center` by `deg` around `axis`.
//
// WHY: the golden-angle layout is fixed in LAB coordinates. When the
// molecule is rotated by R, probe p no longer samples the same point of
// the structure it sampled before -- it samples a different direction
// entirely. Comparing F(RS) to F(S) probe-by-probe therefore mixes two
// effects: the mesh's own anisotropy, and the fact that the measurement
// apparatus did not come along for the ride.
//
// Co-rotating the probes by the SAME R removes the second effect: probe p
// then sits exactly where R maps its old position, so any residual
// difference is attributable to the grid and the sampling, not to the
// layout. This is the control that separates measurement placement from
// discretization.
template <int D>
inline void rotate_probe_positions(std::vector<Vec<D>>& pts, Vec<D> center,
                                   Real deg, Vec<3> axis) {
    if (deg == Real{0}) return;
    double const th = static_cast<double>(deg) * 3.14159265358979323846 / 180.0;
    double const s = std::sin(th), c = std::cos(th), t = 1.0 - c;

    if constexpr (D == 3) {
        double const a0 = static_cast<double>(axis[0]);
        double const a1 = static_cast<double>(axis[1]);
        double const a2 = static_cast<double>(axis[2]);
        double const n = std::sqrt(a0 * a0 + a1 * a1 + a2 * a2);
        if (n == 0.0) return;
        double const ux = a0 / n, uy = a1 / n, uz = a2 / n;
        double const m[3][3] = {
            {c + ux*ux*t,      ux*uy*t - uz*s,  ux*uz*t + uy*s},
            {uy*ux*t + uz*s,   c + uy*uy*t,     uy*uz*t - ux*s},
            {uz*ux*t - uy*s,   uz*uy*t + ux*s,  c + uz*uz*t}};
        for (Vec<3>& p : pts) {
            double const x = static_cast<double>(p[0])
                           - static_cast<double>(center[0]);
            double const y = static_cast<double>(p[1])
                           - static_cast<double>(center[1]);
            double const z = static_cast<double>(p[2])
                           - static_cast<double>(center[2]);
            for (std::size_t d = 0; d < 3; ++d) {
                p[d] = static_cast<Real>(static_cast<double>(center[d])
                       + m[d][0]*x + m[d][1]*y + m[d][2]*z);
            }
        }
    } else if constexpr (D == 2) {
        // Only rotation about z is meaningful in the plane; axis ignored.
        for (Vec<2>& p : pts) {
            double const x = static_cast<double>(p[0])
                           - static_cast<double>(center[0]);
            double const y = static_cast<double>(p[1])
                           - static_cast<double>(center[1]);
            p[0] = static_cast<Real>(static_cast<double>(center[0]) + c*x - s*y);
            p[1] = static_cast<Real>(static_cast<double>(center[1]) + s*x + c*y);
        }
    } else {
        (void)axis;  // D == 1: no rotation exists.
    }
}

// --- Probe array -----------------------------------------------------------
//
// Holds the resolved probe cells and one time series per probe.
//
// Cells are clamped into the grid's interior (never the outermost ring,
// so energy-density stencils at the probe stay valid). `clamped` counts
// how many probes had to move; a nonzero count means the requested radius
// pushed probes outside the domain and the angular sampling is no longer
// uniform — callers should report it rather than silently trusting the
// anisotropy.

template <int D>
struct ProbeArray {
    Vec<D>                         center{};
    Real                           radius = Real{0};
    std::vector<IVec<D>>           cells;    // resolved grid cells
    std::vector<Vec<D>>            world;    // requested world positions
    std::vector<std::vector<Real>> series;   // [probe][step]
    std::size_t                    clamped = 0;
    std::size_t                    duplicates = 0;

    // --- Multilinear sampling (WL-INV-002) --------------------------------
    //
    // Nearest-cell sampling snaps each probe to a grid point up to
    // dx*sqrt(D)/2 away -- 0.74 A at dx = 0.85 in 3D. Two orientations of
    // the same structure therefore get sampled at systematically different
    // offsets from the points they were meant to measure, which shows up as
    // an orientation-dependent difference that has nothing to do with the
    // structure. `interp` reads the field multilinearly at the exact
    // requested position instead, so the sampling error no longer depends
    // on where the probe happened to fall relative to the lattice.
    bool                           interp = false;
    std::vector<IVec<D>>           base;     // floor cell of each probe
    std::vector<Vec<D>>            frac;     // fractional offset in [0,1)

    std::size_t size() const noexcept { return cells.size(); }

    // Append u(probe) for every probe. Call once per FDTD step.
    void record(Field<Real, D> const& u) {
        if (!interp) {
            for (std::size_t p = 0; p < cells.size(); ++p) {
                series[p].push_back(u(cells[p]));
            }
            return;
        }
        for (std::size_t p = 0; p < base.size(); ++p) {
            series[p].push_back(sample_multilinear(u, base[p], frac[p]));
        }
    }

    // Multilinear interpolation over the 2^D corners of the base cell.
    static Real sample_multilinear(Field<Real, D> const& u,
                                   IVec<D> const& b, Vec<D> const& f) {
        Accum acc{0};
        std::size_t const corners = std::size_t{1} << static_cast<std::size_t>(D);
        for (std::size_t m = 0; m < corners; ++m) {
            Accum wgt{1};
            IVec<D> idx = b;
            for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
                bool const hi = ((m >> d) & 1u) != 0u;
                wgt *= hi ? static_cast<Accum>(f[d])
                          : (Accum{1} - static_cast<Accum>(f[d]));
                if (hi) idx[d] = b[d] + 1;
            }
            if (wgt == Accum{0}) continue;
            acc += wgt * static_cast<Accum>(u(idx));
        }
        return static_cast<Real>(acc);
    }
};

// Build a probe array on `grid` around `center` (world coords).
template <int D>
inline ProbeArray<D> make_probe_array(Grid<D> const& grid, Vec<D> center,
                                      Real radius, std::size_t n,
                                      Index steps_hint = 0,
                                      bool interp = false,
                                      Real rotate_deg = Real{0},
                                      Vec<3> rotate_axis = Vec<3>{0, 0, 1},
                                      bool cell_centred = false) {
    ProbeArray<D> pa;
    pa.center = center;
    pa.radius = radius;
    pa.world  = probe_positions<D>(center, radius, n);
    rotate_probe_positions<D>(pa.world, center, rotate_deg, rotate_axis);
    pa.interp = interp;
    pa.cells.reserve(n);

    for (Vec<D> const& w : pa.world) {
        IVec<D> idx{};
        bool moved = false;
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            // The medium is splatted at CELL CENTRES, origin + (i+0.5)*h
            // (see Grid::cell_center and splat_density). Resolving a probe
            // as round((w-origin)/h) therefore places it half a cell off the
            // medium it is supposed to be measuring -- 0.425 A per axis at
            // h = 0.85. cell_centred subtracts that half cell so probe and
            // medium share one lattice.
            double g = static_cast<double>((w[d] - grid.origin[d])
                                           / grid.spacing[d]);
            if (cell_centred) g -= 0.5;
            Index c = static_cast<Index>(std::lround(g));
            // Keep off the outermost ring: central differences need i±1.
            Index const lo = 1;
            Index const hi = grid.shape[d] - 2;
            if (c < lo) { c = lo; moved = true; }
            if (c > hi) { c = hi; moved = true; }
            idx[d] = c;
        }
        if (moved) ++pa.clamped;
        pa.cells.push_back(idx);
    }

    bool const interp_cell_centred = cell_centred;
    if (interp) {
        pa.base.reserve(n);
        pa.frac.reserve(n);
        for (Vec<D> const& w : pa.world) {
            IVec<D> b{};
            Vec<D>  f{};
            for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
                double g = static_cast<double>(
                    (w[d] - grid.origin[d]) / grid.spacing[d]);
                if (interp_cell_centred) g -= 0.5;
                double fl = std::floor(g);
                // Need b[d] and b[d]+1 both off the outermost ring.
                double const lo = 1.0;
                double const hi = static_cast<double>(grid.shape[d] - 3);
                if (fl < lo) { fl = lo; }
                if (fl > hi) { fl = hi; }
                b[d] = static_cast<Index>(fl);
                double t = g - fl;
                if (t < 0.0) t = 0.0;
                if (t > 1.0) t = 1.0;
                f[d] = static_cast<Real>(t);
            }
            pa.base.push_back(b);
            pa.frac.push_back(f);
        }
    }

    // Count probes that collapsed onto an earlier cell — these duplicate a
    // time series and make the array look more isotropic than it is.
    for (std::size_t i = 0; i < pa.cells.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (pa.cells[i] == pa.cells[j]) { ++pa.duplicates; break; }
        }
    }

    pa.series.assign(pa.cells.size(), {});
    if (steps_hint > 0) {
        for (auto& s : pa.series) s.reserve(static_cast<std::size_t>(steps_hint));
    }
    return pa;
}

// --- Angular features ------------------------------------------------------
//
// All take per-probe spectra `bins[p][k]` (length n_probes × n_bands).

// Per-probe total band energy E_p = Σ_k bins[p][k].
inline std::vector<Real> probe_band_energies(
    std::vector<std::vector<Real>> const& bins) {
    std::vector<Real> e;
    e.reserve(bins.size());
    for (auto const& row : bins) {
        Real s = Real{0};
        for (Real v : row) s += v;
        e.push_back(s);
    }
    return e;
}

// Count probes that recorded no energy at all.
//
// This is the single most dangerous failure mode of a probe array: if the
// run is too short for the wavefront to reach the far side of the sphere,
// those probes return all-zero series. The angular features are then
// measuring *how far the wave got*, not how the ligand scattered it — and
// nothing about the numbers themselves looks wrong. Always check this
// before trusting an angular feature.
inline std::size_t count_silent_probes(
    std::vector<Real> const& energies) noexcept {
    std::size_t n = 0;
    for (Real v : energies) {
        if (!(v > Real{0})) ++n;
    }
    return n;
}

// Coefficient of variation of the angular energy distribution:
//     std(E_p) / mean(E_p)
// Invariant under E -> αE. Zero for a perfectly isotropic pattern.
// Returns 0 for fewer than two probes or a zero-mean pattern.
inline Real angular_anisotropy(std::vector<Real> const& energies) noexcept {
    std::size_t const n = energies.size();
    if (n < 2) return Real{0};
    Real mean = Real{0};
    for (Real v : energies) mean += v;
    mean /= static_cast<Real>(n);
    if (!(mean > Real{0})) return Real{0};
    Real var = Real{0};
    for (Real v : energies) {
        Real const d = v - mean;
        var += d * d;
    }
    var /= static_cast<Real>(n);   // population variance
    return std::sqrt(var) / mean;
}

// Shannon entropy (nats) of the normalized angular distribution
// q_p = E_p / Σ E. Maximal (= ln n) for an isotropic pattern, falling
// as scattering concentrates into fewer directions. Invariant under
// E -> αE. Returns 0 when the total is non-positive.
inline Real angular_entropy(std::vector<Real> const& energies) noexcept {
    Real total = Real{0};
    for (Real v : energies) total += (v > Real{0} ? v : Real{0});
    if (!(total > Real{0})) return Real{0};
    Real h = Real{0};
    for (Real v : energies) {
        if (!(v > Real{0})) continue;
        Real const q = v / total;
        h -= q * std::log(q);
    }
    return h;
}

// angular_entropy normalized to [0, 1] by ln(n). 1 == isotropic.
inline Real angular_entropy_normalized(
    std::vector<Real> const& energies) noexcept {
    std::size_t const n = energies.size();
    if (n < 2) return Real{0};
    Real const denom = std::log(static_cast<Real>(n));
    if (!(denom > Real{0})) return Real{0};
    return angular_entropy(energies) / denom;
}

// Spectral centroid of one probe: Σ f_k P_k / Σ P_k.
inline Real spectral_centroid(std::vector<Real> const& power,
                              std::vector<Real> const& freqs) noexcept {
    std::size_t const n = (power.size() < freqs.size()) ? power.size()
                                                        : freqs.size();
    Real num = Real{0};
    Real den = Real{0};
    for (std::size_t k = 0; k < n; ++k) {
        Real const p = (power[k] > Real{0}) ? power[k] : Real{0};
        num += freqs[k] * p;
        den += p;
    }
    if (!(den > Real{0})) return Real{0};
    return num / den;
}

// Standard deviation across probes of each probe's spectral centroid.
// Nonzero only if the ligand reshapes the *color* of the scattered field
// differently in different directions — a pure attenuator leaves every
// probe's centroid identical, so this is zero for "atoms in the way".
inline Real spectral_centroid_spread(
    std::vector<std::vector<Real>> const& bins,
    std::vector<Real> const& freqs) noexcept {
    std::size_t const n = bins.size();
    if (n < 2) return Real{0};
    std::vector<Real> c;
    c.reserve(n);
    for (auto const& row : bins) c.push_back(spectral_centroid(row, freqs));
    Real mean = Real{0};
    for (Real v : c) mean += v;
    mean /= static_cast<Real>(n);
    Real var = Real{0};
    for (Real v : c) {
        Real const d = v - mean;
        var += d * d;
    }
    var /= static_cast<Real>(n);
    return std::sqrt(var);
}

// --- Fingerprint vector assembly ------------------------------------------

// Flatten per-probe spectra into one vector, probe-major:
//   [p0_b0 .. p0_bK-1, p1_b0 .. p1_bK-1, ...]
//
// With `per_probe_normalize`, each probe's block is L2-normalized before
// concatenation. That removes the per-probe magnitude — which is the
// attenuation/atom-count signal — and leaves cosine similarity comparing
// the *shape* of the scattering pattern across directions. Without it,
// cosine on the concatenated vector is dominated by the common mode and
// reproduces the single-probe behaviour.
inline std::vector<Real> flatten_probe_spectra(
    std::vector<std::vector<Real>> const& bins,
    bool per_probe_normalize) {
    std::vector<Real> out;
    if (bins.empty()) return out;
    out.reserve(bins.size() * bins.front().size());
    for (auto const& row : bins) {
        if (per_probe_normalize) {
            Real nrm = Real{0};
            for (Real v : row) nrm += v * v;
            nrm = std::sqrt(nrm);
            if (nrm > Real{0}) {
                for (Real v : row) out.push_back(v / nrm);
            } else {
                for (std::size_t k = 0; k < row.size(); ++k) out.push_back(Real{0});
            }
        } else {
            for (Real v : row) out.push_back(v);
        }
    }
    return out;
}

// The angular contrast vector A_p = E_p / mean(E). Sums to n by
// construction, so uniform attenuation cancels exactly. Useful as a
// compact (length-n) companion to the full n×K spectral vector.
inline std::vector<Real> angular_contrast(
    std::vector<Real> const& energies) {
    std::vector<Real> out;
    std::size_t const n = energies.size();
    out.reserve(n);
    if (n == 0) return out;
    Real mean = Real{0};
    for (Real v : energies) mean += v;
    mean /= static_cast<Real>(n);
    if (!(mean > Real{0})) {
        out.assign(n, Real{0});
        return out;
    }
    for (Real v : energies) out.push_back(v / mean);
    return out;
}

} // namespace wavelab
