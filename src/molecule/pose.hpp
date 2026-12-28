#pragma once
//
// Positioning of atoms added to an existing scene (§15).
//
// WHY THIS IS A SEPARATE, TESTED UNIT
//
// This logic used to live inline in wavecli and relocated added atoms
// UNCONDITIONALLY: onto --place-at when given, and onto the receptor
// centroid when not. Either way the input's own coordinates were
// discarded, with nothing in the output to record it. For a ligand that
// carries a meaningful position -- a docked pose, or one extracted from
// its own co-crystal -- that position is the result being tested, and
// replacing it keeps only the internal conformation.
//
// Measured on the 1HXB benchmark actives, --place-at moved:
//   saquinavir (1HXB_ROC, native to this receptor)     1.85 A
//   indinavir  (1HSG_MK1, a different PDB entry)      23.81 A
//   XK263      (1HVR_XK2, a different PDB entry)      35.78 A
//
// which shows both sides of it. For the native ligand relocation was a
// small perturbation of a pose that was already right. For the other two
// it was mandatory: they arrive in their own entries' frames, tens of
// angstroms away, so honouring their coordinates would drop them outside
// the pocket entirely. Centering is the correct behaviour there until
// receptors are superposed into a common frame; what was wrong was having
// no alternative, and saying nothing.
//
// Modes:
//   Keep   -- honour the file's coordinates (native or docked pose)
//   Center -- translate the centroid onto a target point
//
// A controlled rotation and/or translation may be applied on top of
// either. That is what a pose-sensitivity experiment varies: same
// molecule, same receptor, only the spatial relationship differs, so
// ligand size, composition and identity cannot explain any difference in
// the response.
//

#include "core/types.hpp"
#include "molecule/atom.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace wavelab {

enum class PoseMode {
    Center,   // translate the centroid onto a target point
    Keep,     // leave the file's own coordinates untouched
};

inline char const* pose_mode_name(PoseMode m) noexcept {
    return m == PoseMode::Keep ? "keep" : "center";
}

struct PoseSpec {
    PoseMode mode = PoseMode::Center;

    // Center mode: where the centroid should land. When target_set is
    // false the caller's fallback (normally the receptor centroid) is
    // used -- which is rarely what anyone wants, hence the reported flag.
    bool   target_set = false;
    Vec<3> target{Real{0}, Real{0}, Real{0}};

    // Perturbation, applied after placement, about the atoms' own
    // centroid so a rotation does not also translate them.
    Real   rotate_deg = Real{0};
    Vec<3> rotate_axis{Real{0}, Real{0}, Real{1}};
    bool   translate_set = false;
    Vec<3> translate{Real{0}, Real{0}, Real{0}};
};

struct PoseResult {
    Real shift_A = Real{0};              // centroid displacement from placement
    bool target_was_centroid = false;    // Center mode with no explicit target
    bool rotated = false;
    bool translated = false;
};

template <int D>
inline Vec<D> atoms_centroid(std::vector<Atom<D>> const& v) noexcept {
    Vec<D> c{};
    for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) c[d] = Real{0};
    if (v.empty()) return c;
    for (auto const& at : v)
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d)
            c[d] += at.pos[d];
    Real const inv = Real{1} / static_cast<Real>(v.size());
    for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) c[d] *= inv;
    return c;
}

// Positions `atoms` according to `spec`. `fallback_target` is used only in
// Center mode when spec.target_set is false. Returns what was done, so the
// caller can record it and warn.
inline PoseResult position_atoms(std::vector<Atom<3>>& atoms,
                                 PoseSpec const& spec,
                                 Vec<3> const& fallback_target) {
    PoseResult out;
    if (atoms.empty()) return out;

    if (spec.mode == PoseMode::Center) {
        Vec<3> const ec = atoms_centroid<3>(atoms);
        Vec<3> target = spec.target;
        if (!spec.target_set) {
            out.target_was_centroid = true;
            target = fallback_target;
        }
        Vec<3> const shift{target[0] - ec[0], target[1] - ec[1],
                           target[2] - ec[2]};
        out.shift_A = std::sqrt(shift[0] * shift[0] + shift[1] * shift[1]
                              + shift[2] * shift[2]);
        for (auto& at : atoms)
            for (std::size_t d = 0; d < 3; ++d) at.pos[d] += shift[d];
    }

    if (spec.rotate_deg != Real{0}) {
        Real const len = std::sqrt(spec.rotate_axis[0] * spec.rotate_axis[0]
                                 + spec.rotate_axis[1] * spec.rotate_axis[1]
                                 + spec.rotate_axis[2] * spec.rotate_axis[2]);
        if (len > Real{0}) {
            Vec<3> const c = atoms_centroid<3>(atoms);
            Real const ux = spec.rotate_axis[0] / len;
            Real const uy = spec.rotate_axis[1] / len;
            Real const uz = spec.rotate_axis[2] / len;
            Real const th = spec.rotate_deg
                * static_cast<Real>(3.14159265358979323846 / 180.0);
            Real const s = std::sin(th);
            Real const co = std::cos(th);
            Real const t1 = Real{1} - co;
            // Rodrigues rotation about the unit axis u through th.
            Real const m[3][3] = {
                {co + ux*ux*t1,   ux*uy*t1 - uz*s, ux*uz*t1 + uy*s},
                {uy*ux*t1 + uz*s, co + uy*uy*t1,   uy*uz*t1 - ux*s},
                {uz*ux*t1 - uy*s, uz*uy*t1 + ux*s, co + uz*uz*t1  }};
            for (auto& at : atoms) {
                Real const x = at.pos[0] - c[0];
                Real const y = at.pos[1] - c[1];
                Real const z = at.pos[2] - c[2];
                at.pos[0] = c[0] + m[0][0]*x + m[0][1]*y + m[0][2]*z;
                at.pos[1] = c[1] + m[1][0]*x + m[1][1]*y + m[1][2]*z;
                at.pos[2] = c[2] + m[2][0]*x + m[2][1]*y + m[2][2]*z;
            }
            out.rotated = true;
        }
    }

    if (spec.translate_set) {
        for (auto& at : atoms)
            for (std::size_t d = 0; d < 3; ++d) at.pos[d] += spec.translate[d];
        out.translated = true;
    }

    return out;
}

} // namespace wavelab
