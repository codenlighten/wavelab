#pragma once
//
// MolecularScene<D>: a collection of Atoms living inside a world-space
// axis-aligned box. The simulation grid is independent (built from
// box_min/box_max + a chosen spacing).
//
// All downstream pipeline pieces (synthetic generators, PDB/SDF parsers,
// density/charge/hydro splatting) produce or consume one of these. This
// is the single data-flow throat between molecule I/O and the engine.
//

#include "core/types.hpp"
#include "molecule/atom.hpp"

#include <vector>

namespace wavelab {

template <int D>
struct MolecularScene {
    std::vector<Atom<D>> atoms;
    Vec<D>               box_min{};   // domain lower corner (world coords)
    Vec<D>               box_max{};   // domain upper corner

    Vec<D> extent() const noexcept {
        Vec<D> e{};
        for (std::size_t i = 0; i < static_cast<std::size_t>(D); ++i) {
            e[i] = box_max[i] - box_min[i];
        }
        return e;
    }
};

// Remove explicit hydrogens (Z == 1); returns how many were dropped.
//
// Why this exists: ligands extracted from PDB co-crystals carry NO
// hydrogens, while PubChem SDF conformers are 45-50% hydrogen by atom
// count (benzene 6/12, glucose 12/24). Splatting both into the same
// density medium compares a heavy-atom-only active against a
// hydrogen-bearing decoy, biasing every active-vs-decoy benchmark in
// favour of whichever side happens to carry H. Dropping H puts all
// inputs on the heavy-atom footing that crystal structures impose.
//
// Box bounds are left alone — callers that care re-derive them after
// filtering (wavecli does).
template <int D>
inline std::size_t drop_hydrogens(MolecularScene<D>& scene) {
    std::size_t const before = scene.atoms.size();
    auto& v = scene.atoms;
    std::size_t keep = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (v[i].element == 1) continue;
        if (keep != i) v[keep] = v[i];
        ++keep;
    }
    v.resize(keep);
    return before - keep;
}

} // namespace wavelab
