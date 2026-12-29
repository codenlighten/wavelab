// wavecli — headless wavelab pipeline runner.
//
//   wavecli --synthetic <kind>    [-o out.fp.json] [options]   (2D only)
//   wavecli --pdb <file.pdb>      [-o out.fp.json] [options]
//   wavecli --sdf <file.sdf>      [-o out.fp.json] [options]
//
// <kind> in: single | dumbbell | pocket | slab     (2D synthetic only)
//
// Common options:
//   --dim {2|3}   simulation dimensionality (default 2)
//   --nx N        grid cells x (default 200)
//   --ny N        grid cells y (default 200)
//   --nz N        grid cells z (default 200; used when --dim 3)
//   --dx F        cell spacing in Å (default 0.5; uniform across axes)
//   --freq F      source frequency (default 2.0)
//   --steps N     FDTD steps (default 400)
//   --probe I,J[,K]   probe cell for spectrum
//                     (default: PAST scatterer if --add-sdf, else nx/4,ny/2)
//   --probes N        multi-probe array of N probes around the pocket
//                     (Fingerprint v2; N=1 keeps single-probe geometry)
//   --probe-radius R  probe sphere/circle radius in Å (default: --region R)
//   --probe-normalize L2-normalize each probe spectrum before concatenating
//   --bands N         spectral bins per probe (default 16)
//   --slice-z Z   z-pos for PDB midplane slice (2D only)
//   --slice-t T   slice thickness in Å (2D only, default 4.0)
//   --pulse       broadband Gaussian-pulse source (recommended for spectral
//                 fingerprinting); default is harmonic
//   --pulse-sigma S  Gaussian pulse sigma_t (default 0.6)
//   --beta-rho B  density-channel refractive-index weight (default 0.3)
//   --beta-q B    polar/charge channel weight (default 0 = off)
//   --beta-h B    hydrophobic channel weight (default 0 = off)
//   --add-sdf F   load additional ligand atoms from SDF and merge (§15)
//   --add-pdb F   load additional atoms from PDB and merge
//   --place-at X,Y,Z  center the added atoms at this world coord
//   --keep-pose       add atoms at their own coords (preserve a docked pose)
//                     (default: primary scene centroid)
//   --include-hetatm  include HETATM records when parsing --pdb
//   --no-hydrogens    drop explicit hydrogens from all inputs (puts SDF
//                     conformers on the heavy-atom footing of PDB ligands)
//   --prototype <dir> compute binder_correlation against avg of .fp.json
//                     fingerprints in this directory
//   --csv <path>      append a CSV row of this fingerprint to <path>
//
// Output: a .fp.json fingerprint with scalar scores and the spectral
// bin vector. Determinism: same args + same input → identical scalars
// to within float-roundoff (OpenMP reduction ordering, see Phase 4 test).

#include "core/field.hpp"
#include "core/grid.hpp"
#include "core/types.hpp"
#include "fdtd/fdtd_cpu_omp.hpp"
#include "fdtd/stability.hpp"
#include "io/fingerprint.hpp"
#include "medium/boundary.hpp"
#include "medium/build_medium.hpp"
#include "medium/medium.hpp"
#include "medium/pml.hpp"
#include "molecule/field_builder.hpp"
#include "molecule/parser_pdb.hpp"
#include "molecule/parser_sdf.hpp"
#include "molecule/pose.hpp"
#include "molecule/scene.hpp"
#include "molecule/slice.hpp"
#include "molecule/synthetic.hpp"
#include "score/calibration.hpp"
#include "score/energy.hpp"
#include "score/entropy.hpp"
#include "score/probe_array.hpp"
#include "score/scattering.hpp"
#include "score/similarity.hpp"
#include "score/spectral.hpp"
#include "source/gaussian_pulse.hpp"
#include "source/harmonic.hpp"

#include <functional>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

using namespace wavelab;
using namespace wavelab::literals;

namespace {

struct Args {
    enum class Mode { Synthetic, Pdb, Sdf, None };
    Mode        mode      = Mode::None;
    std::string subject;                   // kind or path
    std::string output    = "out.fp.json";
    std::string prototype_dir;             // optional: dir of .fp.json
    std::string csv_path;                  // optional: append CSV row

    int         dim       = 2;             // 2 or 3
    Index       nx        = 200;
    Index       ny        = 200;
    Index       nz        = 200;
    Real        dx        = 0.5_r;
    Real        freq      = 2.0_r;
    Index       steps     = 400;
    Index       probe_i   = -1;
    Index       probe_j   = -1;
    Index       probe_k   = -1;            // 3D only
    Real        slice_z   = 0.0_r;
    bool        slice_z_set = false;
    Real        slice_t   = 4.0_r;
    bool        pulse_source = false;
    Real        pulse_sigma_t = 0.6_r;
    Real        beta_rho  = 0.3_r;
    Real        beta_q    = 0.0_r;
    Real        beta_h    = 0.0_r;

    // §15 pocket+ligand support.
    std::string add_sdf_path;
    std::string add_pdb_path;
    bool        place_at_set = false;
    Vec<3>      place_at{0.0_r, 0.0_r, 0.0_r};
    bool        include_hetatm = false;

    // How added atoms are positioned (§15).
    //
    // They used to be ALWAYS recentred -- onto --place-at, or onto the
    // receptor centroid when that was absent -- which silently discarded
    // the input's own position. For a docked pose or a ligand extracted
    // from its own co-crystal, that position IS the result: relocating it
    // keeps only the internal conformation and throws away where the
    // ligand actually sits, with nothing in the output to say so.
    //
    //   Keep   -- honour the file's coordinates (native or docked pose)
    //   Center -- deliberately translate the centroid (cross-entry ligands
    //             that share no frame with this receptor)
    //
    // A controlled perturbation may be applied on top of either, which is
    // what makes pose-sensitivity experiments possible: same molecule,
    // same receptor, only the spatial relationship changes.
    PoseMode    pose_mode = PoseMode::Center;   // default: prior behaviour
    bool        pose_mode_set = false;
    Vec<3>      pose_translate{0.0_r, 0.0_r, 0.0_r};
    bool        pose_translate_set = false;
    Real        pose_rotate_deg = 0.0_r;
    Vec<3>      pose_rotate_axis{0.0_r, 0.0_r, 1.0_r};

    // Drop explicit hydrogens at parse time.
    //
    // Crystal ligands extracted from PDB co-crystals have NO hydrogens;
    // PubChem SDF conformers are 45-50% hydrogen by atom count. Splatting
    // both into the same density field compares a heavy-atom-only active
    // against a hydrogen-bearing decoy, which biases every active-vs-decoy
    // benchmark. --no-hydrogens puts both on the heavy-atom footing the
    // crystal structures impose.
    bool        drop_hydrogens = false;

    // §15 regional R_E (sum energy in a box around the ligand placement
    // instead of over the whole domain — discriminates ligand
    // perturbation from pocket-dominated total energy).
    bool        region_set    = false;
    Vec<3>      region_center{0.0_r, 0.0_r, 0.0_r};
    Real        region_half   = 5.0_r;     // half-width in Å

    // Explicit source placement in world coords. Default is a grid
    // corner (or near-edge for 2D), which is fine for "wave propagates
    // across protein into pocket" geometries. For in-pocket scoring
    // (§15 small-ligand discrimination), placing the source AT the
    // pocket centroid puts the ligand in the source's near-field —
    // ligand chemistry registers immediately and at sharper amplitude.
    bool        source_at_set = false;
    Vec<3>      source_at{0.0_r, 0.0_r, 0.0_r};

    // Phase 8.3b multi-probe (Fingerprint v2). `probes` > 1 switches the
    // spectral vector from one probe cell to an array of probes on a
    // sphere/circle around the pocket, and adds the scale-free angular
    // features. 1 keeps the historical single-probe geometry.
    // Grid placement. By default the grid origin is the scene bounding-box
    // minimum, which puts the pocket wherever the protein's extent happens
    // to put it — often inside the 20-cell PML absorbing layer, where the
    // field is deliberately damped. --grid-center centers the domain on a
    // world coordinate (normally the pocket) so the region of interest and
    // its probe sphere sit in the undamped interior.
    bool        grid_center_set = false;
    Vec<3>      grid_center{0.0_r, 0.0_r, 0.0_r};

    std::size_t probes_n   = 1;
    Real        probe_radius = -1.0_r;   // < 0 → auto (region_half)
    bool        probe_normalize = false; // per-probe L2 before concatenation
    std::size_t bands      = 16;         // spectral bins PER PROBE

    // WL-INV-002 coordinate-representation controls.
    Index       pml_cells  = 20;         // absorbing layer depth, in CELLS
    bool        probe_interp = false;    // multilinear instead of nearest cell
    Real        probe_rotate_deg = 0.0_r;
    Vec<3>      probe_rotate_axis{0.0_r, 0.0_r, 1.0_r};

    // WL-POSE-002 / WL-SPEC-001 instrumentation.
    std::string dump_field_path;     // final u(x) as raw little-endian Real
    std::string dump_probes_path;    // raw probe time series + source signal
    std::string dump_medium_path;    // c(x) as raw Real binary
    bool        grid_center_node = false;  // put --grid-center ON a node and
                                          // make the domain symmetric about it
    bool        cell_centred = false;      // resolve source/probes on the same
                                          // lattice the medium is splatted on
    Real        band_f_min = 0.1_r;        // spectral binning window
    Real        band_f_max = 10.0_r;
};

void print_usage() {
    std::puts("wavecli — wavelab headless pipeline");
    std::puts("Usage:");
    std::puts("  wavecli --synthetic <single|dumbbell|pocket|slab> [options]   (2D only)");
    std::puts("  wavecli --pdb <file.pdb> [options]");
    std::puts("  wavecli --sdf <file.sdf> [options]");
    std::puts("");
    std::puts("Common options:");
    std::puts("  -o <path>        output fingerprint path (default out.fp.json)");
    std::puts("  --dim {2|3}      simulation dimensionality (default 2)");
    std::puts("  --nx N           grid cells x (default 200)");
    std::puts("  --ny N           grid cells y (default 200)");
    std::puts("  --nz N           grid cells z (default 200; used when --dim 3)");
    std::puts("  --dx F           spacing (Å, uniform; default 0.5)");
    std::puts("  --freq F         source frequency (default 2.0)");
    std::puts("  --steps N        FDTD steps (default 400)");
    std::puts("  --probe I,J[,K]  probe cell for spectrum");
    std::puts("  --slice-z Z      z-pos for PDB slice (2D only)");
    std::puts("  --slice-t T      slice thickness (Å, 2D only, default 4.0)");
    std::puts("  --pulse          broadband Gaussian-pulse source");
    std::puts("  --pulse-sigma S  Gaussian pulse sigma_t (default 0.6)");
    std::puts("  --beta-rho B     density-channel weight (default 0.3)");
    std::puts("  --beta-q B       polar/charge channel weight (default 0)");
    std::puts("  --beta-h B       hydrophobic channel weight (default 0)");
    std::puts("  --add-sdf F      load + merge additional ligand atoms (§15)");
    std::puts("  --add-pdb F      load + merge additional atoms from PDB");
    std::puts("  --place-at X,Y,Z center added atoms at world coord");
    std::puts("  --include-hetatm include HETATM records when parsing --pdb");
    std::puts("  --no-hydrogens   drop explicit H atoms from every input.");
    std::puts("  --pose-mode M    keep|center (default center). keep honours the");
    std::puts("                   input's own coordinates -- use it for a native or");
    std::puts("                   docked pose. center recentres the centroid, which");
    std::puts("                   DISCARDS the pose; only for cross-entry ligands.");
    std::puts("  --keep-pose      alias for --pose-mode keep.");
    std::puts("  --pose-translate DX,DY,DZ  shift the added atoms (A) after placing.");
    std::puts("  --pose-rotate    DEG[,AX,AY,AZ]  rotate them about their centroid");
    std::puts("                   (default axis Z). For pose-sensitivity tests.");
    std::puts("                   PDB crystal ligands have no H; SDF conformers");
    std::puts("                   are ~half H. Use this to compare them fairly.");
    std::puts("  --region X,Y,Z,R world-coord center + half-width (Å) for");
    std::puts("                   regional_energy (§15 regional R_E).");
    std::puts("                   Auto-derived from placement when --add-sdf is");
    std::puts("                   given (defaults to half-width 5 Å around place_at).");
    std::puts("  --source-at X,Y,Z place the source at this world coord");
    std::puts("                    (default: grid corner). In-pocket source mode");
    std::puts("                    puts the ligand in the source's near-field.");
    std::puts("  --grid-center X,Y,Z  center the grid on this world coord");
    std::puts("                   (default: scene bbox min as origin). Use the");
    std::puts("                   pocket center to keep the region of interest");
    std::puts("                   out of the PML absorbing layer.");
    std::puts("  --probes N       multi-probe array: N probes on a sphere");
    std::puts("                   (3D) / circle (2D) around the pocket center.");
    std::puts("                   N=1 (default) keeps the single-probe geometry.");
    std::puts("  --probe-radius R probe sphere radius in Å (default: --region R)");
    std::puts("  --probe-normalize  L2-normalize each probe's spectrum before");
    std::puts("                   concatenation, so prototype cosine compares");
    std::puts("                   scattering PATTERN rather than magnitude.");
    std::puts("  --bands N        spectral bins per probe (default 16)");
    std::puts("  --pml-cells N    absorbing layer depth in cells (default 20).");
    std::puts("                   Physical depth is N*dx, so hold N*dx fixed");
    std::puts("                   when comparing across --dx.");
    std::puts("  --probe-interp   sample probes multilinearly at their exact");
    std::puts("                   world position instead of the nearest cell.");
    std::puts("  --band-range FMIN,FMAX  log-spaced band window in frequency");
    std::puts("                   (default 0.1,10). The default is fixed while");
    std::puts("                   the temporal Nyquist 1/(2*dt) moves with dx,");
    std::puts("                   so bands above it are structurally zero, and");
    std::puts("                   any source below FMIN is invisible.");
    std::puts("  --cell-centred   resolve the source and probes at CELL");
    std::puts("                   CENTRES, the same lattice the medium is");
    std::puts("                   splatted on. Without it they are resolved at");
    std::puts("                   nodes and sit half a cell off the medium.");
    std::puts("  --grid-center-node  place --grid-center exactly on a grid");
    std::puts("                   node AND make the domain symmetric about it.");
    std::puts("                   Requires an odd --nx/--ny/--nz. The default");
    std::puts("                   origin cannot do both at once, which breaks");
    std::puts("                   exact 90/180 lattice symmetry.");
    std::puts("  --dump-medium F  write c(x) as raw Real binary, to test whether");
    std::puts("                   atom splatting is rotation-equivariant on its");
    std::puts("                   own, separately from wave propagation.");
    std::puts("  --dump-field F   write the final u(x) as raw Real binary, for");
    std::puts("                   direct field-equivariance tests.");
    std::puts("  --dump-probes F  write raw probe time series and the injected");
    std::puts("                   source signal, so alternative fingerprints can");
    std::puts("                   be derived without rerunning the simulation.");
    std::puts("  --probe-rotate DEG[,AX,AY,AZ]  rotate the probe array about");
    std::puts("                   the focus point (default axis z). Use to");
    std::puts("                   co-rotate probes with a rotated structure.");
    std::puts("  --prototype <dir> compute binder_correlation vs prototype");
    std::puts("  --csv <path>     append CSV row to <path>");
}

// --- Parsing ---------------------------------------------------------------

bool parse_probe(char const* v, Args& a) {
    // Accepts "I,J" or "I,J,K". Sets probe_i/j/(k).
    char const* c1 = std::strchr(v, ',');
    if (!c1) return false;
    a.probe_i = std::atoll(std::string(v, c1).c_str());
    char const* c2 = std::strchr(c1 + 1, ',');
    if (!c2) {
        a.probe_j = std::atoll(c1 + 1);
        a.probe_k = -1;
    } else {
        a.probe_j = std::atoll(std::string(c1 + 1, c2).c_str());
        a.probe_k = std::atoll(c2 + 1);
    }
    return true;
}

std::optional<Args> parse_args(int argc, char** argv) {
    Args a;
    for (int i = 1; i < argc; ++i) {
        std::string_view s{argv[i]};
        auto need = [&](char const* name) -> char const* {
            if (i + 1 >= argc) { std::fprintf(stderr, "missing value for %s\n", name); std::exit(2); }
            return argv[++i];
        };
        if (s == "-h" || s == "--help") { print_usage(); return std::nullopt; }
        else if (s == "--synthetic") { a.mode = Args::Mode::Synthetic; a.subject = need("--synthetic"); }
        else if (s == "--pdb")       { a.mode = Args::Mode::Pdb;       a.subject = need("--pdb"); }
        else if (s == "--sdf")       { a.mode = Args::Mode::Sdf;       a.subject = need("--sdf"); }
        else if (s == "-o")          { a.output = need("-o"); }
        else if (s == "--dim")       { a.dim = std::atoi(need("--dim")); }
        else if (s == "--nx")        { a.nx = std::atoll(need("--nx")); }
        else if (s == "--ny")        { a.ny = std::atoll(need("--ny")); }
        else if (s == "--nz")        { a.nz = std::atoll(need("--nz")); }
        else if (s == "--dx")        { a.dx = static_cast<Real>(std::atof(need("--dx"))); }
        else if (s == "--freq")      { a.freq = static_cast<Real>(std::atof(need("--freq"))); }
        else if (s == "--steps")     { a.steps = std::atoll(need("--steps")); }
        else if (s == "--probe")     {
            if (!parse_probe(need("--probe"), a)) {
                std::fprintf(stderr, "--probe expects I,J or I,J,K\n");
                std::exit(2);
            }
        }
        else if (s == "--slice-z")   { a.slice_z = static_cast<Real>(std::atof(need("--slice-z"))); a.slice_z_set = true; }
        else if (s == "--slice-t")   { a.slice_t = static_cast<Real>(std::atof(need("--slice-t"))); }
        else if (s == "--grid-center") {
            char const* v = need("--grid-center");
            // Parse as double and narrow: "%g" writes a float, which is
            // undefined behaviour when Real is double (WAVELAB_DOUBLE_PRECISION).
            double px, py, pz;
            if (std::sscanf(v, "%lf,%lf,%lf", &px, &py, &pz) != 3) {
                std::fprintf(stderr, "--grid-center expects X,Y,Z (got %s)\n", v);
                std::exit(2);
            }
            a.grid_center = Vec<3>{static_cast<Real>(px), static_cast<Real>(py), static_cast<Real>(pz)};
            a.grid_center_set = true;
        }
        else if (s == "--probes") {
            long long const v = std::atoll(need("--probes"));
            if (v < 1) { std::fprintf(stderr, "--probes must be >= 1\n"); std::exit(2); }
            a.probes_n = static_cast<std::size_t>(v);
        }
        else if (s == "--probe-radius") { a.probe_radius = static_cast<Real>(std::atof(need("--probe-radius"))); }
        else if (s == "--probe-normalize") { a.probe_normalize = true; }
        else if (s == "--pml-cells") {
            long long const v = std::atoll(need("--pml-cells"));
            if (v < 0) { std::fprintf(stderr, "--pml-cells must be >= 0\n"); std::exit(2); }
            a.pml_cells = static_cast<Index>(v);
        }
        else if (s == "--probe-interp") { a.probe_interp = true; }
        else if (s == "--grid-center-node") { a.grid_center_node = true; }
        else if (s == "--cell-centred") { a.cell_centred = true; }
        else if (s == "--band-range") {
            char const* v = need("--band-range");
            double lo = 0.0, hi = 0.0;
            if (std::sscanf(v, "%lf,%lf", &lo, &hi) != 2 || lo <= 0.0 || hi <= lo) {
                std::fprintf(stderr,
                    "--band-range wants FMIN,FMAX with 0 < FMIN < FMAX\n");
                std::exit(2);
            }
            a.band_f_min = static_cast<Real>(lo);
            a.band_f_max = static_cast<Real>(hi);
        }
        else if (s == "--dump-field")  { a.dump_field_path  = need("--dump-field"); }
        else if (s == "--dump-medium") { a.dump_medium_path = need("--dump-medium"); }
        else if (s == "--dump-probes") { a.dump_probes_path = need("--dump-probes"); }
        else if (s == "--probe-rotate") {
            char const* v = need("--probe-rotate");
            double deg = 0.0, ax = 0.0, ay = 0.0, az = 1.0;
            int const got = std::sscanf(v, "%lf,%lf,%lf,%lf", &deg, &ax, &ay, &az);
            if (got != 1 && got != 4) {
                std::fprintf(stderr,
                    "--probe-rotate wants DEG or DEG,AX,AY,AZ\n");
                std::exit(2);
            }
            if (got == 1) { ax = 0.0; ay = 0.0; az = 1.0; }
            if (ax == 0.0 && ay == 0.0 && az == 0.0) {
                std::fprintf(stderr, "--probe-rotate axis must be nonzero\n");
                std::exit(2);
            }
            a.probe_rotate_deg = static_cast<Real>(deg);
            a.probe_rotate_axis = Vec<3>{static_cast<Real>(ax),
                                         static_cast<Real>(ay),
                                         static_cast<Real>(az)};
        }
        else if (s == "--bands") {
            long long const v = std::atoll(need("--bands"));
            if (v < 1) { std::fprintf(stderr, "--bands must be >= 1\n"); std::exit(2); }
            a.bands = static_cast<std::size_t>(v);
        }
        else if (s == "--prototype") { a.prototype_dir = need("--prototype"); }
        else if (s == "--csv")       { a.csv_path = need("--csv"); }
        else if (s == "--pulse")     { a.pulse_source = true; }
        else if (s == "--pulse-sigma") { a.pulse_sigma_t = static_cast<Real>(std::atof(need("--pulse-sigma"))); }
        else if (s == "--beta-rho")  { a.beta_rho = static_cast<Real>(std::atof(need("--beta-rho"))); }
        else if (s == "--beta-q")    { a.beta_q   = static_cast<Real>(std::atof(need("--beta-q"))); }
        else if (s == "--beta-h")    { a.beta_h   = static_cast<Real>(std::atof(need("--beta-h"))); }
        else if (s == "--add-sdf")   { a.add_sdf_path = need("--add-sdf"); }
        else if (s == "--add-pdb")   { a.add_pdb_path = need("--add-pdb"); }
        else if (s == "--include-hetatm") { a.include_hetatm = true; }
        else if (s == "--no-hydrogens")   { a.drop_hydrogens = true; }
        else if (s == "--keep-pose")      { a.pose_mode = PoseMode::Keep;
                                            a.pose_mode_set = true; }
        else if (s == "--pose-mode") {
            char const* v = need("--pose-mode");
            std::string const m{v};
            if (m == "keep")        a.pose_mode = PoseMode::Keep;
            else if (m == "center") a.pose_mode = PoseMode::Center;
            else {
                std::fprintf(stderr,
                    "--pose-mode expects keep|center (got %s)\n", v);
                std::exit(2);
            }
            a.pose_mode_set = true;
        }
        else if (s == "--pose-translate") {
            char const* v = need("--pose-translate");
            double px, py, pz;
            if (std::sscanf(v, "%lf,%lf,%lf", &px, &py, &pz) != 3) {
                std::fprintf(stderr,
                    "--pose-translate expects DX,DY,DZ (got %s)\n", v);
                std::exit(2);
            }
            a.pose_translate = Vec<3>{static_cast<Real>(px),
                                      static_cast<Real>(py),
                                      static_cast<Real>(pz)};
            a.pose_translate_set = true;
        }
        else if (s == "--pose-rotate") {
            char const* v = need("--pose-rotate");
            double deg, ax = 0.0, ay = 0.0, az = 1.0;
            int const got = std::sscanf(v, "%lf,%lf,%lf,%lf",
                                        &deg, &ax, &ay, &az);
            if (got != 1 && got != 4) {
                std::fprintf(stderr,
                    "--pose-rotate expects DEG or DEG,AX,AY,AZ (got %s)\n", v);
                std::exit(2);
            }
            a.pose_rotate_deg  = static_cast<Real>(deg);
            a.pose_rotate_axis = Vec<3>{static_cast<Real>(ax),
                                        static_cast<Real>(ay),
                                        static_cast<Real>(az)};
        }
        else if (s == "--place-at")  {
            char const* v = need("--place-at");
            // Parse as double and narrow: see --grid-center above.
            double px, py, pz;
            if (std::sscanf(v, "%lf,%lf,%lf", &px, &py, &pz) != 3) {
                std::fprintf(stderr, "--place-at expects X,Y,Z (got %s)\n", v);
                std::exit(2);
            }
            a.place_at = Vec<3>{static_cast<Real>(px), static_cast<Real>(py), static_cast<Real>(pz)};
            a.place_at_set = true;
        }
        else if (s == "--region")    {
            char const* v = need("--region");
            // Parse as double and narrow: see --grid-center above.
            double px, py, pz, pr;
            if (std::sscanf(v, "%lf,%lf,%lf,%lf", &px, &py, &pz, &pr) != 4) {
                std::fprintf(stderr, "--region expects X,Y,Z,R (got %s)\n", v);
                std::exit(2);
            }
            a.region_center = Vec<3>{static_cast<Real>(px), static_cast<Real>(py), static_cast<Real>(pz)};
            a.region_half   = static_cast<Real>(pr);
            a.region_set    = true;
        }
        else if (s == "--source-at") {
            char const* v = need("--source-at");
            // Parse as double and narrow: see --grid-center above.
            double px, py, pz;
            if (std::sscanf(v, "%lf,%lf,%lf", &px, &py, &pz) != 3) {
                std::fprintf(stderr, "--source-at expects X,Y,Z (got %s)\n", v);
                std::exit(2);
            }
            a.source_at = Vec<3>{static_cast<Real>(px), static_cast<Real>(py), static_cast<Real>(pz)};
            a.source_at_set = true;
        }
        else { std::fprintf(stderr, "unknown arg: %.*s\n", static_cast<int>(s.size()), s.data()); std::exit(2); }
    }
    if (a.mode == Args::Mode::None) {
        print_usage();
        std::fprintf(stderr, "\nerror: --synthetic, --pdb, or --sdf required\n");
        return std::nullopt;
    }
    if (a.dim != 2 && a.dim != 3) {
        std::fprintf(stderr, "error: --dim must be 2 or 3 (got %d)\n", a.dim);
        return std::nullopt;
    }
    return a;
}

// --- Synthetic (2D-only) ---------------------------------------------------

MolecularScene<2> build_synthetic_2d(Args const& a) {
    Real const box_x = static_cast<Real>(a.nx) * a.dx;
    Real const box_y = static_cast<Real>(a.ny) * a.dx;
    Vec<2> bmin{0.0_r, 0.0_r};
    Vec<2> bmax{box_x, box_y};
    Vec<2> center{0.5_r * box_x, 0.5_r * box_y};
    Real const sigma = 2.0_r;

    if (a.subject == "single")   return single_atom_2d(center, sigma, bmin, bmax);
    if (a.subject == "dumbbell") return dumbbell_2d(
        Vec<2>{center[0] - 3.0_r, center[1]},
        Vec<2>{center[0] + 3.0_r, center[1]},
        sigma, bmin, bmax);
    if (a.subject == "pocket")   return pocket_arc_2d(
        center, /*R=*/5.0_r, sigma, /*count=*/24,
        /*opening_dir=*/0.0_r, /*opening_rad=*/1.0_r, bmin, bmax);
    if (a.subject == "slab")     return slab_atoms_2d(
        center[0] - 1.0_r, center[0] + 1.0_r,
        /*spacing=*/1.5_r, sigma, bmin, bmax);
    std::fprintf(stderr, "unknown synthetic kind: %s\n", a.subject.c_str());
    std::exit(2);
}

// --- 3D scene loading: --pdb / --sdf primary + optional --add-sdf/--add-pdb ---

// Scene plus the provenance a result file should carry about how it was
// assembled -- currently how far the added atoms were moved, which is the
// difference between honouring a docked pose and silently replacing it.
struct SceneBuild3d {
    MolecularScene<3> scene;
    Real              pose_shift_A = Real{0};
};

SceneBuild3d build_scene_3d(Args const& a) {
    MolecularScene<3> scene3d;
    if (a.mode == Args::Mode::Pdb) {
        PdbParseOptions opts;
        opts.include_hetatm = a.include_hetatm;
        auto r3 = parse_pdb_file(a.subject, opts);
        if (r3.scene.atoms.empty()) {
            std::fprintf(stderr, "no atoms parsed from %s\n", a.subject.c_str());
            std::exit(2);
        }
        if (a.drop_hydrogens) drop_hydrogens<3>(r3.scene);
        scene3d = std::move(r3.scene);
    } else if (a.mode == Args::Mode::Sdf) {
        auto r3 = parse_sdf_file(a.subject);
        if (r3.scene.atoms.empty()) {
            std::fprintf(stderr, "no atoms parsed from %s\n", a.subject.c_str());
            std::exit(2);
        }
        if (a.drop_hydrogens) drop_hydrogens<3>(r3.scene);
        scene3d = std::move(r3.scene);
    }

    // Contradictory placement instructions: --place-at names a point to
    // move the atoms to, --pose-mode keep says not to move them. Refusing
    // is better than silently honouring one. --place-at also acts as the
    // focus fallback, so the message points at --region for that job.
    if (a.pose_mode == PoseMode::Keep && a.place_at_set) {
        std::fprintf(stderr,
            "--pose-mode keep conflicts with --place-at: one says keep the "
            "input's coordinates, the other says move them. Drop --place-at, "
            "and use --region X,Y,Z,R to set the focus point.\n");
        std::exit(2);
    }

    // Append secondary atom set(s) (§15), recording how far they moved.
    //
    // Relocation used to be unconditional and silent: with --place-at the
    // atoms went there, and WITHOUT it they went to the receptor centroid,
    // which for a protein is buried in the core rather than in any pocket.
    // Either way the input's own coordinates were discarded, so a docked
    // pose or a ligand taken from its own co-crystal contributed only its
    // internal conformation -- the pose itself was thrown away with no
    // indication. --keep-pose preserves it, and every relocation now
    // reports its displacement.
    Real pose_shift_A = Real{0};
    auto append_extra = [&](MolecularScene<3>& extra) {
        if (extra.atoms.empty()) return;

        PoseSpec spec;
        spec.mode          = a.pose_mode;
        spec.target_set    = a.place_at_set;
        spec.target        = a.place_at;
        spec.rotate_deg    = a.pose_rotate_deg;
        spec.rotate_axis   = a.pose_rotate_axis;
        spec.translate_set = a.pose_translate_set;
        spec.translate     = a.pose_translate;

        Vec<3> const fallback = scene3d.atoms.empty()
            ? atoms_centroid<3>(extra.atoms)
            : atoms_centroid<3>(scene3d.atoms);

        PoseResult const r = position_atoms(extra.atoms, spec, fallback);
        pose_shift_A = r.shift_A;

        // 1 A is well past rounding: a real pose is being replaced.
        if (r.shift_A > Real{1}) {
            std::fprintf(stderr,
                "warning: added atoms moved %.2f A onto %s -- any docked or "
                "crystallographic pose in the input is discarded, only its "
                "internal conformation is kept. Use --pose-mode keep to "
                "honour the file's own coordinates.\n",
                static_cast<double>(r.shift_A),
                r.target_was_centroid
                    ? "the receptor centroid (no --place-at given)"
                    : "--place-at");
        }

        scene3d.atoms.insert(scene3d.atoms.end(),
                             extra.atoms.begin(), extra.atoms.end());
    };
    if (!a.add_sdf_path.empty()) {
        auto r = parse_sdf_file(a.add_sdf_path);
        if (a.drop_hydrogens) drop_hydrogens<3>(r.scene);
        append_extra(r.scene);
    }
    if (!a.add_pdb_path.empty()) {
        PdbParseOptions opts;
        opts.include_hetatm = a.include_hetatm;
        auto r = parse_pdb_file(a.add_pdb_path, opts);
        if (a.drop_hydrogens) drop_hydrogens<3>(r.scene);
        append_extra(r.scene);
    }

    // Re-derive box around all atoms with a 5Å pad.
    if (!scene3d.atoms.empty()) {
        Vec<3> mn = scene3d.atoms.front().pos;
        Vec<3> mx = mn;
        for (auto const& at : scene3d.atoms) {
            for (std::size_t d = 0; d < 3; ++d) {
                if (at.pos[d] < mn[d]) mn[d] = at.pos[d];
                if (at.pos[d] > mx[d]) mx[d] = at.pos[d];
            }
        }
        Real const pad = 5.0_r;
        for (std::size_t d = 0; d < 3; ++d) {
            scene3d.box_min[d] = mn[d] - pad;
            scene3d.box_max[d] = mx[d] + pad;
        }
    }
    return SceneBuild3d{std::move(scene3d), pose_shift_A};
}

// --- D-specific helpers ---------------------------------------------------

template <int D>
Grid<D> make_grid(Args const& a, Vec<D> origin) {
    if constexpr (D == 2) {
        return Grid<2>{IVec<2>{a.nx, a.ny}, Vec<2>{a.dx, a.dx}, origin};
    } else {
        return Grid<3>{IVec<3>{a.nx, a.ny, a.nz},
                       Vec<3>{a.dx, a.dx, a.dx}, origin};
    }
}

template <int D>
IVec<D> default_source_loc(Args const& a) {
    // 2D: source on left edge, mid-y.
    // 3D: source in a grid CORNER, well outside the protein bbox.
    if constexpr (D == 2) return IVec<2>{Index{25}, a.ny / 2};
    else                  return IVec<3>{Index{25}, Index{25}, Index{25}};
}

// Resolve source cell from --source-at (world coords) if given, else
// fall back to default_source_loc. Used by run_pipeline<D>.
template <int D>
IVec<D> resolve_source(Args const& a, Grid<D> const& grid) {
    if (!a.source_at_set) return default_source_loc<D>(a);
    IVec<D> idx{};
    for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
        Real g = (a.source_at[d] - grid.origin[d]) / grid.spacing[d];
        if (a.cell_centred) g -= 0.5_r;
        Index c = static_cast<Index>(std::round(g));
        if (c < 0) c = 0;
        if (c >= grid.shape[d]) c = grid.shape[d] - 1;
        idx[d] = c;
    }
    return idx;
}

template <int D>
IVec<D> default_probe_loc(Args const& a) {
    // If user added a ligand, probe at scene mid (closer to placement).
    // Otherwise probe past the scatterer (3*nx/4).
    bool const has_ligand = !a.add_sdf_path.empty() || !a.add_pdb_path.empty();
    Index const px = has_ligand ? a.nx / 2 : 3 * a.nx / 4;
    if constexpr (D == 2) return IVec<2>{px, a.ny / 2};
    else                  return IVec<3>{px, a.ny / 2, a.nz / 2};
}

template <int D>
IVec<D> resolve_probe(Args const& a) {
    if (a.probe_i < 0 && a.probe_j < 0) return default_probe_loc<D>(a);
    if constexpr (D == 2) {
        return IVec<2>{
            a.probe_i < 0 ? a.nx / 2 : a.probe_i,
            a.probe_j < 0 ? a.ny / 2 : a.probe_j
        };
    } else {
        return IVec<3>{
            a.probe_i < 0 ? a.nx / 2 : a.probe_i,
            a.probe_j < 0 ? a.ny / 2 : a.probe_j,
            a.probe_k < 0 ? a.nz / 2 : a.probe_k
        };
    }
}

// Resolve the "focus" point in world coords — the pocket center that both
// regional energy and the multi-probe array are organized around.
//
// Priority: --region center, else --place-at, else the scene centroid.
// Previously this lived inline in the regional-energy block and was typed
// Vec<3> even for D == 2; hoisting it keeps the probe array and the region
// provably centered on the same point.
template <int D>
Vec<D> resolve_focus_center(Args const& a, MolecularScene<D> const& scene) {
    Vec<D> rc{};
    if (a.region_set) {
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d)
            rc[d] = a.region_center[d];
        return rc;
    }
    if (a.place_at_set) {
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d)
            rc[d] = a.place_at[d];
        return rc;
    }
    if (!scene.atoms.empty()) {
        for (auto const& at : scene.atoms)
            for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d)
                rc[d] += at.pos[d];
        Real const inv = Real{1} / static_cast<Real>(scene.atoms.size());
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) rc[d] *= inv;
    }
    return rc;
}

// --- Pipeline body, templated on D ---------------------------------------

template <int D>
int run_pipeline(Args const& a, MolecularScene<D> scene,
                 Real pose_shift_A = Real{0}) {
    if (scene.atoms.empty()) {
        std::fprintf(stderr, "scene has no atoms\n");
        return 2;
    }

    // Grid origin: bbox min by default, or placed so that --grid-center
    // sits at the middle of the domain.
    Vec<D> origin = scene.box_min;
    if (a.grid_center_set) {
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            Index const n = (d == 0) ? a.nx : (d == 1) ? a.ny : a.nz;
            if (a.grid_center_node) {
                // Centre lands on node floor(n/2) and, for odd n, the cell
                // offsets run -(n-1)/2 .. +(n-1)/2 -- exactly symmetric. The
                // default below puts the centre on a node only for even n,
                // and then the offsets run -n/2 .. n/2-1, asymmetric by one
                // cell, so a 90/180 degree rotation about the centre is NOT
                // a symmetry of the discrete domain.
                origin[d] = a.grid_center[d]
                          - static_cast<Real>(n / 2) * a.dx;
            } else {
                origin[d] = a.grid_center[d]
                          - 0.5_r * static_cast<Real>(n) * a.dx;
            }
        }
        if (a.grid_center_node) {
            bool odd = true;
            for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
                Index const n = (d == 0) ? a.nx : (d == 1) ? a.ny : a.nz;
                if (n % 2 == 0) odd = false;
            }
            if (!odd) {
                std::fprintf(stderr,
                    "warning: --grid-center-node with an EVEN grid size still "
                    "leaves the domain asymmetric about the centre by one "
                    "cell; use an odd --nx/--ny/--nz for exact 90/180 degree "
                    "lattice symmetry.\n");
            }
        }
    }
    Grid<D> grid = make_grid<D>(a, origin);
    Real const c0 = 1.0_r;

    // Splat density + optional charge / hydrophobicity fields, assemble n(x).
    Field<Real, D> rho(grid, 0.0_r);
    splat_density(rho, scene);

    std::unique_ptr<Field<Real, D>> charge_field;
    std::unique_ptr<Field<Real, D>> hydro_field;
    if (a.beta_q != Real{0}) {
        charge_field = std::make_unique<Field<Real, D>>(grid, 0.0_r);
        splat_charge(*charge_field, scene);
    }
    if (a.beta_h != Real{0}) {
        hydro_field = std::make_unique<Field<Real, D>>(grid, 0.0_r);
        splat_hydro(*hydro_field, scene);
    }

    auto medium = Medium<D>::uniform(grid, c0);
    MediumWeights w;
    w.beta_rho = a.beta_rho;
    w.beta_q   = a.beta_q;
    w.beta_h   = a.beta_h;
    build_medium_from_fields<D>(medium, &rho,
                                charge_field.get(), hydro_field.get(),
                                c0, w);
    Index const pml_cells = a.pml_cells;
    apply_pml(medium, PmlSpec{pml_cells, /*alpha_max_factor=*/2.0_r,
                              /*polynomial_order=*/3});

    if (!a.dump_medium_path.empty()) {
        std::FILE* f = std::fopen(a.dump_medium_path.c_str(), "wb");
        if (!f) {
            std::fprintf(stderr, "cannot open --dump-medium path '%s'\n",
                         a.dump_medium_path.c_str());
            return 1;
        }
        char const magic[8] = {'W','L','F','I','E','L','D','1'};
        std::fwrite(magic, 1, 8, f);
        std::uint32_t const rb = static_cast<std::uint32_t>(sizeof(Real));
        std::uint32_t const dd = static_cast<std::uint32_t>(D);
        std::fwrite(&rb, sizeof rb, 1, f);
        std::fwrite(&dd, sizeof dd, 1, f);
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            std::uint32_t const n = static_cast<std::uint32_t>(grid.shape[d]);
            std::fwrite(&n, sizeof n, 1, f);
        }
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            double const o = static_cast<double>(grid.origin[d]);
            std::fwrite(&o, sizeof o, 1, f);
        }
        double const h = static_cast<double>(a.dx);
        std::fwrite(&h, sizeof h, 1, f);
        std::fwrite(medium.c.data(), sizeof(Real),
                    static_cast<std::size_t>(medium.c.size()), f);
        std::fclose(f);
    }

    // --- Local wave-speed statistics (WL-POSE-002) ------------------------
    //
    // Points per wavelength is NOT a property of the background medium. The
    // synthetic molecular medium slows the wave: n(x) = n0 + beta_rho*rho,
    // clipped at n_max, and c(x) = c0/n(x). So the LOCAL resolution is
    //
    //     N_lambda(x) = c(x) / (f * dx)
    //
    // and the figure that matters is its minimum over the region the wave
    // actually has to resolve -- not c0/(f*dx). Quoting the background
    // number alone overstates the resolution by exactly n_max in the worst
    // case. Measured here over the interior, excluding the absorbing layer,
    // where no measurement is taken anyway.
    double c_min_i = 1e300, c_max_i = -1e300, c_sum_i = 0.0;
    std::size_t c_n_i = 0;
    std::vector<double> c_samples;
    {
        auto const& cf = medium.c;
        IVec<D> idx{};
        std::function<void(std::size_t)> walk = [&](std::size_t d) {
            if (d == static_cast<std::size_t>(D)) {
                double const v = static_cast<double>(cf(idx));
                if (v < c_min_i) c_min_i = v;
                if (v > c_max_i) c_max_i = v;
                c_sum_i += v;
                ++c_n_i;
                c_samples.push_back(v);
                return;
            }
            for (Index i = pml_cells; i <= grid.shape[d] - 1 - pml_cells; ++i) {
                idx[d] = i;
                walk(d + 1);
            }
        };
        walk(0);
        std::sort(c_samples.begin(), c_samples.end());
    }

    Real const dt = 0.4_r * cfl_dt_max<D>(grid, c0);
    FdtdCpuOmp<D> sim(grid, std::move(medium), dt);
    sim.set_boundary(make_dirichlet<D>());

    IVec<D> src = resolve_source<D>(a, grid);
    std::shared_ptr<Source<D>> src_obj;
    if (a.pulse_source) {
        src_obj = std::make_shared<GaussianPulse<D>>(
            src, /*amp=*/5.0_r, a.freq,
            /*t0=*/3.0_r * a.pulse_sigma_t, a.pulse_sigma_t);
    } else {
        src_obj = std::make_shared<HarmonicSource<D>>(
            src, /*amp=*/1.0_r, a.freq);
    }
    sim.add_source(src_obj);

    // Focus point shared by the probe array and the regional energy box.
    Vec<D> const focus = resolve_focus_center<D>(a, scene);

    // Probe geometry. Single probe (default) keeps the historical cell;
    // --probes N > 1 builds an array on a sphere/circle about `focus`.
    bool const multi = a.probes_n > 1;
    Real const probe_r = (a.probe_radius >= Real{0}) ? a.probe_radius
                                                     : a.region_half;
    IVec<D> probe = resolve_probe<D>(a);
    std::vector<Real> series;
    ProbeArray<D> probe_array;
    if (multi) {
        probe_array = make_probe_array<D>(grid, focus, probe_r, a.probes_n,
                                          a.steps, a.probe_interp,
                                          a.probe_rotate_deg,
                                          a.probe_rotate_axis,
                                          a.cell_centred);
    } else {
        series.reserve(static_cast<std::size_t>(a.steps));
    }

    std::size_t fp_probes_in_pml = 0;

    // --- PML overlap check ------------------------------------------------
    //
    // The PML is an absorbing sponge: any measurement taken inside it is
    // damped by construction, so a probe or pocket that lands there reports
    // attenuation geometry rather than ligand scattering. With the default
    // origin (scene bbox min) the pocket lands wherever the protein's
    // extent puts it, and for compact grids that is routinely inside the
    // layer. This silently corrupted a whole benchmark run before the check
    // existed — fail loudly instead.
    {
        auto in_pml = [&](IVec<D> const& cell) {
            for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
                if (cell[d] < pml_cells || cell[d] > grid.shape[d] - 1 - pml_cells)
                    return true;
            }
            return false;
        };
        IVec<D> focus_cell{};
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            focus_cell[d] = static_cast<Index>(std::lround(static_cast<double>(
                (focus[d] - grid.origin[d]) / grid.spacing[d])));
        }
        if (in_pml(focus_cell)) {
            std::fprintf(stderr,
                "warning: the region/pocket center is INSIDE the %lld-cell PML "
                "absorbing layer — regional energy and any probe near it are "
                "damped by the boundary, not by the ligand. Pass --grid-center "
                "to center the domain on the pocket.\n",
                static_cast<long long>(pml_cells));
        }
        if (multi) {
            std::size_t n_in = 0;
            for (auto const& cell : probe_array.cells) if (in_pml(cell)) ++n_in;
            if (n_in > 0) {
                std::fprintf(stderr,
                    "warning: %zu/%zu probes lie inside the %lld-cell PML "
                    "absorbing layer; their spectra are boundary-damped and the "
                    "angular features are not trustworthy. Use --grid-center, a "
                    "larger grid, or a smaller --probe-radius.\n",
                    n_in, probe_array.size(),
                    static_cast<long long>(pml_cells));
            }
            fp_probes_in_pml = n_in;
        }
    }

    // The excitation actually injected, sampled every step. Needed to
    // normalize the measured response by the source spectrum: without it a
    // probe spectrum conflates what the structure did with what the source
    // happened to put in.
    //
    // This USED to be reconstructed analytically here, as sin(omega * s * dt)
    // for step s, with a flat zero whenever --pulse was in effect. Both were
    // wrong:
    //
    //   * FdtdCpuOmp::step() calls inject_sources_(t_ + dt_), so the value
    //     written on step s belongs to time (s+1)*dt, not s*dt. The record
    //     was off by exactly one sample -- which multiplies S(f) by a pure
    //     phase ramp exp(+2*pi*i*k/N). |S| is untouched, so no power result
    //     was affected, but every transfer PHASE taken from a dump carried a
    //     spurious one-sample delay.
    //   * With --pulse the record was identically zero, so Y/S was
    //     undefined for the one source form a transfer measurement actually
    //     wants.
    //
    // Rather than reconstruct the formula a second time and risk it drifting
    // from the Source classes, inject into a scratch field with the same
    // object the simulation uses and read back what it wrote. That is exact
    // for a hard source by construction, and it honours `active()`, so the
    // record is zero exactly when nothing was injected. The scratch field is
    // only allocated when a dump was asked for.
    std::vector<Real> source_signal;
    std::unique_ptr<Field<Real, D>> src_probe;
    if (!a.dump_probes_path.empty()) {
        source_signal.reserve(static_cast<std::size_t>(a.steps));
        src_probe = std::make_unique<Field<Real, D>>(grid);
    }
    auto record_injection = [&](Index step_index) {
        if (!src_probe) return;
        Real const t_new = static_cast<Real>(step_index + 1) * dt;
        (*src_probe)(src) = Real{0};
        if (src_obj->active(t_new)) src_obj->inject(*src_probe, t_new, dt);
        source_signal.push_back((*src_probe)(src));
    };

    for (Index s = 0; s < a.steps; ++s) {
        record_injection(s);
        sim.step();
        if (multi) probe_array.record(sim.current());
        else       probe_record<D>(sim.current(), probe, series);
    }

    // --- Raw dumps (WL-POSE-002 / WL-SPEC-001) ----------------------------
    //
    // Retaining the raw series means alternative fingerprints -- complex
    // spectra, phase, source-normalized transfer, other binnings -- can be
    // evaluated later without rerunning the simulation. The committed
    // fingerprint is a lossy projection of this.
    if (!a.dump_probes_path.empty() && multi) {
        std::FILE* f = std::fopen(a.dump_probes_path.c_str(), "wb");
        if (!f) {
            std::fprintf(stderr, "cannot open --dump-probes path '%s'\n",
                         a.dump_probes_path.c_str());
            return 1;
        }
        // Header: magic, sizeof(Real), n_probes, n_steps, dt.
        char const magic[8] = {'W','L','P','R','O','B','E','1'};
        std::fwrite(magic, 1, 8, f);
        std::uint32_t const rb = static_cast<std::uint32_t>(sizeof(Real));
        std::uint32_t const np = static_cast<std::uint32_t>(probe_array.size());
        std::uint32_t const ns = static_cast<std::uint32_t>(a.steps);
        double const dtd = static_cast<double>(dt);
        std::fwrite(&rb, sizeof rb, 1, f);
        std::fwrite(&np, sizeof np, 1, f);
        std::fwrite(&ns, sizeof ns, 1, f);
        std::fwrite(&dtd, sizeof dtd, 1, f);
        for (std::size_t pi = 0; pi < probe_array.size(); ++pi) {
            std::fwrite(probe_array.series[pi].data(), sizeof(Real),
                        probe_array.series[pi].size(), f);
        }
        std::fwrite(source_signal.data(), sizeof(Real),
                    source_signal.size(), f);
        std::fclose(f);
    }
    if (!a.dump_field_path.empty()) {
        std::FILE* f = std::fopen(a.dump_field_path.c_str(), "wb");
        if (!f) {
            std::fprintf(stderr, "cannot open --dump-field path '%s'\n",
                         a.dump_field_path.c_str());
            return 1;
        }
        char const magic[8] = {'W','L','F','I','E','L','D','1'};
        std::fwrite(magic, 1, 8, f);
        std::uint32_t const rb = static_cast<std::uint32_t>(sizeof(Real));
        std::uint32_t const dd = static_cast<std::uint32_t>(D);
        std::fwrite(&rb, sizeof rb, 1, f);
        std::fwrite(&dd, sizeof dd, 1, f);
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            std::uint32_t const n = static_cast<std::uint32_t>(grid.shape[d]);
            std::fwrite(&n, sizeof n, 1, f);
        }
        for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
            double const o = static_cast<double>(grid.origin[d]);
            std::fwrite(&o, sizeof o, 1, f);
        }
        double const h = static_cast<double>(a.dx);
        std::fwrite(&h, sizeof h, 1, f);
        std::fwrite(sim.current().data(), sizeof(Real),
                    static_cast<std::size_t>(sim.current().size()), f);
        std::fclose(f);
    }

    Fingerprint fp;
    fp.scene_name = a.subject;
    fp.scalars["total_energy"] = total_energy<D>(
        sim.current(), sim.previous(), sim.wave_speed(), dt);

    // Regional energy (§15 regional R_E support). Active when either
    // --region is supplied OR the user added a ligand (in which case
    // the region defaults to a box around the placement point).
    bool has_region = a.region_set
                   || !a.add_sdf_path.empty()
                   || !a.add_pdb_path.empty();
    if constexpr (D == 2 || D == 3) {
        if (has_region) {
            Vec<D> const& rc = focus;
            // World → cell index (round, then clamp via make_probe_region).
            IVec<D> center{};
            for (std::size_t d = 0; d < static_cast<std::size_t>(D); ++d) {
                center[d] = static_cast<Index>(std::round(
                    (rc[d] - grid.origin[d]) / grid.spacing[d]));
            }
            Index const half_cells = static_cast<Index>(std::ceil(a.region_half / grid.spacing[0]));
            auto region = make_probe_region<D>(grid, center, half_cells);
            fp.scalars["regional_energy"] = region.energy(
                sim.current(), sim.previous(), sim.wave_speed(), dt);
            fp.meta["region_center_x"] = std::to_string(static_cast<double>(rc[0]));
            fp.meta["region_center_y"] = std::to_string(static_cast<double>(rc[1]));
            if constexpr (D == 3) fp.meta["region_center_z"] = std::to_string(static_cast<double>(rc[2]));
            fp.meta["region_half_A"]   = std::to_string(static_cast<double>(a.region_half));
            fp.meta["region_half_cells"] = std::to_string(half_cells);
        }
    }

    Field<Real, D> e_field(grid, 0.0_r);
    energy_density_field<D>(e_field, sim.current(), sim.previous(),
                            sim.wave_speed(), dt);
    fp.scalars["entropy"]     = energy_entropy<D>(e_field);
    fp.scalars["focus_score"] = focus_score<D>(e_field);

    // --- Spectral fingerprint -------------------------------------------
    //
    // Single probe: one length-`bands` vector, as in v1.
    // Multi-probe:  `bands` bins per probe, concatenated probe-major, plus
    //               the scale-free angular features.
    Real const f_min = a.band_f_min;
    Real const f_max = a.band_f_max;
    std::size_t const nbands = a.bands;

    // Log-bin center frequencies — one block, reused per probe.
    std::vector<Real> band_freqs(nbands, 0.0_r);
    {
        Real const log_lo = std::log(f_min);
        Real const log_hi = std::log(f_max);
        Real const dlog   = (log_hi - log_lo) / static_cast<Real>(nbands);
        for (std::size_t i = 0; i < nbands; ++i) {
            band_freqs[i] = std::exp(log_lo + (static_cast<Real>(i) + 0.5_r) * dlog);
        }
    }

    if (multi) {
        std::vector<std::vector<Real>> per_probe;
        per_probe.reserve(probe_array.size());
        for (std::size_t p = 0; p < probe_array.size(); ++p) {
            auto power = compute_power_spectrum(probe_array.series[p]);
            auto freqs = compute_frequency_axis(probe_array.series[p].size(), dt);
            per_probe.push_back(spectral_fingerprint_logbins(
                power, freqs, nbands, f_min, f_max));
        }

        fp.spectral = flatten_probe_spectra(per_probe, a.probe_normalize);
        // Frequency axis repeats once per probe so index i of `spectral`
        // always has a matching frequency at index i.
        fp.spectral_freqs.clear();
        fp.spectral_freqs.reserve(fp.spectral.size());
        for (std::size_t p = 0; p < per_probe.size(); ++p) {
            fp.spectral_freqs.insert(fp.spectral_freqs.end(),
                                     band_freqs.begin(), band_freqs.end());
        }

        auto const energies = probe_band_energies(per_probe);
        fp.angular = angular_contrast(energies);

        // Silent probes mean the run ended before the wavefront reached
        // them. The angular features would then encode wavefront arrival,
        // not scattering — a result that looks perfectly reasonable and is
        // entirely an artifact. Surface it loudly and record it.
        std::size_t const silent = count_silent_probes(energies);
        fp.scalars["probes_silent"]  = static_cast<Real>(silent);
        fp.scalars["probes_in_pml"]  = static_cast<Real>(fp_probes_in_pml);
        if (silent > 0) {
            std::fprintf(stderr,
                "warning: %zu/%zu probes recorded zero energy — the wave did "
                "not reach them in %lld steps. Angular features measure "
                "wavefront arrival, NOT scattering; increase --steps.\n",
                silent, probe_array.size(),
                static_cast<long long>(a.steps));
        }

        // The three scale-free discriminators. Each is unchanged when every
        // probe's energy is multiplied by a common factor, so none of them
        // can be explained by "this ligand has more atoms in the way".
        fp.scalars["angular_anisotropy"]      = angular_anisotropy(energies);
        fp.scalars["angular_entropy"]         = angular_entropy(energies);
        fp.scalars["angular_entropy_norm"]    = angular_entropy_normalized(energies);
        fp.scalars["spectral_centroid_spread"] =
            spectral_centroid_spread(per_probe, band_freqs);

        fp.probes.n_probes = static_cast<Index>(probe_array.size());
        fp.probes.n_bands  = static_cast<Index>(nbands);
        fp.probes.radius   = probe_r;
        fp.probes.per_probe_normalized = a.probe_normalize;
        fp.probes.clamped    = static_cast<Index>(probe_array.clamped);
        fp.probes.duplicates = static_cast<Index>(probe_array.duplicates);
        fp.probes.center.assign(focus.begin(), focus.end());
        fp.probes.positions.clear();
        fp.probes.positions.reserve(probe_array.world.size()
                                    * static_cast<std::size_t>(D));
        for (auto const& pw : probe_array.world) {
            fp.probes.positions.insert(fp.probes.positions.end(),
                                       pw.begin(), pw.end());
        }

        if (probe_array.clamped > 0) {
            std::fprintf(stderr,
                "warning: %zu/%zu probes clamped into the domain "
                "(radius %.2f Å too large for the grid) — angular sampling "
                "is no longer uniform\n",
                probe_array.clamped, probe_array.size(),
                static_cast<double>(probe_r));
        }
        if (probe_array.duplicates > 0) {
            std::fprintf(stderr,
                "warning: %zu/%zu probes share a cell with another probe "
                "(radius %.2f Å small relative to dx %.2f Å) — the pattern "
                "will look artificially isotropic\n",
                probe_array.duplicates, probe_array.size(),
                static_cast<double>(probe_r), static_cast<double>(a.dx));
        }
    } else {
        auto power = compute_power_spectrum(series);
        auto freqs = compute_frequency_axis(series.size(), dt);
        auto bins  = spectral_fingerprint_logbins(power, freqs, nbands,
                                                  f_min, f_max);
        fp.spectral       = bins;
        fp.spectral_freqs = band_freqs;
        fp.probes.n_probes = 1;
        fp.probes.n_bands  = static_cast<Index>(nbands);
    }

    fp.meta["wavelab_version"] = "0.0.1";
    fp.meta["dim"]             = std::to_string(D);
    fp.meta["grid_nx"]         = std::to_string(a.nx);
    fp.meta["grid_ny"]         = std::to_string(a.ny);
    if constexpr (D == 3) fp.meta["grid_nz"] = std::to_string(a.nz);
    fp.meta["dx"]              = std::to_string(static_cast<double>(a.dx));
    fp.meta["freq"]            = std::to_string(static_cast<double>(a.freq));
    fp.meta["steps"]           = std::to_string(a.steps);
    fp.meta["atoms"]           = std::to_string(scene.atoms.size());
    fp.meta["no_hydrogens"]    = a.drop_hydrogens ? "1" : "0";
    // Record how the added atoms were positioned, so a result file always
    // says whether its pose was honoured or replaced.
    fp.meta["pose_mode"]        = pose_mode_name(a.pose_mode);
    fp.meta["pose_shift_A"]     = std::to_string(
                                      static_cast<double>(pose_shift_A));
    fp.meta["pose_rotate_deg"]  = std::to_string(
                                      static_cast<double>(a.pose_rotate_deg));
    fp.meta["pose_translate_A"] = a.pose_translate_set
        ? (std::to_string(static_cast<double>(a.pose_translate[0])) + "," +
           std::to_string(static_cast<double>(a.pose_translate[1])) + "," +
           std::to_string(static_cast<double>(a.pose_translate[2])))
        : std::string{"0,0,0"};
    fp.meta["probes"]          = std::to_string(a.probes_n);
    // WL-INV-002 provenance: every quantity that makes a cross-dx
    // comparison meaningful or meaningless.
    fp.meta["pml_cells"]       = std::to_string(a.pml_cells);
    fp.meta["pml_depth_A"]     = std::to_string(
        static_cast<double>(a.pml_cells) * static_cast<double>(a.dx));
    fp.meta["domain_A"]        = std::to_string(
        static_cast<double>(a.nx) * static_cast<double>(a.dx));
    fp.meta["probe_sampling"]  = a.probe_interp ? "multilinear" : "nearest";
    fp.meta["grid_convention"] = a.cell_centred ? "cell_centred" : "node";
    fp.meta["band_f_min"]      = std::to_string(static_cast<double>(a.band_f_min));
    fp.meta["band_f_max"]      = std::to_string(static_cast<double>(a.band_f_max));
    fp.meta["nyquist_time"]    = std::to_string(0.5 / static_cast<double>(dt));
    // Both source forms default to soft=false, i.e. u_next(src) = value: the
    // excitation OVERWRITES the source cell instead of adding to it. In
    // state-space terms B is a Dirichlet lift, not an additive input, which
    // is what any H(z) = C(zI-A)^-1 B comparison has to model.
    fp.meta["source_kind"]     = a.pulse_source ? "gaussian_pulse" : "harmonic";
    fp.meta["source_hard"]     = "true";
    fp.meta["source_amp"]      = a.pulse_source ? "5" : "1";
    fp.meta["source_time_base"] = "inject at (step+1)*dt";
    fp.meta["probe_rotate_deg"] = std::to_string(
        static_cast<double>(a.probe_rotate_deg));
    fp.meta["real_bytes"]      = std::to_string(sizeof(Real));
    if (c_n_i > 0) {
        auto pct = [&](double q) {
            std::size_t i = static_cast<std::size_t>(
                q * static_cast<double>(c_samples.size() - 1));
            return c_samples[i];
        };
        double const dxd = static_cast<double>(a.dx);
        double const fd  = static_cast<double>(a.freq);
        fp.meta["c_min_interior"]  = std::to_string(c_min_i);
        fp.meta["c_max_interior"]  = std::to_string(c_max_i);
        fp.meta["c_mean_interior"] = std::to_string(c_sum_i / static_cast<double>(c_n_i));
        fp.meta["c_p01_interior"]  = std::to_string(pct(0.01));
        fp.meta["c_p50_interior"]  = std::to_string(pct(0.50));
        // Points per wavelength: background, worst-case local, and 1st pct.
        if (fd > 0.0 && dxd > 0.0) {
            fp.meta["ppw_background"] = std::to_string(static_cast<double>(c0) / (fd * dxd));
            fp.meta["ppw_min_local"]  = std::to_string(c_min_i / (fd * dxd));
            fp.meta["ppw_p01_local"]  = std::to_string(pct(0.01) / (fd * dxd));
        }
    }
    fp.meta["bands_per_probe"] = std::to_string(nbands);
    if (multi) {
        fp.meta["probe_radius_A"] = std::to_string(static_cast<double>(probe_r));
        fp.meta["probe_normalized"] = a.probe_normalize ? "1" : "0";
    }
    fp.meta["mode"]            = (a.mode == Args::Mode::Pdb) ? "pdb"
                               : (a.mode == Args::Mode::Sdf) ? "sdf"
                               : "synthetic";

    if (!a.prototype_dir.empty()) {
        try {
            auto const binders = load_fingerprints_dir(a.prototype_dir);
            if (binders.empty()) {
                std::fprintf(stderr,
                    "warning: --prototype dir %s contained no .fp.json files\n",
                    a.prototype_dir.c_str());
            } else {
                auto proto = build_prototype(binders);
                Real const r = correlate_with_prototype(fp, proto);
                fp.scalars["binder_correlation"] = r;
                fp.meta["prototype_count"] = std::to_string(proto.sample_count);
            }
        } catch (std::exception const& ex) {
            std::fprintf(stderr, "prototype loading failed: %s\n", ex.what());
        }
    }

    write_fingerprint(fp, a.output);
    std::printf("wrote fingerprint: %s (D=%d, %zu scalars, %zu spectral bins)\n",
                a.output.c_str(), D, fp.scalars.size(), fp.spectral.size());

    if (!a.csv_path.empty()) {
        try {
            append_fingerprint_csv(fp, a.csv_path);
            std::printf("appended CSV row: %s\n", a.csv_path.c_str());
        } catch (std::exception const& ex) {
            std::fprintf(stderr, "csv append failed: %s\n", ex.what());
        }
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    auto opt = parse_args(argc, argv);
    if (!opt) return 0;
    Args const a = *opt;

    if (a.mode == Args::Mode::Synthetic) {
        if (a.dim != 2) {
            std::fprintf(stderr, "error: --synthetic currently 2D-only (use --dim 2)\n");
            return 2;
        }
        return run_pipeline<2>(a, build_synthetic_2d(a));
    }

    auto built = build_scene_3d(a);
    auto scene3d = std::move(built.scene);
    Real const pose_shift_A = built.pose_shift_A;
    if (scene3d.atoms.empty()) {
        std::fprintf(stderr, "scene has no atoms after loading\n");
        return 2;
    }

    if (a.dim == 2) {
        Real const z_mid = a.slice_z_set
            ? a.slice_z
            : 0.5_r * (scene3d.box_min[2] + scene3d.box_max[2]);
        return run_pipeline<2>(a, slice_scene_xy_centered(scene3d, z_mid, a.slice_t));
    }
    return run_pipeline<3>(a, std::move(scene3d), pose_shift_A);
}
