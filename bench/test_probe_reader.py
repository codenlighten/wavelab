#!/usr/bin/env python3
"""Validation suite for bench/probe_reader.py (WL-SPEC-001).

Covers every check required before phase-derived numbers may be quoted:

  1. recover known phases from manufactured signals
  2. reproduce wavecli's own power-spectrum fingerprint
  3. expected phase change under a known time delay
  4. reject inconsistent sampling intervals and malformed records
  5. identify unreliable near-zero source amplitudes
  6. rotational equivariance of the COMPLEX response
  7. deliberately incorrect phase calculations must fail this suite

(7) exists because three of nine tests written earlier in this project could
not fail: they compared a quantity against itself. Each check below is
re-run against a sabotaged reader, and the suite reports how many of them
actually catch each sabotage. A check that survives every sabotage is not
testing anything.

    python3 bench/test_probe_reader.py [workdir ...]
"""
from __future__ import annotations

import cmath
import json
import math
import os
import struct
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe_reader as pr

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print("  %-52s %s%s" % (name, "ok" if cond else "FAIL",
                            ("  " + detail) if detail else ""))
    return bool(cond)


def write_dump(path, series, source, dt, real_bytes=4):
    """Write a synthetic WLPROBE1 record."""
    fmt = "f" if real_bytes == 4 else "d"
    ns = len(source)
    with open(path, "wb") as f:
        f.write(pr.HEADER.pack(b"WLPROBE1", real_bytes, len(series), ns, dt))
        for s in series:
            f.write(struct.pack("<%d%s" % (ns, fmt), *s))
        f.write(struct.pack("<%d%s" % (ns, fmt), *source))
    return path


# ---------------------------------------------------------------------------
# 1. known phases
# ---------------------------------------------------------------------------

def test_known_phase():
    print("\n[1] recover known amplitude and phase from manufactured signals")
    N, dt, k0 = 256, 0.1, 10
    ok = True
    for amp, ph in ((1.0, 0.0), (2.5, math.pi / 4), (0.7, -1.2),
                    (3.0, math.pi / 2), (1.3, 2.9)):
        x = [amp * math.cos(2 * math.pi * k0 * n / N + ph) for n in range(N)]
        X = pr.rfft(x)
        got_a = abs(X[k0]) / (N / 2.0)
        got_p = cmath.phase(X[k0])
        d = abs(((got_p - ph + math.pi) % (2 * math.pi)) - math.pi)
        ok &= check("A=%.2f phi=%+.3f -> A=%.6f phi=%+.6f"
                    % (amp, ph, got_a, got_p),
                    abs(got_a - amp) < 1e-9 and d < 1e-9)
    # energy must sit in that bin alone
    x = [math.cos(2 * math.pi * k0 * n / N) for n in range(N)]
    X = pr.rfft(x)
    leak = max(abs(X[k]) for k in range(len(X)) if k != k0)
    ok &= check("no leakage into other bins (max %.2e)" % leak, leak < 1e-9)
    return ok


# ---------------------------------------------------------------------------
# 2. reproduce wavecli
# ---------------------------------------------------------------------------

def test_reproduce_wavecli(works):
    print("\n[2] reproduce wavecli's committed power fingerprint")
    found = 0
    ok = True
    for w in works:
        w = Path(w)
        for r in sorted((w / "raw").glob("*.bin"))[:2]:
            j = w / "runs" / (r.stem + ".json")
            if not j.exists():
                continue
            d = json.loads(j.read_text())
            want = [float(v) for v in d.get("spectral", [])]
            m = d.get("meta", {})
            if not want or "band_f_min" not in m:
                continue
            dump = pr.ProbeDump(r)
            got = pr.fingerprint(dump, int(m.get("bands", "16")),
                                 float(m["band_f_min"]), float(m["band_f_max"]))
            den = sum(b * b for b in want)
            rel = math.sqrt(sum((a - b) ** 2
                                for a, b in zip(got, want)) / den)
            found += 1
            ok &= check("%s/%s rel L2 = %.3e" % (w.name, r.stem, rel),
                        rel < 1e-5)
    if not found:
        check("no dumps available to compare against", False,
              "(cannot validate against wavecli without a run)")
        return False
    return ok


# ---------------------------------------------------------------------------
# 3. delay theorem
# ---------------------------------------------------------------------------

def test_delay_theorem():
    print("\n[3] phase under a known time delay: X_shifted[k] = X[k]e^(-2pi i k m/N)")
    N = 128
    rngx = [math.sin(0.3 * n) + 0.4 * math.cos(0.11 * n + 1.0)
            for n in range(N)]
    X = pr.rfft(rngx)
    ok = True
    for m in (1, 5, 17):
        y = [rngx[(n - m) % N] for n in range(N)]
        Y = pr.rfft(y)
        worst = 0.0
        for k in range(1, len(X)):
            if abs(X[k]) < 1e-9:
                continue
            want = X[k] * cmath.exp(-2j * math.pi * k * m / N)
            worst = max(worst, abs(Y[k] - want) / abs(X[k]))
        ok &= check("delay m=%2d reproduces the phase ramp (worst %.2e)"
                    % (m, worst), worst < 1e-9)
    # relative phase between probes must be INVARIANT under a common shift
    s2 = [math.cos(0.21 * n + 0.6) for n in range(N)]
    with tempfile.TemporaryDirectory() as td:
        p1 = write_dump(Path(td) / "a.bin", [rngx, s2], [1.0] * N, 0.25, 8)
        shifted = [[v[(n - 7) % N] for n in range(N)] for v in (rngx, s2)]
        p2 = write_dump(Path(td) / "b.bin", shifted, [1.0] * N, 0.25, 8)
        d1, d2 = pr.ProbeDump(p1), pr.ProbeDump(p2)
        r1, r2 = d1.relative_phase(0, 1), d2.relative_phase(0, 1)
        worst = max(abs(((a - b + math.pi) % (2 * math.pi)) - math.pi)
                    for a, b in zip(r1, r2))
        ok &= check("arg(Y_i Y_j*) invariant under a common shift (worst %.2e)"
                    % worst, worst < 1e-9)
    return ok


# ---------------------------------------------------------------------------
# 4. malformed records
# ---------------------------------------------------------------------------

def test_rejection():
    print("\n[4] reject inconsistent sampling intervals and malformed records")
    ok = True
    N = 32
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        a = pr.ProbeDump(write_dump(td / "a.bin", [[0.0] * N], [0.0] * N,
                                    0.25, 8))
        b = pr.ProbeDump(write_dump(td / "b.bin", [[0.0] * N], [0.0] * N,
                                    0.50, 8))
        c = pr.ProbeDump(write_dump(td / "c.bin", [[0.0] * 16], [0.0] * 16,
                                    0.25, 8))
        e = pr.ProbeDump(write_dump(td / "e.bin", [[0.0] * N] * 2, [0.0] * N,
                                    0.25, 8))

        def raises(fn):
            try:
                fn()
                return False
            except ValueError:
                return True

        ok &= check("dt mismatch refused", raises(lambda: pr.require_same_axis(a, b)))
        ok &= check("n_steps mismatch refused",
                    raises(lambda: pr.require_same_axis(a, c)))
        ok &= check("n_probes mismatch refused",
                    raises(lambda: pr.require_same_axis(a, e)))
        ok &= check("matching axes accepted",
                    not raises(lambda: pr.require_same_axis(a, a)))
        ok &= check("differential_response refuses mismatched axes",
                    raises(lambda: pr.differential_response(a, b, 0)))

        bad = (td / "bad.bin")
        bad.write_bytes(b"NOTMAGIC" + (td / "a.bin").read_bytes()[8:])
        ok &= check("bad magic refused", raises(lambda: pr.ProbeDump(bad)))
        trunc = (td / "trunc.bin")
        trunc.write_bytes((td / "a.bin").read_bytes()[:-9])
        ok &= check("truncated record refused", raises(lambda: pr.ProbeDump(trunc)))
        short = (td / "short.bin")
        short.write_bytes(b"WLPROBE1")
        ok &= check("header-only record refused",
                    raises(lambda: pr.ProbeDump(short)))
        weird = (td / "weird.bin")
        weird.write_bytes(pr.HEADER.pack(b"WLPROBE1", 3, 1, N, 0.25)
                          + b"\0" * (3 * N * 2))
        ok &= check("impossible sizeof(Real) refused",
                    raises(lambda: pr.ProbeDump(weird)))
    return ok


# ---------------------------------------------------------------------------
# 5. near-zero source amplitudes
# ---------------------------------------------------------------------------

def test_reliability_mask():
    print("\n[5] identify unreliable near-zero source amplitudes")
    N, dt, k0 = 256, 0.1, 10
    src = [math.cos(2 * math.pi * k0 * n / N) for n in range(N)]
    noise = [1e-12 * math.sin(0.7 * n + 0.3) for n in range(N)]
    ok = True
    with tempfile.TemporaryDirectory() as td:
        d = pr.ProbeDump(write_dump(Path(td) / "m.bin", [noise], src, dt, 8))
        mask = d.reliable_mask(rel_floor=1e-3)
        ok &= check("only the driven bin is reliable (%d of %d)"
                    % (sum(mask), len(mask)), sum(mask) == 1 and mask[k0])
        t = d.transfer(0, rel_floor=1e-3)
        offs = [k for k in range(len(t)) if k != k0 and not cmath.isnan(t[k])]
        ok &= check("undriven bins marked UNAVAILABLE, not zero (%d leaked)"
                    % len(offs), not offs)
        ok &= check("the driven bin is available",
                    not cmath.isnan(t[k0]))
        ok &= check("transfer_available returns only driven bins",
                    len(d.transfer_available(0)) == 1)
        ok &= check("NaN propagates into any aggregate of masked bins",
                    math.isnan(abs(sum(t))))
        # without masking, undriven bins produce large spurious ratios
        raw = [abs(a / b) if abs(b) > 0 else 0.0
               for a, b in zip(d.complex_spectrum(0), d.source_spectrum())]
        spurious = max(raw[k] for k in range(len(raw)) if k != k0)
        ok &= check("unmasked ratio WOULD be spurious (max %.2e > driven %.2e)"
                    % (spurious, abs(t[k0])), spurious > abs(t[k0]))
        dz = pr.ProbeDump(write_dump(Path(td) / "z.bin", [noise],
                                     [0.0] * N, dt, 8))
        ok &= check("all-zero source -> nothing reliable",
                    not any(dz.reliable_mask()))
    return ok


# ---------------------------------------------------------------------------
# 6. rotational equivariance of the complex response
# ---------------------------------------------------------------------------

def test_rotational_equivariance(works):
    print("\n[6] rotational equivariance of the COMPLEX response")
    print("    WL-POSE-002 rotated receptor, ligand, source and probes together")
    print("    at exactly 90/180 deg -- a lattice symmetry. Power collapsed to")
    print("    ~1e-12 there. Phase must follow, or the power agreement was luck.")
    pairs = [("N06_ref", "N06_art_090"), ("N06_ref", "N06_art_180"),
             ("N08_ref", "N08_art_090")]
    found = 0
    ok = True
    for w in works:
        w = Path(w)
        for ref, rot in pairs:
            fa, fb = w / "raw" / (ref + ".bin"), w / "raw" / (rot + ".bin")
            if not (fa.exists() and fb.exists()):
                continue
            a, b = pr.ProbeDump(fa), pr.ProbeDump(fb)
            pr.require_same_axis(a, b)
            num = den = 0.0
            worst_ph = 0.0
            for p in range(a.n_probes):
                xa, xb = a.complex_spectrum(p), b.complex_spectrum(p)
                for u, v in zip(xa, xb):
                    num += abs(u - v) ** 2
                    den += abs(u) ** 2
                    if abs(u) > 1e-3 * max(abs(z) for z in xa):
                        dp = abs(((cmath.phase(u) - cmath.phase(v) + math.pi)
                                  % (2 * math.pi)) - math.pi)
                        worst_ph = max(worst_ph, dp)
            rel = math.sqrt(num / den) if den > 0 else float("nan")
            found += 1
            ok &= check("%s vs %s: complex rel %.3e, worst phase %.2e rad"
                        % (ref, rot, rel, worst_ph), rel < 1e-3)
    if not found:
        print("    (no WL-POSE-002 dumps present; skipped)")
    return ok


# ---------------------------------------------------------------------------
# 7. sabotage
# ---------------------------------------------------------------------------

def _run_silent(fns):
    """Run checks with output suppressed; return (passed, failed)."""
    global PASS, FAIL
    sp, sf = PASS, FAIL
    PASS, FAIL = [], []
    out = sys.stdout
    sys.stdout = open(os.devnull, "w")
    try:
        for fn in fns:
            try:
                fn()
            except Exception:
                FAIL.append("exception")
    finally:
        sys.stdout.close()
        sys.stdout = out
        p, f = PASS, FAIL
        PASS, FAIL = sp, sf
    return len(p), len(f)


def test_sabotage(works):
    print("\n[7] deliberately incorrect phase calculations must FAIL this suite")
    checks = [test_known_phase, test_delay_theorem, test_reliability_mask,
              lambda: test_rotational_equivariance(works)]
    base_p, base_f = _run_silent(checks)
    print("    clean reader: %d checks pass, %d fail" % (base_p, base_f))
    ok = True
    real_rfft = pr.rfft

    sabotages = {
        "conjugate the spectrum (phase sign flipped)":
            lambda x: [v.conjugate() for v in real_rfft(x)],
        "discard phase (magnitude only)":
            lambda x: [complex(abs(v), 0.0) for v in real_rfft(x)],
        "off-by-one frequency index":
            lambda x: (real_rfft(x)[1:] + [0j]),
        "forward instead of inverse exponent":
            lambda x: [v.conjugate() if i % 2 else v
                       for i, v in enumerate(real_rfft(x))],
    }
    for name, fn in sabotages.items():
        pr.rfft = fn
        try:
            p, f = _run_silent(checks)
        finally:
            pr.rfft = real_rfft
        ok &= check("%-44s caught by %d checks" % (name, f), f > 0)
    pr.rfft = real_rfft
    p, f = _run_silent(checks)
    ok &= check("reader restored after sabotage (%d pass, %d fail)" % (p, f),
                f == base_f and p == base_p)
    return ok


def test_source_time_base(works):
    """[8] The recorded source must be what was ACTUALLY injected.

    FdtdCpuOmp::step() calls inject_sources_(t_ + dt_), so the value written
    on step s belongs to time (s+1)*dt. main.cpp used to record
    sin(omega * s * dt) -- off by exactly one sample, which multiplies S(f)
    by a pure phase ramp: |S| untouched, so no power result moved, but every
    transfer PHASE carried a spurious one-sample delay. With --pulse it
    recorded zeros outright, so Y/S was undefined for the one source form a
    transfer measurement wants.

    This check fails if either regresses.
    """
    print("\n[8] recorded source matches the injection time base")
    found = 0
    ok = True
    for w in works:
        w = Path(w)
        cands = sorted((w / "runs").glob("*.json")) + sorted(w.glob("*.json"))
        for j in cands:
            d = json.loads(j.read_text())
            m = d.get("meta", {})
            b = w / "raw" / (j.stem + ".bin")
            if not b.exists():
                b = j.with_suffix(".bin")
            if not b.exists() or "source_kind" not in m:
                continue
            dump = pr.ProbeDump(b)
            S = dump.source
            if m["source_kind"] == "harmonic":
                f = float(m.get("source_freq", m.get("freq", "nan")))
                if f != f:
                    continue
                wom = 2 * math.pi * f
                amp = float(m.get("source_amp", "1"))
                e_new = max(abs(amp * math.sin(wom * (s + 1) * dump.dt) - v)
                            for s, v in enumerate(S))
                e_old = max(abs(amp * math.sin(wom * s * dump.dt) - v)
                            for s, v in enumerate(S))
                ok &= check("%s: matches (s+1)*dt (%.1e) not s*dt (%.1e)"
                            % (j.stem, e_new, e_old),
                            e_new < 1e-4 and e_old > 100 * max(e_new, 1e-12))
                found += 1
            elif m["source_kind"] == "gaussian_pulse":
                nz = sum(1 for v in S if v != 0.0)
                ok &= check("%s: pulse record is not all zeros (%d nonzero)"
                            % (j.stem, nz), nz > 0)
                found += 1
            if found >= 4:
                break
        if found >= 4:
            break
    if not found:
        print("    (no run carrying source_kind metadata; skipped)")
    return ok


def main():
    works = [w for w in sys.argv[1:] if Path(w).is_dir()]
    if not works:
        works = [p for p in (Path.home() / w for w in
                             ("wlpose2", "wlinfo", "wlrank")) if p.is_dir()]
    print("=" * 72)
    print("WL-SPEC-001 -- probe reader validation")
    print("=" * 72)
    print("work dirs: %s" % (", ".join(str(w) for w in works) or "(none)"))
    test_known_phase()
    test_reproduce_wavecli(works)
    test_delay_theorem()
    test_rejection()
    test_reliability_mask()
    test_rotational_equivariance(works)
    test_source_time_base(works)
    test_sabotage(works)
    print("\n" + "=" * 72)
    print("%d passed, %d failed" % (len(PASS), len(FAIL)))
    if FAIL:
        for f in FAIL:
            print("  FAILED: %s" % f)
    print("=" * 72)
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
