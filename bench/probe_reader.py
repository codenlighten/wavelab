#!/usr/bin/env python3
"""Reader for wavecli's --dump-probes (WLPROBE1) raw probe records.

The committed fingerprint is a lossy projection of this data: it keeps
|X(f)|^2 collapsed into 16 log-spaced bins and throws the phase away. The
dumps retain the full probe time series AND the injected source signal, so
complex spectra, phase, and source-normalized transfer can be evaluated
without re-simulating.

FORMAT (little-endian, as written by apps/wavecli/main.cpp)

    offset  type       meaning
    0       char[8]    "WLPROBE1"
    8       uint32     sizeof(Real) -- 4 for a float build, 8 for double
    12      uint32     n_probes
    16      uint32     n_steps
    20      float64    dt
    28      Real[n_probes][n_steps]   probe series, probe-major
    ...     Real[n_steps]             injected source signal

VALIDATION

`python3 bench/probe_reader.py <run.json> <dump.bin>` recomputes the power
fingerprint from the raw series and compares it against the vector wavecli
itself emitted. They must agree. Anything derived from this reader is
untrustworthy until that check passes, because an error in the FFT, the
frequency axis, the bin edges or the per-probe normalisation would otherwise
be invisible.

No numpy here, so the DFT is an exact mixed-radix Cooley-Tukey. A radix-2
FFT is not enough: the runs use 1200 steps = 2^4 * 3 * 5^2, and zero-padding
to 2048 would change the spectrum relative to what wavecli computed.
"""
from __future__ import annotations

import cmath
import json
import math
import struct
import sys
from pathlib import Path

# A masked bin is an unavailable measurement, never a measured zero.
UNAVAILABLE = complex(float("nan"), float("nan"))

HEADER = struct.Struct("<8sIIId")   # magic, sizeof(Real), n_probes, n_steps, dt


# ---------------------------------------------------------------------------
# Exact DFT for arbitrary N
# ---------------------------------------------------------------------------

def _smallest_factor(n):
    if n % 2 == 0:
        return 2
    f = 3
    while f * f <= n:
        if n % f == 0:
            return f
        f += 2
    return n


def _dft_direct(x):
    n = len(x)
    out = []
    for k in range(n):
        s = 0j
        for j, v in enumerate(x):
            s += v * cmath.exp(-2j * math.pi * k * j / n)
        out.append(s)
    return out


def dft(x):
    """Discrete Fourier transform, exact for any length."""
    n = len(x)
    if n <= 1:
        return list(x)
    p = _smallest_factor(n)
    if p == n:                       # prime length
        return _dft_direct(x)
    m = n // p
    # decimate in time into p subsequences of length m
    subs = [dft(x[r::p]) for r in range(p)]
    out = [0j] * n
    for k in range(m):
        for q in range(p):
            kk = k + q * m
            s = 0j
            for r in range(p):
                s += subs[r][k] * cmath.exp(-2j * math.pi * r * kk / n)
            out[kk] = s
    return out


def rfft(series):
    """One-sided complex spectrum X[0..N/2], matching pocketfft r2c fct=1."""
    full = dft([complex(v, 0.0) for v in series])
    return full[: len(series) // 2 + 1]


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

class ProbeDump:
    def __init__(self, path):
        raw = Path(path).read_bytes()
        if len(raw) < HEADER.size:
            raise ValueError("%s: too short for a WLPROBE1 header" % path)
        magic, rb, np_, ns, dt = HEADER.unpack_from(raw, 0)
        if magic != b"WLPROBE1":
            raise ValueError("%s: bad magic %r" % (path, magic))
        if rb not in (4, 8):
            raise ValueError("%s: sizeof(Real) = %d" % (path, rb))
        self.path = str(path)
        self.real_bytes = rb
        self.n_probes = np_
        self.n_steps = ns
        self.dt = dt
        fmt = "f" if rb == 4 else "d"
        need = HEADER.size + rb * ns * (np_ + 1)
        if len(raw) != need:
            raise ValueError("%s: expected %d bytes, found %d"
                             % (path, need, len(raw)))
        off = HEADER.size
        self.series = []
        for _ in range(np_):
            self.series.append(list(struct.unpack_from("<%d%s" % (ns, fmt),
                                                       raw, off)))
            off += rb * ns
        self.source = list(struct.unpack_from("<%d%s" % (ns, fmt), raw, off))

    def __repr__(self):
        return ("ProbeDump(%s, probes=%d, steps=%d, dt=%.6g, real=%dB)"
                % (Path(self.path).name, self.n_probes, self.n_steps,
                   self.dt, self.real_bytes))

    # -- frequency domain ---------------------------------------------------

    def freqs(self):
        m = self.n_steps // 2 + 1
        df = 0.0 if (self.n_steps == 0 or self.dt == 0) else \
            1.0 / (self.dt * self.n_steps)
        return [k * df for k in range(m)]

    def complex_spectrum(self, p):
        """X_p(f): amplitude AND phase for probe p. Never used by the
        committed fingerprint, which keeps only |X|^2."""
        return rfft(self.series[p])

    def source_spectrum(self):
        return rfft(self.source)

    # -- the observable set (WL-SPEC-001) ----------------------------------
    #
    # The committed fingerprint keeps only `power`, log-binned. Everything
    # else here is recoverable from the same bytes and was previously thrown
    # away.

    def magnitude(self, p):
        return [abs(v) for v in self.complex_spectrum(p)]

    def phase(self, p):
        return [cmath.phase(v) for v in self.complex_spectrum(p)]

    def reliable_mask(self, rel_floor=1e-3):
        """Which bins the SOURCE actually drives.

        Phase is meaningless where the injected signal has no energy: the
        quotient Y/S there is the ratio of two round-off values, and its
        argument is uniformly distributed noise that will happily look like
        structure. Bins are kept only where |S(f)| is at least `rel_floor`
        of max|S|.
        """
        s = self.source_spectrum()
        mx = max((abs(v) for v in s), default=0.0)
        if mx <= 0.0:
            return [False] * len(s)
        return [abs(v) >= rel_floor * mx for v in s]

    def transfer(self, p, rel_floor=1e-3):
        """Y_p(f)/S(f), NaN where the source does not drive the bin.

        A masked bin is an UNAVAILABLE MEASUREMENT, not a measured zero, and
        returning 0 would let it be averaged, summed or correlated as though
        the structure had responded with nothing. NaN propagates instead, so
        a masked bin that reaches a statistic makes itself known. Pair with
        `reliable_mask` to count what is available before aggregating.
        """
        xp = self.complex_spectrum(p)
        s = self.source_spectrum()
        keep = self.reliable_mask(rel_floor)
        return [a / b if (k and abs(b) > 0.0) else UNAVAILABLE
                for a, b, k in zip(xp, s, keep)]

    def transfer_available(self, p, rel_floor=1e-3):
        """(frequency, Y/S) pairs for the bins that were actually driven."""
        t = self.transfer(p, rel_floor)
        return [(f, v) for f, v in zip(self.freqs(), t)
                if not cmath.isnan(v)]

    def power(self, p):
        return [abs(v) ** 2 for v in self.complex_spectrum(p)]

    def relative_phase(self, i, j):
        """arg(Y_i Y_j*) -- the phase difference between two probes.

        Independent of any absolute phase reference, so it survives a shift
        of the time origin that would move every single-probe phase.
        """
        a, b = self.complex_spectrum(i), self.complex_spectrum(j)
        return [cmath.phase(x * y.conjugate()) for x, y in zip(a, b)]

    def cross_probe_matrix(self, k):
        """Y_i(f_k) Y_j(f_k)* for every probe pair at one frequency."""
        x = [self.complex_spectrum(p)[k] for p in range(self.n_probes)]
        return [[x[i] * x[j].conjugate() for j in range(self.n_probes)]
                for i in range(self.n_probes)]


def differential_response(bound, apo, p, rel_floor=1e-3):
    """Y_bound(f) - Y_apo(f) for probe p, on source-normalised transfer.

    Refuses to difference recordings that do not share a frequency axis.
    """
    require_same_axis(bound, apo)
    yb = bound.transfer(p, rel_floor)
    ya = apo.transfer(p, rel_floor)
    return [a - b for a, b in zip(yb, ya)]


def require_same_axis(*dumps):
    """Every comparison below assumes a common frequency axis.

    dt and n_steps set that axis. Combining recordings that disagree on
    either silently compares different frequencies to each other, which is
    exactly the class of error WL-INV-002 was about, so it is refused.
    """
    if len(dumps) < 2:
        return
    ref = dumps[0]
    for d in dumps[1:]:
        if d.n_steps != ref.n_steps:
            raise ValueError("n_steps mismatch: %d vs %d"
                             % (ref.n_steps, d.n_steps))
        if not math.isclose(d.dt, ref.dt, rel_tol=1e-12, abs_tol=0.0):
            raise ValueError("dt mismatch: %.17g vs %.17g" % (ref.dt, d.dt))
        if d.n_probes != ref.n_probes:
            raise ValueError("n_probes mismatch: %d vs %d"
                             % (ref.n_probes, d.n_probes))


def attach_meta(dump, run_json):
    """Pair a dump with its run's metadata.

    WLPROBE1 carries dt, n_probes and n_steps but NOT the probe positions or
    the source coordinate, so probe ordering is positional and its geometric
    meaning lives in the run JSON. A format revision should embed the probe
    coordinates; until then, anything geometric must be read from here.
    """
    d = json.loads(Path(run_json).read_text())
    m = d.get("meta", {})
    dump.meta = m
    dump.committed_spectral = [float(v) for v in d.get("spectral", [])]
    if "real_bytes" in m and int(m["real_bytes"]) != dump.real_bytes:
        raise ValueError("real_bytes mismatch: dump %d, run json %s"
                         % (dump.real_bytes, m["real_bytes"]))
    return dump


# ---------------------------------------------------------------------------
# wavecli's own binning, reproduced
# ---------------------------------------------------------------------------

def logbins(power, freqs, nbands, f_min, f_max):
    """Mirror of wavelab::spectral_fingerprint_logbins."""
    bins = [0.0] * nbands
    if nbands == 0 or len(power) != len(freqs):
        return bins
    if f_min <= 0.0:
        f_min = 1e-6
    if f_max <= f_min:
        return bins
    lo, hi = math.log(f_min), math.log(f_max)
    dlog = (hi - lo) / nbands
    if dlog <= 0.0:
        return bins
    for pw, f in zip(power, freqs):
        if f <= 0.0:
            continue
        lf = math.log(f)
        if lf < lo or lf >= hi:
            continue
        b = int((lf - lo) / dlog)
        if b >= nbands:
            b = nbands - 1
        bins[b] += pw
    return bins


def fingerprint(dump, nbands, f_min, f_max, per_probe_normalize=True):
    """Reproduce the committed `spectral` vector from the raw series."""
    freqs = dump.freqs()
    out = []
    for p in range(dump.n_probes):
        row = logbins(dump.power(p), freqs, nbands, f_min, f_max)
        if per_probe_normalize:
            nrm = math.sqrt(sum(v * v for v in row))
            row = [v / nrm for v in row] if nrm > 0 else [0.0] * len(row)
        out.extend(row)
    return out


# ---------------------------------------------------------------------------
# Validation entry point
# ---------------------------------------------------------------------------

def _validate(run_json, dump_path):
    d = json.loads(Path(run_json).read_text())
    meta = d.get("meta", {})
    want = [float(v) for v in d.get("spectral", [])]
    dump = ProbeDump(dump_path)
    print(dump)
    nb = int(meta.get("bands", "16"))
    fmin = float(meta["band_f_min"])
    fmax = float(meta["band_f_max"])
    print("bands=%d  window=[%.6g, %.6g]  nyquist=%.6g"
          % (nb, fmin, fmax, 0.5 / dump.dt))
    got = fingerprint(dump, nb, fmin, fmax, per_probe_normalize=True)
    if len(got) != len(want):
        print("LENGTH MISMATCH: reader %d vs wavecli %d" % (len(got), len(want)))
        return 1
    num = sum((a - b) ** 2 for a, b in zip(got, want))
    den = sum(b * b for b in want)
    rel = math.sqrt(num / den) if den > 0 else float("nan")
    worst = max((abs(a - b), i) for i, (a, b) in enumerate(zip(got, want)))
    nz = sum(1 for v in want if v != 0.0)
    print("components: %d (%d nonzero)" % (len(want), nz))
    print("relative L2 difference vs wavecli: %.3e" % rel)
    print("largest single component difference: %.3e at index %d"
          % (worst[0], worst[1]))
    ok = rel < 1e-5
    print("VALIDATION: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def _validate_batch(work, limit=None):
    """Validate every dump under <work>/raw against <work>/runs."""
    work = Path(work)
    raws = sorted((work / "raw").glob("*.bin"))
    if limit:
        raws = raws[:limit]
    worst = (0.0, "")
    n = ok = 0
    for r in raws:
        j = work / "runs" / (r.stem + ".json")
        if not j.exists():
            continue
        d = json.loads(j.read_text())
        want = [float(v) for v in d.get("spectral", [])]
        meta = d.get("meta", {})
        if not want or "band_f_min" not in meta:
            continue
        dump = ProbeDump(r)
        got = fingerprint(dump, int(meta.get("bands", "16")),
                          float(meta["band_f_min"]), float(meta["band_f_max"]))
        if len(got) != len(want):
            print("  LENGTH MISMATCH %s" % r.stem)
            n += 1
            continue
        den = sum(b * b for b in want)
        rel = (math.sqrt(sum((a - b) ** 2 for a, b in zip(got, want)) / den)
               if den > 0 else float("nan"))
        n += 1
        if rel < 1e-5:
            ok += 1
        else:
            print("  FAIL %-28s rel = %.3e" % (r.stem, rel))
        if rel > worst[0]:
            worst = (rel, r.stem)
    print("%s: %d/%d dumps reproduce wavecli's fingerprint (worst %.3e on %s)"
          % (work.name, ok, n, worst[0], worst[1]))
    return 0 if ok == n and n > 0 else 1


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--batch":
        sys.exit(_validate_batch(sys.argv[2]))
    if len(sys.argv) != 3:
        print(__doc__)
        print("usage: probe_reader.py <run.json> <dump.bin>")
        print("       probe_reader.py --batch <workdir>")
        sys.exit(2)
    sys.exit(_validate(sys.argv[1], sys.argv[2]))
