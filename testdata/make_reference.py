"""Write reference.json, the values that the MATLAB and the Python tests check.

    python testdata/make_reference.py

The values are computed with the Python functions of this toolbox. The last
block needs 'EEMD for Python'; the others need only NumPy and SciPy.

Licence: see the LICENSE file.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python", "src"))
import hhttoolbox as H  # noqa: E402


def bank(x):
    """Stand-in for an EMD in the tests: three differences of running means, and
    the slowest running mean as residue. It needs no other software and gives the
    same values in MATLAB and in Python."""
    x = np.asarray(x, dtype=float)
    s = [x] + [np.convolve(x, np.ones(w) / w, mode="same") for w in (3, 9, 27)]
    return np.vstack([s[0] - s[1], s[1] - s[2], s[2] - s[3], s[3]])


def lists(a):
    if isinstance(a, (list, tuple)):
        return [lists(v) for v in a]
    return np.asarray(a, dtype=float).tolist()


def main():
    ref = {"note": "Reference values of the HHT toolbox %s; see make_reference.py" % H.__version__}

    # A: modulated carrier, chirp and slow drift (256 samples at 64 Hz)
    fs = 64.0
    t = np.arange(256) / fs
    a = ((1 + 0.7 * np.sin(2 * np.pi * 1.5 * t)) * np.sin(2 * np.pi * 9 * t + 0.4)
         + 0.6 * np.cos(2 * np.pi * (2 * t + 0.8 * t ** 2)) + 0.3 * t)
    imf = bank(a)
    freq, amp = H.hht_instfreq(imf[:-1], fs)
    upper, lower = H.hht_envelope(imf[:-1])
    p1, f1, t1 = H.hht_spectrum(imf[:-1], fs, 24, 0, 16)
    p2, f2, t2 = H.hht_spectrum(imf[:-1], fs, 24, 1, 16, smooth=False, quantity="energy")
    pr, _, _ = H.eemd_hht(a, 0.1, 10, fs, 24, 0, 16, decompose=bank, residue=True)
    mean = H.holo_emd(a, fs, decompose=bank)
    absl = H.holo_emd(a, fs, decompose=bank, envelope="abs")
    fm_scale, am_scale, m = H.holo_spectrogram(mean.fm1, mean.fm2, mean.am2, 0.5, 6, 1, 16, 10, 20)
    full = H.hhsa(a, fs, maxf=16, am_bins=10, fm_bins=20, decompose=bank)
    ref["A"] = {
        "fs": fs, "x": lists(a), "imf": lists(imf),
        "freq": lists(freq), "amp": lists(amp), "upper": lists(upper), "lower": lists(lower),
        "spectrum": {"p": lists(p1), "f": lists(f1), "t": lists(t1), "marginal": lists(H.hht_marginal(p1, fs))},
        "spectrum_energy": {"p": lists(p2), "f": lists(f2)},
        "spectrum_residue": lists(pr),
        "holo": {"fm1": lists(mean.fm1), "am1": lists(mean.am1), "fm2": lists(mean.fm2), "am2": lists(mean.am2)},
        "holo_abs": {"am1": lists(absl.am1), "am2": lists(absl.am2)},
        "spectrogram": {"fm_scale": lists(fm_scale), "am_scale": lists(am_scale), "m": lists(m)},
        "hhsa": {"spectrum": lists(full.spectrum), "fm": lists(full.fm), "am": lists(full.am)},
    }

    # B: signals for the envelope rules
    k = np.arange(120)
    steps = np.round(4 * np.sin(2 * np.pi * k / 23) + 2 * np.sin(2 * np.pi * k / 61 + 1))   # flat tops
    rising = np.sin(2 * np.pi * k / 40) + 0.08 * k                                         # ends beyond the extrema
    few = np.cos(np.pi * k / 119)                                                           # no extremum
    late = np.exp(-((k - 95.0) / 6) ** 2) - np.exp(-((k - 104.0) / 4) ** 2) + np.exp(-((k - 112.0) / 3) ** 2)
    ref["B"] = {}
    for name, x in (("steps", steps), ("rising", rising), ("few", few), ("late", late), ("late_neg", -late)):
        up, lo = H.hht_envelope(x)
        ref["B"][name] = {"x": lists(x), "upper": lists(up), "lower": lists(lo)}

    # C: with the real ensemble EMD (checked only where it is installed)
    try:
        import eemd  # noqa: F401
    except ImportError:
        print("EEMD for Python not found: block C keeps its previous values")
        old = json.load(open(os.path.join(HERE, "reference.json"), encoding="utf-8"))
        ref["C"] = old["C"]
    else:
        fs = 100.0
        t = np.arange(1, 501) / fs
        s = np.sin(2 * np.pi * 10 * t) * np.sin(2 * np.pi * t)
        layers = H.holo_emd(s, fs, 0.2, 50)
        res = H.hhsa(s, fs, 0.2, 50, maxf=20)
        i, j = np.unravel_index(np.argmax(res.spectrum), res.spectrum.shape)
        sine = np.sin(2 * np.pi * 10 * t)
        p, f, _ = H.eemd_hht(sine, 0.05, 50, fs, 200, 0, 20)
        ref["C"] = {
            "fs": fs, "x": lists(s), "rnoise": 0.2, "nensemble": 50, "maxf": 20,
            "imf1": lists(layers.imf1), "fm1": lists(layers.fm1), "am1": lists(layers.am1),
            "total": float(res.spectrum.sum()), "peak_fm": float(res.fm[j]), "peak_am": float(res.am[i]),
            "sine": lists(sine), "sine_marginal": lists(H.hht_marginal(p, fs)),
            "sine_peak": float(f[np.argmax(p.sum(axis=0))]),
        }

    out = os.path.join(HERE, "reference.json")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(ref, fh, separators=(",", ":"))
        fh.write("\n")
    print("wrote", out, os.path.getsize(out), "bytes")


if __name__ == "__main__":
    main()
