"""Tests of the HHT toolbox.

    python python/tests/test_hhttoolbox.py        (or: python -m pytest python/tests)

The values in testdata/reference.json are also checked by the MATLAB tests.

Licence: see the LICENSE file.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import hhttoolbox as H
except ImportError:                      # not installed: use the source folder
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    import hhttoolbox as H

REF_FILE = os.path.join(HERE, "..", "..", "testdata", "reference.json")
with open(REF_FILE, encoding="utf-8") as fh:
    REF = json.load(fh)

TOL = 1e-8


def bank(x):
    """Stand-in for an EMD: three differences of running means and a residue."""
    x = np.asarray(x, dtype=float)
    s = [x] + [np.convolve(x, np.ones(w) / w, mode="same") for w in (3, 9, 27)]
    return np.vstack([s[0] - s[1], s[1] - s[2], s[2] - s[3], s[3]])


def close(a, b, tol=TOL):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape, (a.shape, b.shape)
    scale = max(1.0, float(np.max(np.abs(b))) if b.size else 1.0)
    worst = float(np.max(np.abs(a - b))) if a.size else 0.0
    assert worst <= tol * scale, f"difference {worst:.3g}, allowed {tol * scale:.3g}"


def raises(kind, call, *args, **kwargs):
    try:
        call(*args, **kwargs)
    except kind:
        return
    raise AssertionError(f"{call.__name__} did not raise {kind.__name__}")


def have_eemd():
    try:
        import eemd  # noqa: F401
        return True
    except ImportError:
        return False


def test_instfreq():
    a = REF["A"]
    imf = np.array(a["imf"])
    close(bank(a["x"]), imf, 1e-12)
    freq, amp = H.hht_instfreq(imf[:-1], a["fs"])
    close(freq, a["freq"])
    close(amp, a["amp"])
    fs = 200.0
    t = np.arange(2000) / fs
    f, am = H.hht_instfreq(3 * np.sin(2 * np.pi * 12.5 * t), fs)     # whole number of cycles
    assert f.shape == (1, 2000) and am.shape == (1, 2000)
    close(f, np.full((1, 2000), 12.5), 1e-9)
    close(am, np.full((1, 2000), 3.0), 1e-9)
    assert f[0, -1] == f[0, -2]


def test_envelope():
    a = REF["A"]
    imf = np.array(a["imf"])[:-1]
    upper, lower = H.hht_envelope(imf)
    close(upper, a["upper"])
    close(lower, a["lower"])
    one_up, one_lo = H.hht_envelope(imf[1])
    close(one_up, upper[1], 0)
    close(one_lo, lower[1], 0)
    for name, case in REF["B"].items():
        x = np.array(case["x"])
        up, lo = H.hht_envelope(x)
        close(up, case["upper"])
        close(lo, case["lower"])
    # the envelopes pass through the extrema
    x = np.array(REF["B"]["rising"]["x"])
    up, lo = H.hht_envelope(x)
    inner = np.arange(1, x.size - 1)
    imax = inner[(x[inner] > x[inner - 1]) & (x[inner] > x[inner + 1])]
    imin = inner[(x[inner] < x[inner - 1]) & (x[inner] < x[inner + 1])]
    assert imax.size > 1 and imin.size > 1
    close(up[imax], x[imax], 1e-12)
    close(lo[imin], x[imin], 1e-12)
    # fewer than three extrema
    few = np.array(REF["B"]["few"]["x"])
    up, lo = H.hht_envelope(few)
    close(up, np.abs(few), 0)
    close(lo, -np.abs(few), 0)


def test_spectrum():
    a = REF["A"]
    imf = np.array(a["imf"])[:-1]
    fs = a["fs"]
    p, f, t = H.hht_spectrum(imf, fs, 24, 0, 16)
    assert p.shape == (255, 24)
    close(p, a["spectrum"]["p"])
    close(f, a["spectrum"]["f"], 1e-12)
    close(t, a["spectrum"]["t"], 1e-12)
    close(H.hht_marginal(p, fs), a["spectrum"]["marginal"])
    close(H.hht_marginal(p, fs), p.sum(axis=0) / fs, 1e-12)
    p2, f2, _ = H.hht_spectrum(imf, fs, 24, 1, 16, smooth=False, quantity="energy")
    close(p2, a["spectrum_energy"]["p"])
    close(f2, a["spectrum_energy"]["f"], 1e-12)
    # with an axis that holds every frequency, nothing is lost
    freq, amp = H.hht_instfreq(imf, fs)
    wide, _, _ = H.hht_spectrum(imf, fs, 64, 0, fs, smooth=False)
    close(wide.sum(), amp[:, :-1].sum(), 1e-10)
    energy, _, _ = H.hht_spectrum(imf, fs, 64, 0, fs, smooth=False, quantity="energy")
    close(energy.sum(), (amp[:, :-1] ** 2).sum(), 1e-10)
    # a steady sine falls in one bin, at every time step
    k = np.arange(400)
    ps, fsine, _ = H.hht_spectrum(2 * np.sin(2 * np.pi * 10 * k / 100), 100, 50, 0, 25, smooth=False)
    assert np.all(np.argmax(ps, axis=1) == 20) and fsine[20] == 10.0
    close(ps[:, 20], np.full(399, 2.0), 1e-9)


def test_eemd_hht():
    a = REF["A"]
    fs = a["fs"]
    imf = np.array(a["imf"])
    p, f, t = H.eemd_hht(a["x"], 0.1, 10, fs, 24, 0, 16, decompose=bank)
    close(p, a["spectrum"]["p"])
    pr, _, _ = H.eemd_hht(a["x"], 0.1, 10, fs, 24, 0, 16, decompose=bank, residue=True)
    close(pr, a["spectrum_residue"])
    direct, _, _ = H.hht_spectrum(imf, fs, 24, 0, 16)
    close(pr, direct, 1e-12)
    # a decomposition function may return the modes as columns
    pt, _, _ = H.eemd_hht(a["x"], 0.1, 10, fs, 24, 0, 16, decompose=lambda x: bank(x).T)
    close(pt, p, 0)
    pe, _, _ = H.eemd_hht(a["x"], 0.1, 10, fs, 24, 1, 16, decompose=bank, smooth=False, quantity="energy")
    close(pe, a["spectrum_energy"]["p"])


def test_holo_emd():
    a = REF["A"]
    fs = a["fs"]
    r = H.holo_emd(a["x"], fs, decompose=bank)
    assert r.fm1.shape == (3, 256) and r.imf1.shape == (4, 256) and len(r.fm2) == 3
    close(r.imf1, a["imf"], 1e-12)
    close(r.fm1, a["holo"]["fm1"])
    close(r.am1, a["holo"]["am1"])
    for i in range(3):
        assert r.imf2[i].shape == (4, 256)
        close(r.imf2[i], bank(r.am1[i]), 0)
        close(r.fm2[i], a["holo"]["fm2"][i])
        close(r.am2[i], a["holo"]["am2"][i])
    assert np.all(r.fm1 >= 0) and all(np.all(v >= 0) for v in r.fm2)
    upper, lower = H.hht_envelope(r.imf1[:-1])
    close(r.am1, (upper + np.abs(lower)) / 2, 0)
    close(r.fm1, np.abs(H.hht_instfreq(r.imf1[:-1], fs)[0]), 0)
    q = H.holo_emd(a["x"], fs, decompose=bank, envelope="abs")
    close(q.am1, a["holo_abs"]["am1"])
    for i in range(3):
        close(q.am2[i], a["holo_abs"]["am2"][i])
    close(q.am1, H.hht_envelope(np.abs(q.imf1[:-1]))[0], 0)
    close(q.fm1, r.fm1, 0)
    # a decomposition that returns only a residue gives empty layers
    e = H.holo_emd(a["x"], fs, decompose=lambda x: np.asarray(x)[None, :])
    assert e.fm1.shape == (0, 256) and e.fm2 == [] and e.imf1.shape == (1, 256)


def test_holo_spectrogram():
    a = REF["A"]
    h = a["holo"]
    fm1 = np.array(h["fm1"])
    fm2 = [np.array(v) for v in h["fm2"]]
    am2 = [np.array(v) for v in h["am2"]]
    fm_scale, am_scale, m = H.holo_spectrogram(fm1, fm2, am2, 0.5, 6, 1, 16, 10, 20)
    assert m.shape == (20, 10, 3)
    close(m, a["spectrogram"]["m"])
    close(fm_scale, a["spectrogram"]["fm_scale"], 1e-12)
    close(am_scale, a["spectrogram"]["am_scale"], 1e-12)
    # with axes that hold every value, the total is the summed squared amplitude
    _, _, wide = H.holo_spectrogram(fm1, fm2, am2, 0, 40, 0, 40, 8, 8)
    close(wide.sum(), sum((v ** 2).sum() for v in am2), 1e-10)
    for i in range(3):
        close(wide[:, :, i].sum(), (am2[i] ** 2).sum(), 1e-10)
    # one value in a known cell; values below a minimum are left out
    one = np.zeros((1, 6))
    one[0] = [0.2, 1.0, 2.5, 3.99, 4.0, -0.3]
    _, _, cell = H.holo_spectrogram(one, [np.full((1, 6), 1.5)], [np.full((1, 6), 2.0)], 1, 2, 1, 4, 2, 3)
    close(cell[:, :, 0], [[0, 4], [0, 4], [0, 4]], 0)
    _, _, low = H.holo_spectrogram(one, [np.full((1, 6), 0.9)], [np.full((1, 6), 2.0)], 1, 2, 1, 4, 2, 3)
    assert low.sum() == 0


def test_hhsa():
    a = REF["A"]
    r = H.hhsa(a["x"], a["fs"], maxf=16, am_bins=10, fm_bins=20, decompose=bank)
    assert r.spectrum.shape == (10, 20)
    close(r.spectrum, a["hhsa"]["spectrum"])
    close(r.fm, a["hhsa"]["fm"], 1e-12)
    close(r.am, a["hhsa"]["am"], 1e-12)
    close(r.layers.fm1, a["holo"]["fm1"])
    d = H.hhsa(a["x"], a["fs"], decompose=bank)
    assert d.spectrum.shape == (50, 100)
    close(d.fm[-1] + d.fm[0], a["fs"] / 4, 1e-12)
    close(d.am[-1] + d.am[0], a["fs"] / 8, 1e-12)


def test_errors():
    a = REF["A"]
    x = np.array(a["x"])
    bad = x.copy()
    bad[5] = np.nan
    raises(ValueError, H.holo_emd, bad, 64, decompose=bank)
    raises(ValueError, H.holo_emd, x[:3], 64, decompose=bank)
    raises(ValueError, H.holo_emd, x, 0, decompose=bank)
    raises(ValueError, H.holo_emd, x, 64, decompose=bank, envelope="upper")
    raises(ValueError, H.holo_emd, x, 64, decompose=lambda v: np.zeros((3, 7)))
    raises(ValueError, H.hht_spectrum, bank(x), 64, 0, 0, 16)
    raises(ValueError, H.hht_spectrum, bank(x), 64, 24, 16, 16)
    raises(ValueError, H.hht_spectrum, bank(x), 64, 24, 0, 16, quantity="power")
    raises(ValueError, H.hht_spectrum, bank(x)[:, :30], 64, 24, 0, 16)
    raises(ValueError, H.holo_spectrogram, np.ones((2, 8)), [np.ones((1, 8))], [np.ones((1, 8))], 0, 1, 0, 1, 2, 2)
    raises(ValueError, H.hht_envelope, bad)
    raises(ValueError, H.eemd_hht, x, 0.1, 10, 64, 24, 0, 16, decompose=lambda v: np.asarray(v)[None, :])


def test_with_eemd():
    """End to end with the ensemble EMD. Skipped where 'EEMD for Python' is absent."""
    if not have_eemd():
        return "skipped: EEMD for Python is not installed"
    c = REF["C"]
    fs = c["fs"]
    layers = H.holo_emd(c["x"], fs, c["rnoise"], c["nensemble"])
    close(layers.imf1, c["imf1"], 1e-9)
    close(layers.fm1, c["fm1"], 1e-6)
    close(layers.am1, c["am1"], 1e-9)
    r = H.hhsa(c["x"], fs, c["rnoise"], c["nensemble"], maxf=c["maxf"])
    i, j = np.unravel_index(np.argmax(r.spectrum), r.spectrum.shape)
    assert abs(r.fm[j] - c["peak_fm"]) <= 0.2 + 1e-9 and abs(r.am[i] - c["peak_am"]) <= 0.2 + 1e-9
    assert abs(r.spectrum.sum() / c["total"] - 1) < 0.01
    # the stored samples are used: one bit of difference in the input changes the slow modes
    p, f, _ = H.eemd_hht(c["sine"], 0.05, c["nensemble"], fs, 200, 0, 20)
    assert f[np.argmax(p.sum(axis=0))] == c["sine_peak"] == 10.0
    close(H.hht_marginal(p, fs), c["sine_marginal"], 1e-9)


TESTS = [test_instfreq, test_envelope, test_spectrum, test_eemd_hht, test_holo_emd,
         test_holo_spectrogram, test_hhsa, test_errors, test_with_eemd]


def main():
    passed = failed = skipped = 0
    for test in TESTS:
        try:
            note = test()
        except Exception as err:      # noqa: BLE001
            failed += 1
            print(f"FAIL  {test.__name__}: {type(err).__name__}: {err}")
            continue
        if note:
            skipped += 1
            print(f"skip  {test.__name__} ({note})")
        else:
            passed += 1
            print(f"pass  {test.__name__}")
    print(f"{passed} passed, {failed} failed, {skipped} skipped (hhttoolbox {H.__version__})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
