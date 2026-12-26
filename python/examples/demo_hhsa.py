"""Hilbert spectrum and Holo-Hilbert spectrum of a modulated sine.

    python python/examples/demo_hhsa.py

Needs 'EEMD for Python' (see README.md). With matplotlib, the two figures are
written to demo_hht.png and demo_hhsa.png in the current folder.

Licence: see the LICENSE file.
"""
import numpy as np

from hhttoolbox import eemd_hht, hhsa, hht_marginal

fs = 100                                          # sampling frequency in Hz
t = np.arange(1, 1001) / fs                       # ten seconds
s = np.sin(2 * np.pi * 10 * t) * np.sin(2 * np.pi * t)    # 10 Hz carrier, modulated at 1 Hz

# Hilbert spectrum: energy against time and frequency
p, f, time = eemd_hht(s, 0.2, 100, fs, 200, 0, 20)
print("Marginal spectrum: largest at %.1f Hz" % f[np.argmax(hht_marginal(p, fs))])

# Holo-Hilbert spectrum: energy against carrier and modulation frequency
result = hhsa(s, fs, 0.2, 100, maxf=20)
i, j = np.unravel_index(np.argmax(result.spectrum), result.spectrum.shape)
print("Holo-Hilbert spectrum: largest at carrier %.1f Hz, modulation %.1f Hz" % (result.fm[j], result.am[i]))
# The envelope of this signal is |sin(2 pi t)|, which repeats twice a second:
# the modulation appears at 2 Hz.

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib is not installed: no figures")
else:
    from hhttoolbox import plot_hhsa, show_hht
    fig, ax = plt.subplots(figsize=(7, 4))
    show_hht(p, f, time, ax=ax)
    ax.set_title("Hilbert spectrum")
    fig.savefig("demo_hht.png", dpi=100)
    fig, ax = plt.subplots(figsize=(7, 4))
    plot_hhsa(s, fs, 0.2, 100, maxf=20, ax=ax)
    ax.set_title("Holo-Hilbert spectrum")
    fig.savefig("demo_hhsa.png", dpi=100)
    print("wrote demo_hht.png and demo_hhsa.png")
