"""HHT toolbox: Hilbert spectrum and Holo-Hilbert spectrum of a time series.

    from hhttoolbox import eemd_hht, hhsa
    p, f, t = eemd_hht(x, 0.1, 100, fs, 200, 0, 20)      # time-frequency spectrum
    result = hhsa(x, fs, 0.1, 100, maxf=20)              # carrier x modulation frequency

The decomposition itself is done by 'EEMD for Python'
(https://github.com/accyang/eemd-python) or by a function you pass as decompose=.

Licence: see the LICENSE file.
"""
from ._core import (HHSA, HoloEMD, eemd_hht, hhsa, hht_envelope, hht_instfreq,
                    hht_marginal, hht_spectrum, holo_emd, holo_spectrogram)
from ._plot import plot_hhsa, show_hht
from ._version import __version__

__all__ = [
    "eemd_hht", "hht_spectrum", "hht_marginal", "hht_instfreq", "hht_envelope",
    "holo_emd", "holo_spectrogram", "hhsa", "plot_hhsa", "show_hht",
    "HoloEMD", "HHSA", "__version__",
]
