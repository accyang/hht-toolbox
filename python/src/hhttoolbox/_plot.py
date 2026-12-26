"""Figures of the Hilbert and the Holo-Hilbert spectrum (need matplotlib).

Licence: see the LICENSE file.
"""
import numpy as np

from ._core import hhsa

__all__ = ["plot_hhsa", "show_hht"]


def _axes(ax):
    try:
        import matplotlib.pyplot as plt
    except ImportError as err:
        raise ImportError("drawing needs matplotlib (pip install matplotlib)") from err
    return plt.gca() if ax is None else ax


def show_hht(p, f, t, ax=None):
    """Draw a Hilbert spectrum from hht_spectrum or eemd_hht. The colour axis ends
    at the mean plus one standard deviation of the spectrum."""
    ax = _axes(ax)
    p = np.asarray(p, dtype=float)
    top = p.mean() + p.std()
    df = f[1] - f[0] if len(f) > 1 else 1.0
    dt = t[1] - t[0] if len(t) > 1 else 1.0
    image = ax.imshow(p.T, origin="lower", aspect="auto", interpolation="nearest",
                      extent=(t[0] - dt / 2, t[-1] + dt / 2, f[0] - df / 2, f[-1] + df / 2),
                      vmin=0, vmax=top if top > 0 else None)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Frequency (Hz)")
    ax.figure.colorbar(image, ax=ax)
    return image


def plot_hhsa(data, fs, rnoise=0.1, nensemble=100, maxf=None, caxis_lim=0, *, ax=None, **options):
    """Compute and draw the Holo-Hilbert spectrum of a signal.

    Parameters
    ----------
    data, fs, rnoise, nensemble, maxf : as in hhsa.
    caxis_lim : upper limit of the colour axis; 0 leaves it to the data.
    ax : matplotlib axes to draw in; the current axes by default.
    options : further options of hhsa (am_bins, fm_bins, decompose, envelope).

    Returns
    -------
    The named tuple of hhsa (spectrum, fm, am, layers).
    """
    ax = _axes(ax)
    result = hhsa(data, fs, rnoise, nensemble, maxf, **options)
    image = ax.pcolormesh(result.fm, result.am, result.spectrum, shading="gouraud", cmap="jet")
    if caxis_lim and caxis_lim > 0:
        image.set_clim(0, caxis_lim)
    ax.set_xlabel("Carrier frequency (Hz)")
    ax.set_ylabel("Amplitude-modulation frequency (Hz)")
    ax.figure.colorbar(image, ax=ax)
    return result
