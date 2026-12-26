"""Hilbert spectrum and Holo-Hilbert spectrum of a time series.

Arrays of modes are (k, n): one row per intrinsic mode function, fastest first.
The MATLAB functions of the same names use (n, k), one column per mode.

Licence: see the LICENSE file.
"""
from collections import namedtuple

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import filtfilt, hilbert

__all__ = [
    "hht_instfreq", "hht_envelope", "hht_spectrum", "hht_marginal", "eemd_hht",
    "holo_emd", "holo_spectrogram", "hhsa", "HoloEMD", "HHSA",
]

HoloEMD = namedtuple("HoloEMD", "fm1 am1 fm2 am2 imf1 imf2")
HHSA = namedtuple("HHSA", "spectrum fm am layers")

_EEMD_HELP = (
    "No decomposition function is available. Install 'EEMD for Python' "
    "(https://github.com/accyang/eemd-python), or pass decompose=<function> that "
    "returns the modes of a signal as rows, with the residue last."
)


# ---------------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------------

def _signal(x, name="data"):
    x = np.asarray(x, dtype=float)
    if x.ndim == 2 and 1 in x.shape:
        x = x.ravel()
    if x.ndim != 1:
        raise ValueError(f"{name} must be one time series")
    if x.size < 4:
        raise ValueError(f"{name} must have at least 4 samples")
    if not np.all(np.isfinite(x)):
        raise ValueError(f"{name} contains NaN or Inf")
    return x


def _modes(imf, name="imf"):
    imf = np.asarray(imf, dtype=float)
    if imf.ndim == 1:
        imf = imf[None, :]
    if imf.ndim != 2:
        raise ValueError(f"{name} must be an array (modes, samples)")
    if imf.shape[1] < 4:
        raise ValueError(f"{name} must have at least 4 samples in each row")
    if not np.all(np.isfinite(imf)):
        raise ValueError(f"{name} contains NaN or Inf")
    return imf


def _positive(value, name):
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a positive number")
    return value


def _count(value, name):
    if isinstance(value, bool) or value != int(value) or value < 1:
        raise ValueError(f"{name} must be a positive whole number")
    return int(value)


def _decomposer(decompose, rnoise, nensemble):
    """Function that returns the modes of a signal as rows, residue last."""
    if decompose is None:
        try:
            from eemd import eemd
        except ImportError as err:
            raise ImportError(_EEMD_HELP) from err

        def decompose(x):
            return eemd(x, noise_level=rnoise, ensemble=nensemble)

    def run(x):
        imf = np.asarray(decompose(x), dtype=float)
        if imf.ndim == 1:
            imf = imf[None, :]
        if imf.ndim != 2 or x.size not in imf.shape:
            raise ValueError("the decomposition function must return an array "
                             "(modes, samples) for a signal of that many samples")
        if imf.shape[1] != x.size:
            imf = imf.T
        return imf

    return run


# ---------------------------------------------------------------------------
# Instantaneous frequency and amplitude
# ---------------------------------------------------------------------------

def hht_instfreq(imf, fs):
    """Instantaneous frequency and amplitude of each mode, from its analytic signal.

    Parameters
    ----------
    imf : array (k, n), or one mode of n samples.
    fs : sampling frequency in Hz.

    Returns
    -------
    freq : array (k, n) in Hz. The frequency is the change of the unwrapped phase
        from one sample to the next; the last value is repeated so that the array
        is as long as the data. It can be negative.
    amp : array (k, n), the modulus of the analytic signal.
    """
    imf = _modes(imf)
    dt = 1.0 / _positive(fs, "fs")
    h = hilbert(imf, axis=1)
    freq = np.diff(np.unwrap(np.angle(h), axis=1), axis=1) / (2 * np.pi * dt)
    freq = np.concatenate([freq, freq[:, -1:]], axis=1)
    return freq, np.abs(h)


# ---------------------------------------------------------------------------
# Envelopes
# ---------------------------------------------------------------------------

def _extrema(x):
    """Indices of the local maxima and of the local minima of x.

    A flat top or bottom counts as one extremum, placed at its middle. The first
    and the last sample are never extrema.
    """
    first = np.flatnonzero(np.r_[True, x[1:] != x[:-1]])     # start of each run of equal values
    last = np.r_[first[1:] - 1, x.size - 1]
    v = x[first]
    if v.size < 3:
        none = np.empty(0, dtype=np.intp)
        return none, none
    mid = (first[1:-1] + last[1:-1] + 1) // 2
    is_max = (v[1:-1] > v[:-2]) & (v[1:-1] > v[2:])
    is_min = (v[1:-1] < v[:-2]) & (v[1:-1] < v[2:])
    return mid[is_max], mid[is_min]


def _mirror_start(x, imax, imin, nsym=2):
    """Knots that continue the two envelopes before the first sample.

    The extrema nearest the start are reflected about the first extremum, or about
    the first sample when that sample lies beyond the first extremum of the other
    kind (it is then used as an extremum itself). Returns positions and values of
    the added maxima and minima.
    """
    if imax[0] < imin[0]:
        if x[0] > x[imin[0]]:
            centre, kmax, kmin = imax[0], imax[1:nsym + 1], imin[:nsym]
        else:
            centre, kmax, kmin = 0, imax[:nsym], np.r_[0, imin[:nsym - 1]]
    else:
        if x[0] < x[imax[0]]:
            centre, kmax, kmin = imin[0], imax[:nsym], imin[1:nsym + 1]
        else:
            centre, kmax, kmin = 0, np.r_[0, imax[:nsym - 1]], imin[:nsym]
    if centre > 0 and (2 * centre - kmax.max() > 0 or 2 * centre - kmin.max() > 0):
        # the reflection does not reach the start: reflect about the first sample
        centre, kmax, kmin = 0, imax[:nsym], imin[:nsym]
    return 2 * centre - kmax, x[kmax], 2 * centre - kmin, x[kmin]


def _envelope1(x):
    imax, imin = _extrema(x)
    if imax.size + imin.size < 3:
        return np.abs(x), -np.abs(x)
    n = x.size
    t = np.arange(n)
    pmax0, vmax0, pmin0, vmin0 = _mirror_start(x, imax, imin)
    pmax1, vmax1, pmin1, vmin1 = _mirror_start(x[::-1], (n - 1 - imax)[::-1], (n - 1 - imin)[::-1])
    out = []
    for p0, v0, idx, p1, v1 in ((pmax0, vmax0, imax, pmax1, vmax1), (pmin0, vmin0, imin, pmin1, vmin1)):
        pos = np.r_[p0, idx, n - 1 - p1].astype(float)
        val = np.r_[v0, x[idx], v1]
        order = np.argsort(pos, kind="stable")
        out.append(CubicSpline(pos[order], val[order])(t))
    return out[0], out[1]


def hht_envelope(x):
    """Upper and lower envelope of a signal: cubic splines through its maxima and
    through its minima.

    Beyond each end the splines are continued through mirror images of the two
    nearest extrema (Rilling, Flandrin and Goncalves, 2003), so that they do not
    swing away at the ends. A signal with fewer than three extrema gets |x| and
    -|x|.

    Parameters
    ----------
    x : one signal of n samples, or an array (k, n) of modes.

    Returns
    -------
    upper, lower : arrays of the shape of x.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim == 1:
        return _envelope1(_signal(x, "x"))
    x = _modes(x, "x")
    upper = np.empty_like(x)
    lower = np.empty_like(x)
    for i in range(x.shape[0]):
        upper[i], lower[i] = _envelope1(x[i])
    return upper, lower


def _amplitude(imf, kind):
    """Amplitude function of each mode, from its envelopes."""
    if kind == "mean":
        upper, lower = hht_envelope(imf)
        return (upper + np.abs(lower)) / 2
    if kind == "abs":
        return hht_envelope(np.abs(imf))[0]
    raise ValueError("envelope must be 'mean' or 'abs'")


# ---------------------------------------------------------------------------
# Hilbert spectrum
# ---------------------------------------------------------------------------

def _lowpass(order=12, cutoff=0.1):
    """Low-pass FIR filter: a sinc truncated by a Hamming window, with unit gain at
    zero frequency. cutoff is a fraction of half the sampling frequency."""
    k = np.arange(order + 1)
    b = cutoff * np.sinc(cutoff * (k - order / 2)) * (0.54 - 0.46 * np.cos(2 * np.pi * k / order))
    return b / b.sum()


def _smooth(x, b):
    """Filter the rows of x forwards and backwards (no time shift)."""
    pad = 3 * (b.size - 1)
    if x.shape[1] <= pad:
        raise ValueError(f"smoothing needs more than {pad} samples")
    return filtfilt(b, [1.0], x, axis=1, padtype="odd", padlen=pad)


def hht_spectrum(imf, fs, fbin, minf, maxf, smooth=True, quantity="amplitude"):
    """Hilbert time-frequency spectrum of a set of modes.

    At each time step, the amplitude of every mode is added to the frequency bin
    that holds the instantaneous frequency of that mode.

    Parameters
    ----------
    imf : array (k, n) of modes. Leave the residue out.
    fs : sampling frequency in Hz.
    fbin : number of frequency bins.
    minf, maxf : centre of the first bin, and upper limit of the frequency axis, in Hz.
    smooth : smooth amplitude and frequency over time before binning (13-point
        low-pass filter, cut-off at 0.05 of the sampling frequency).
    quantity : 'amplitude' adds the amplitude, 'energy' its square.

    Returns
    -------
    p : array (n - 1, fbin), time by frequency.
    f : centres of the frequency bins, minf + (0 .. fbin-1) * (maxf - minf) / fbin.
    t : time of each row in seconds, starting at 0.
    """
    imf = _modes(imf)
    dt = 1.0 / _positive(fs, "fs")
    fbin = _count(fbin, "fbin")
    minf, maxf = float(minf), float(maxf)
    if not maxf > minf:
        raise ValueError("maxf must be greater than minf")
    if quantity not in ("amplitude", "energy"):
        raise ValueError("quantity must be 'amplitude' or 'energy'")
    k, n = imf.shape
    df = (maxf - minf) / fbin

    h = hilbert(imf, axis=1)
    a = np.abs(h)
    omg = np.abs(np.diff(np.unwrap(np.angle(h), axis=1), axis=1)) / (2 * np.pi * dt)
    if smooth:
        b = _lowpass()
        a = _smooth(a, b)
        omg = _smooth(omg, b)
    a = a[:, :n - 1]
    if quantity == "energy":
        a = a * a

    col = np.floor((omg - minf) / df + 0.5)
    ok = (col >= 0) & (col < fbin)
    row = np.broadcast_to(np.arange(n - 1), (k, n - 1))
    p = np.zeros((n - 1, fbin))
    np.add.at(p, (row[ok], col[ok].astype(np.intp)), a[ok])
    f = minf + np.arange(fbin) * df
    t = np.arange(n - 1) * dt
    return p, f, t


def hht_marginal(p, fs):
    """Marginal spectrum: the Hilbert spectrum summed over time, times the sampling
    interval. p is the array (time, frequency) from hht_spectrum or eemd_hht."""
    p = np.asarray(p, dtype=float)
    if p.ndim != 2:
        raise ValueError("p must be an array (time, frequency)")
    return p.sum(axis=0) / _positive(fs, "fs")


def eemd_hht(s, rnoise, nensemble, fs, fbin, minf, maxf, graph_option=0, *,
             decompose=None, smooth=True, residue=False, quantity="amplitude"):
    """Hilbert time-frequency spectrum of a signal: ensemble EMD, then hht_spectrum.

    Parameters
    ----------
    s : one time series.
    rnoise : amplitude of the added noise, as a fraction of the standard deviation
        of the signal (for example 0.1).
    nensemble : number of noise realisations.
    fs, fbin, minf, maxf, smooth, quantity : as in hht_spectrum.
    graph_option : 1 draws the spectrum (needs matplotlib).
    decompose : function that returns the modes of a signal as rows, residue last.
        The default is eemd() of 'EEMD for Python' with rnoise and nensemble.
    residue : include the residue (the last mode) in the spectrum. Version 1.0 of
        the MATLAB function did.

    Returns
    -------
    p, f, t : as hht_spectrum.
    """
    s = _signal(s, "s")
    imf = _decomposer(decompose, rnoise, nensemble)(s)
    if not residue:
        imf = imf[:-1]
    if imf.shape[0] == 0:
        raise ValueError("the decomposition returned no mode besides the residue")
    p, f, t = hht_spectrum(imf, fs, fbin, minf, maxf, smooth=smooth, quantity=quantity)
    if graph_option:
        from ._plot import show_hht
        show_hht(p, f, t)
    return p, f, t


# ---------------------------------------------------------------------------
# Holo-Hilbert spectrum
# ---------------------------------------------------------------------------

def holo_emd(data, fs, rnoise=0.1, nensemble=100, *, decompose=None, envelope="mean"):
    """Two layers of ensemble EMD: the signal, then the amplitude function of each
    of its modes.

    Parameters
    ----------
    data : one time series of n samples.
    fs : sampling frequency in Hz.
    rnoise : amplitude of the added noise, as a fraction of the standard deviation
        of the series that is decomposed.
    nensemble : number of noise realisations.
    decompose : function that returns the modes of a signal as rows, residue last.
        The default is eemd() of 'EEMD for Python' with rnoise and nensemble.
    envelope : how the amplitude function of a mode is formed.
        'mean' - half the sum of the upper envelope and the absolute lower envelope
                 (version 1.0 of the MATLAB function).
        'abs'  - the upper envelope of the absolute value of the mode, as
                 described by Huang et al. (2016).

    Returns
    -------
    A named tuple (fm1, am1, fm2, am2, imf1, imf2). With K modes besides the
    residue in the first layer:
    fm1 : array (K, n), instantaneous frequency of each mode of the signal, in Hz
        (the carrier frequency).
    am1 : array (K, n), amplitude function of each mode.
    fm2 : list of K arrays (k2, n): instantaneous frequency of each mode of am1[i]
        (the amplitude-modulation frequency).
    am2 : list of K arrays (k2, n): amplitude function of each mode of am1[i].
    imf1 : array (K + 1, n), modes of the signal, residue last.
    imf2 : list of K arrays (k2 + 1, n), modes of am1[i], residue last.
    """
    data = _signal(data)
    fs = _positive(fs, "fs")
    run = _decomposer(decompose, rnoise, nensemble)

    def layer(x):
        imf = run(x)
        osc = imf[:-1]
        if osc.shape[0] == 0:
            empty = np.zeros((0, x.size))
            return imf, empty, empty
        return imf, np.abs(hht_instfreq(osc, fs)[0]), _amplitude(osc, envelope)

    imf1, fm1, am1 = layer(data)
    imf2, fm2, am2 = [], [], []
    for i in range(am1.shape[0]):
        imf, fm, am = layer(am1[i])
        imf2.append(imf)
        fm2.append(fm)
        am2.append(am)
    return HoloEMD(fm1, am1, fm2, am2, imf1, imf2)


def holo_spectrogram(fm1, fm2, am2, min_am, max_am, min_fm, max_fm, am_bins, fm_bins):
    """Holo-Hilbert spectrum from the output of holo_emd.

    At each time step, the squared amplitude of every second-layer mode is added to
    the cell given by the carrier frequency (fm1) and by the amplitude-modulation
    frequency of that mode (fm2). Values outside the two frequency ranges are left
    out.

    Parameters
    ----------
    fm1, fm2, am2 : from holo_emd.
    min_am, max_am : range of the amplitude-modulation frequency axis, in Hz.
    min_fm, max_fm : range of the carrier frequency axis, in Hz.
    am_bins, fm_bins : number of bins on each axis.

    Returns
    -------
    fm_scale : fm_bins + 1 edges of the carrier frequency bins.
    am_scale : am_bins + 1 edges of the amplitude-modulation frequency bins.
    spectro_matrix : array (fm_bins, am_bins, K), one layer for each mode of the
        signal. Sum over the last axis for the spectrum of the whole signal.
    """
    fm1 = _modes(fm1, "fm1")
    am_bins = _count(am_bins, "am_bins")
    fm_bins = _count(fm_bins, "fm_bins")
    min_am, max_am, min_fm, max_fm = float(min_am), float(max_am), float(min_fm), float(max_fm)
    if not (max_am > min_am and max_fm > min_fm):
        raise ValueError("each maximum must be greater than its minimum")
    nimf1, n = fm1.shape
    if len(fm2) != nimf1 or len(am2) != nimf1:
        raise ValueError("fm2 and am2 must have one entry for each row of fm1")

    step_fm = (max_fm - min_fm) / fm_bins
    step_am = (max_am - min_am) / am_bins
    fm_scale = min_fm + np.arange(fm_bins + 1) * step_fm
    am_scale = min_am + np.arange(am_bins + 1) * step_am
    spectro_matrix = np.zeros((fm_bins, am_bins, nimf1))

    for i in range(nimf1):
        fm_i = np.asarray(fm2[i], dtype=float).reshape(-1, n)
        am_i = np.asarray(am2[i], dtype=float).reshape(-1, n)
        if fm_i.shape != am_i.shape:
            raise ValueError("fm2 and am2 do not match")
        x = np.floor((fm1[i] - min_fm) / step_fm)
        x_ok = (x >= 0) & (x < fm_bins)
        for j in range(fm_i.shape[0]):
            y = np.floor((fm_i[j] - min_am) / step_am)
            ok = x_ok & (y >= 0) & (y < am_bins)
            np.add.at(spectro_matrix[:, :, i], (x[ok].astype(np.intp), y[ok].astype(np.intp)), am_i[j, ok] ** 2)
    return fm_scale, am_scale, spectro_matrix


def hhsa(data, fs, rnoise=0.1, nensemble=100, maxf=None, *, am_bins=50, fm_bins=100,
         decompose=None, envelope="mean"):
    """Holo-Hilbert spectrum of a signal: holo_emd, then holo_spectrogram.

    Parameters
    ----------
    data, fs, rnoise, nensemble, decompose, envelope : as in holo_emd.
    maxf : upper limit of the carrier frequency axis, in Hz. The amplitude-modulation
        axis ends at half of it. Without maxf the axes end at fs/4 and fs/8.
    am_bins, fm_bins : number of bins on each axis.

    Returns
    -------
    A named tuple (spectrum, fm, am, layers).
    spectrum : array (am_bins, fm_bins): rows are amplitude-modulation frequency,
        columns are carrier frequency.
    fm, am : centres of the bins, in Hz.
    layers : the output of holo_emd.
    """
    fs = _positive(fs, "fs")
    if maxf is None:
        max_fm, max_am = fs / 4, fs / 8
    else:
        max_fm, max_am = _positive(maxf, "maxf"), _positive(maxf, "maxf") / 2
    layers = holo_emd(data, fs, rnoise, nensemble, decompose=decompose, envelope=envelope)
    fm_scale, am_scale, parts = holo_spectrogram(layers.fm1, layers.fm2, layers.am2,
                                                 0.0, max_am, 0.0, max_fm, am_bins, fm_bins)
    spectrum = parts.sum(axis=2).T
    fm = (fm_scale[:-1] + fm_scale[1:]) / 2
    am = (am_scale[:-1] + am_scale[1:]) / 2
    return HHSA(spectrum, fm, am, layers)
