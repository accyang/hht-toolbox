# Changes

## 1.0.1 — 26 December 2026

Only the text of the README changed (the installation section). The code and its
results are those of version 1.0.0, so docs/VALIDATION.md holds for this version
as well.

## 1.0.0 — 26 December 2026

First public release. The MATLAB functions are a revision of the laboratory's
code of 2019 (`holo_emd`, `holo_spectrogram` and `plot_HHSA`, version 1.0 of
10 April 2019; `eemd_hht`, version 1.0 of September 2019). The Python package
is new.

### Unchanged

- `holo_emd` and `holo_spectrogram` take the same arguments in the same order
  and return the same values as version 1.0 (see docs/VALIDATION.md).
- `eemd_hht` takes the same arguments; with `'residue', true` it returns the
  same spectrum as version 1.0.
- `plot_HHSA` takes the same arguments and uses the same axes and bins.

### Changed

- **`eemd_hht` leaves the residue out of the Hilbert spectrum.** Version 1.0
  included the last mode, which is a trend and has no meaningful instantaneous
  frequency; it added amplitude to the lowest bins. `'residue', true` gives the
  earlier result.
- **Axes returned by `eemd_hht`.** `f` now holds the centres of the `fbin`
  bins, and `t` the time of each of the n−1 rows of the spectrum. Version 1.0
  returned `fbin`+1 and n+1 values, which did not match the size of the
  spectrum. The first `fbin` values of the earlier `f` are the centres.
- **`plot_HHSA` places each value at the centre of its cell.** Version 1.0 drew
  it at the lower edge, half a bin too low on both axes. The axes are labelled
  "Carrier frequency" and "Amplitude-modulation frequency" (before: "Frequency"
  and "Amplitude").
- **`holo_spectrogram` leaves out frequencies below the minimum of an axis.**
  Version 1.0 counted values up to one bin width below a minimum in the first
  bin. With a minimum of 0, as `plot_HHSA` uses, nothing changes.
- **The decomposition is an option.** Every function that decomposes accepts
  `'decompose'` with a function handle. Without it, `eemd.m` is called as
  before.
- **Defaults.** `holo_emd` and `plot_HHSA` may be called with the signal and
  the sampling frequency alone (noise 0.1, 100 realisations, as `plot_HHSA`
  had).
- **No MathWorks toolbox is needed.** The Hilbert transform and the smoothing
  filter are computed by the toolbox itself (version 1.0 used `hilbert`,
  `fir1` and `filtfilt` of the Signal Processing Toolbox). The values agree to
  rounding error.
- **The envelope functions were written anew.** Version 1.0 used functions for
  extrema and end conditions that follow the EMD code of G. Rilling and
  P. Flandrin, and a third-party file, `fah.m`, for the instantaneous
  frequency. They are replaced by `hht_envelope` and `hht_instfreq`, which give
  the same values.
- Invalid input (NaN, fewer than four samples, unknown options, a decomposition
  of the wrong size) is refused with a message.

### Added

- `hhsa`: the Holo-Hilbert spectrum of a signal without drawing it, with the
  centres of the bins.
- `hht_spectrum`: the Hilbert spectrum of modes that are already computed, with
  options for smoothing and for energy instead of amplitude.
- `hht_marginal`, `hht_instfreq`, `hht_envelope`.
- Option `'envelope', 'abs'` of `holo_emd`: the amplitude function as described
  by Huang et al. (2016).
- The Python package `hhttoolbox` with the same functions.
- Tests for both languages against shared reference values, examples, and the
  documents in `docs/`.

### Not carried over

- `plothht` (the three-panel figure with marginal and Fourier spectra) and the
  files of the NASA HHT code it called (`nspdabm`, `mrgnl1`, `mspc`, `hilbtm`,
  `img` and others). `eemd_hht` with `hht_marginal` covers the same ground.
- The experimental folder "MatLab New Holo" of the working directory.
