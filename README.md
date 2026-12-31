# HHT toolbox — Hilbert and Holo-Hilbert spectral analysis for MATLAB and Python

| | |
|---|---|
| Version | 1.0.1 |
| Released | 26 December 2026 |
| From | Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital — <https://precisionpsychiatry.org/> |
| Source | <https://github.com/accyang/hht-toolbox> |
| Web page | <https://precisionpsychiatry.org/tools/hilbert-huang-transform/> |
| Licence | BSD 3-Clause ([LICENSE](LICENSE)) |
| Cite as | See [How to cite](#how-to-cite) |

The Hilbert-Huang transform describes a nonlinear, non-stationary signal by the
instantaneous frequency and amplitude of its intrinsic mode functions (Huang et
al., 1998). Holo-Hilbert spectral analysis (HHSA; Huang et al., 2016) goes one
step further: it decomposes the amplitude of each mode again, and so shows which
slow rhythm modulates which fast rhythm.

The toolbox computes two spectra, in MATLAB and in Python, with the same
function names in both:

- **Hilbert spectrum**: energy against time and frequency.
- **Holo-Hilbert spectrum**: energy against carrier frequency and
  amplitude-modulation frequency.

The MATLAB functions are a revision of the laboratory's code of 2019 and return
the same values (see [docs/VALIDATION.md](docs/VALIDATION.md)).

The toolbox does not contain an empirical mode decomposition. It uses the
ensemble EMD that you install beside it (see [Install](#install)), or any
decomposition function that you pass to it.

## Functions

| Function | What it returns |
|---|---|
| `eemd_hht(s, rnoise, nensemble, fs, fbin, minf, maxf)` | Hilbert spectrum of a signal |
| `hhsa(data, fs, rnoise, nensemble, maxf)` | Holo-Hilbert spectrum of a signal |
| `plot_HHSA(...)` in MATLAB, `plot_hhsa(...)` in Python | The same, and draws it |
| `holo_emd(data, fs, rnoise, nensemble)` | The two layers of decomposition behind `hhsa` |
| `holo_spectrogram(fm1, fm2, am2, ...)` | Holo-Hilbert spectrum from the output of `holo_emd`, with axes of your choice |
| `hht_spectrum(imf, fs, fbin, minf, maxf)` | Hilbert spectrum of modes that you already have |
| `hht_marginal(p, fs)` | Marginal spectrum: the Hilbert spectrum summed over time |
| `hht_instfreq(imf, fs)` | Instantaneous frequency and amplitude of each mode |
| `hht_envelope(x)` | Upper and lower spline envelope |

`rnoise` is the amplitude of the noise that the ensemble EMD adds, as a fraction
of the standard deviation of the signal, and `nensemble` the number of noise
realisations. Arrays of modes have one column for each mode in MATLAB (samples by
modes) and one row for each mode in Python (modes by samples).

## Install

**MATLAB.** Add the `matlab` folder to the path. The code needs no MathWorks
toolbox; it is written for R2017b or later and was tested on R2026a.

```matlab
addpath('path/to/hht-toolbox/matlab');
```

For the decomposition, put `eemd.m` of Y.-H. Wang (the fast EMD/EEMD code) on
the path too. A copy, with its compiled files for Windows and Linux, is in the
folder `matlab/eemd` of
<https://github.com/accyang/causal-decomposition-analysis>. That code is
distributed for educational and academic purposes only.

**Python.** Python 3.9 or later, with NumPy and SciPy. Install from the toolbox
folder:

```bash
pip install .             # NumPy and SciPy
pip install ".[plot]"     # also matplotlib, for the figures
```

For the decomposition, install
[EEMD for Python](https://github.com/accyang/eemd-python) (for educational and
academic purposes only), which gives the same modes as `eemd.m`.

**Another decomposition.** Every function that decomposes takes an option
`decompose`: a function that returns the modes of a signal, with the residue
last. For example, with the `emd` of MATLAB's Signal Processing Toolbox (plain
EMD, without the ensemble):

```matlab
% in a file emd_modes.m
function imf = emd_modes(x)
[imf, residue] = emd(x);
imf = [imf, residue];
end
```

```matlab
[spectrum, fm, am] = hhsa(s, fs, [], [], 20, 'decompose', @emd_modes);
```

The results depend on the decomposition. The comparisons in
[docs/VALIDATION.md](docs/VALIDATION.md) were made with the ensemble EMD named
above.

## Quick start

A 10 Hz sine whose amplitude is modulated by a 1 Hz sine.

MATLAB:

```matlab
fs = 100;                                % sampling frequency in Hz
t = (1/fs:1/fs:10)';                     % ten seconds
s = sin(2*pi*10*t) .* sin(2*pi*t);

[p, f, time] = eemd_hht(s, 0.2, 100, fs, 200, 0, 20, 1);     % 1 = draw
[spectrum, fm, am] = plot_HHSA(s, fs, 0.2, 100, 20);
```

Python:

```python
import numpy as np
from hhttoolbox import eemd_hht, hhsa, plot_hhsa

fs = 100
t = np.arange(1, 1001) / fs
s = np.sin(2 * np.pi * 10 * t) * np.sin(2 * np.pi * t)

p, f, time = eemd_hht(s, 0.2, 100, fs, 200, 0, 20)
result = hhsa(s, fs, 0.2, 100, maxf=20)       # result.spectrum, result.fm, result.am
plot_hhsa(s, fs, 0.2, 100, maxf=20)
```

The Holo-Hilbert spectrum has its largest value at a carrier frequency of 9.7 Hz
and a modulation frequency of 2.1 Hz. The modulation appears at 2 Hz and not at
1 Hz because the envelope of this signal, |sin(2πt)|, repeats twice a second.

`matlab/examples/demo_hhsa.m` and `python/examples/demo_hhsa.py` run this
example.

## Reading the results

- **Report the settings.** The spectra depend on the decomposition, the noise
  amplitude, the number of realisations, and the bins. State them with your
  results, together with the version of this toolbox.
- **The values are sums over time.** A cell of the Holo-Hilbert spectrum is the
  squared amplitude summed over the samples that fall in it. It grows with the
  length of the recording and with the size of the bins. Compare recordings of
  equal length and equal settings, or divide by the number of samples.
- **Only modulation is shown.** The steady part of each amplitude is the residue
  of the second decomposition and is left out. A pure tone therefore gives an
  almost empty Holo-Hilbert spectrum.
- **Instantaneous frequency has limits.** It is computed from the analytic
  signal. Where the amplitude of a mode passes through zero, or changes as fast
  as the mode oscillates, the frequency swings widely (Huang et al., 2009). The
  quick-start signal shows this in its Hilbert spectrum.
- **The noise is the same on every call** with the default decomposition, so a
  result can be repeated exactly on one computer. Between MATLAB and Python the
  second layer of the Holo-Hilbert spectrum agrees closely but not to the last
  digit (see [docs/VALIDATION.md](docs/VALIDATION.md)).

The definitions, and the points where the computation differs from the
description in the paper, are in [docs/METHODS.md](docs/METHODS.md).

## Tests

```matlab
cd path/to/hht-toolbox/matlab/tests
run_tests
```

```bash
python python/tests/test_hhttoolbox.py
```

Both check the same reference values (`testdata/reference.json`). Eight groups
need nothing else; the ninth runs with the ensemble EMD and is skipped where it
is not installed.

## How to cite

The method:

1. Huang NE, Hu K, Yang AC, Chang HC, Jia D, Liang WK, Yeh JR, Kao CL, Juan CH,
   Peng CK, Meijer JH, Wang YH, Long SR, Wu Z. On Holo-Hilbert spectral analysis:
   a full informational spectral representation for nonlinear and non-stationary
   data. *Philos Trans A Math Phys Eng Sci*. 2016;374(2065):20150206.
   [doi:10.1098/rsta.2015.0206](https://doi.org/10.1098/rsta.2015.0206)
2. Huang NE, Shen Z, Long SR, et al. The empirical mode decomposition and the
   Hilbert spectrum for nonlinear and non-stationary time series analysis. *Proc
   R Soc Lond A*. 1998;454(1971):903-995.
   [doi:10.1098/rspa.1998.0193](https://doi.org/10.1098/rspa.1998.0193)
3. Wu Z, Huang NE. Ensemble empirical mode decomposition: a noise-assisted data
   analysis method. *Adv Adapt Data Anal*. 2009;1(1):1-41.
   [doi:10.1142/S1793536909000047](https://doi.org/10.1142/S1793536909000047)

The decomposition, if you use the one named under Install:

4. Wang YH, Yeh CH, Young HWV, Hu K, Lo MT. On the computational complexity of
   the empirical mode decomposition algorithm. *Physica A*. 2014;400:159-167.
   [doi:10.1016/j.physa.2014.01.020](https://doi.org/10.1016/j.physa.2014.01.020)

And the toolbox, with its version, so that others can reproduce your analysis:

> Yang AC. HHT toolbox: Hilbert and Holo-Hilbert spectral analysis for MATLAB
> and Python, version 1.0.1. Laboratory of Precision Psychiatry, National Yang
> Ming Chiao Tung University and Taipei Veterans General Hospital; 2026.
> https://precisionpsychiatry.org/tools/

A machine-readable citation is in [CITATION.cff](CITATION.cff).

## Licence and credit

The toolbox is under the BSD 3-Clause licence (see [LICENSE](LICENSE)). It
contains no code of the decomposition packages named under Install; those keep
their own terms.

The way the envelopes are continued beyond the ends of the data follows Rilling,
Flandrin and Gonçalvès (2003), whose EMD code the 2019 version used for this
step. The functions here were written anew.

The software is provided as it is, without warranty. It is not a medical device
and is not intended for diagnosis or treatment.

## Contact

Questions and bug reports: <https://precisionpsychiatry.org/contact/>

## Contents

```
README.md  LICENSE  CITATION.cff  CHANGELOG.md  VERSION  pyproject.toml
docs/      METHODS.md (definitions), VALIDATION.md (checks that were made)
matlab/    the MATLAB functions, with examples/ and tests/
python/    the Python package hhttoolbox (src/), with examples/ and tests/
testdata/  reference values shared by the two sets of tests, and the script that wrote them
```
