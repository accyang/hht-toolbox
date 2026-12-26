# Methods

What each function computes, the choices built into it, and where the
computation differs from the description in the method paper. Report these
choices with your results.

Notation: a signal x of n samples at sampling frequency fs; Δt = 1/fs.

## 1. Decomposition

The toolbox takes the decomposition from outside (see README, Install). With
the default, the ensemble EMD of Wang et al. (2014):

- the signal is decomposed `nensemble` times, each time with white Gaussian
  noise of standard deviation `rnoise` times the standard deviation of the
  signal added, and the modes are averaged (Wu and Huang, 2009);
- the number of modes is floor(log2(n)), the last being the residue;
- each mode is sifted ten times;
- the noise is the same series on every call. Every decomposition in the two
  layers of `holo_emd` therefore uses the same noise, scaled to the series
  being decomposed.

The residue (the last mode) is never analysed: it is not a zero-mean
oscillation and has no meaningful instantaneous frequency.

## 2. Instantaneous frequency and amplitude (`hht_instfreq`)

For each mode c(t) the analytic signal z = c + i·H[c] is formed, H being the
Hilbert transform, computed with the discrete Fourier transform (negative
frequencies set to zero, positive ones doubled).

- Amplitude: |z|.
- Frequency at sample k: (φ(k+1) − φ(k)) / (2π Δt), with φ the unwrapped phase
  of z. The value of the last sample repeats that of the one before.

The frequency can be negative. `eemd_hht`, `hht_spectrum` and `holo_emd` take
its absolute value.

This is the plain Hilbert method. It is reliable for a mode whose amplitude
changes slowly compared with its oscillation. Where the amplitude passes
through zero or changes fast, the frequency swings away from the true value;
Huang et al. (2009) describe the problem and normalised alternatives, which
this toolbox does not implement.

## 3. Hilbert spectrum (`hht_spectrum`, `eemd_hht`)

The frequency axis from `minf` to `maxf` is divided into `fbin` bins of width
Δf = (maxf − minf)/fbin, centred at minf + j·Δf for j = 0 … fbin−1. A
frequency is assigned to the nearest centre. Consequences: the first bin
reaches only half a width above `minf`, and frequencies above maxf − Δf/2 are
left out, as are frequencies below minf − Δf/2.

For each time step k = 1 … n−1 and each mode, the amplitude of the mode
(option `quantity`: its square) is added to the bin of its frequency. The
result has n−1 rows (time) and `fbin` columns (frequency).

**Smoothing** (default on). Before binning, amplitude and frequency of each
mode are smoothed over time with a 13-point low-pass filter (Hamming-windowed
sinc, cut-off at 0.1 of the Nyquist frequency, that is 0.05 fs), applied
forwards and backwards so that there is no time shift. The ends are continued
by point reflection over 36 samples. Smoothing needs more than 36 samples.

**Residue.** `eemd_hht` leaves the residue out. Version 1.0 included it; the
option `residue` restores that.

**Marginal spectrum** (`hht_marginal`): the sum of the Hilbert spectrum over
time, multiplied by Δt.

## 4. Envelopes (`hht_envelope`)

The upper envelope is a cubic spline through the local maxima, the lower one
through the local minima.

- **Extrema.** A sample is a maximum if it is larger than both neighbours. A
  run of equal samples that is higher than the samples on either side counts as
  one maximum, at its middle (for an even run, the later of the two middle
  samples). Minima likewise. The first and last sample are never extrema.
- **Ends.** Splines swing away where they have no data to hold them. Each
  envelope is therefore continued beyond each end through mirror images of the
  nearest two extrema, after Rilling, Flandrin and Gonçalvès (2003). The mirror
  is the extremum nearest the end; if the end sample lies beyond the nearest
  extremum of the other kind (for example, the first sample is lower than the
  first minimum when a maximum comes first), the end sample is taken as an
  extremum and is itself the mirror. If the mirror images do not reach the end
  of the data, the end sample is the mirror.
- **Spline.** Not-a-knot cubic spline (MATLAB `interp1(...,'spline')`, SciPy
  `CubicSpline`).
- **Few extrema.** With fewer than three extrema in all, the envelopes are |x|
  and −|x|.

## 5. Two layers of decomposition (`holo_emd`)

1. The signal is decomposed into modes c_j(t), j = 1 … K, and a residue.
2. For each mode: the carrier frequency fm1_j(t) is the absolute instantaneous
   frequency (section 2), and the amplitude function am1_j(t) is formed from
   the envelopes (below).
3. Each amplitude function am1_j(t) is decomposed in the same way into modes
   a_jk(t) and a residue.
4. For each a_jk(t): the amplitude-modulation frequency fm2_jk(t) is its
   absolute instantaneous frequency, and am2_jk(t) its amplitude function.

**Amplitude function** (option `envelope`):

- `'mean'` (default; version 1.0): (upper + |lower|) / 2, with the envelopes of
  section 4. This equals half the distance between the envelopes wherever the
  lower envelope is negative, which is the usual case for a mode.
- `'abs'`: the upper envelope of |c(t)|. This is the construction described by
  Huang et al. (2016): take the absolute value of the mode, find its maxima,
  and pass a spline through them.

Differences from the description in the paper, with either option: the paper
names a natural spline; this toolbox uses a not-a-knot spline and the mirrored
ends of section 4. For the instantaneous frequency the paper refers to earlier
work; this toolbox uses the plain Hilbert method of section 2. The paper allows
further layers; this toolbox computes two.

## 6. Holo-Hilbert spectrum (`holo_spectrogram`, `hhsa`)

The carrier axis from `min_fm` to `max_fm` has `fm_bins` bins, and the
modulation axis from `min_am` to `max_am` has `am_bins` bins. A frequency f
falls in bin floor((f − min)/width); frequencies below the minimum or at or
above the maximum are left out.

For each first-layer mode j, each second-layer mode k and each sample t, the
value am2_jk(t)² is added to the cell (fm1_j(t), fm2_jk(t)).

`holo_spectrogram` returns one page for each first-layer mode, and the edges of
the bins. `hhsa` adds the pages and returns the centres of the bins. Its
default axes run from 0 to fs/4 (carrier) and from 0 to fs/8 (modulation); with
`maxf` they run to maxf and maxf/2.

Points to keep in mind:

- The cells hold sums over time, not densities. They scale with the length of
  the recording and with the bin widths.
- The residue of each second-layer decomposition, which carries the mean level
  of the amplitude, is left out. Only the modulated part of the energy appears.
  In a test (`rnoise` 0.2, 100 realisations, `maxf` 20), a 10 Hz sine of 1000
  samples at 100 Hz (signal energy 500) gave a spectrum that summed to 3.9; the
  same sine modulated by 50% at 1 Hz gave 342, with its peak at 9.9 Hz and
  1.1 Hz.
- A modulation that takes the amplitude through zero appears at twice the
  modulating frequency, because the envelope is the absolute value of the
  modulating wave.
- A modulation cannot be faster than its carrier. Cells where the modulation
  frequency exceeds the carrier frequency have no physical meaning.

## 7. Rounding

Empirical mode decomposition is not a smooth function of its input: whether a
sample counts as an extremum can depend on the last binary digit. A difference
of one unit in the last place in the input can change the slowest modes
visibly. For the first layer this rarely matters. In the second layer, the
input is an envelope computed by a spline, which MATLAB and SciPy evaluate with
different rounding. The second-layer modes of the two languages therefore
differ slightly, and with them the Holo-Hilbert spectrum (see VALIDATION.md for
the size of the difference). Within one language and computer, results repeat
exactly.

The same holds for your data: a signal generated by a formula in MATLAB and by
the same formula in Python can differ in the last digit. Exchange the samples
themselves when you compare results between the two.

## References

- Huang NE, Shen Z, Long SR, et al. The empirical mode decomposition and the
  Hilbert spectrum for nonlinear and non-stationary time series analysis. *Proc
  R Soc Lond A*. 1998;454(1971):903-995.
  [doi:10.1098/rspa.1998.0193](https://doi.org/10.1098/rspa.1998.0193)
- Huang NE, Wu Z, Long SR, Arnold KC, Chen X, Blank K. On instantaneous
  frequency. *Adv Adapt Data Anal*. 2009;1(2):177-229.
  [doi:10.1142/S1793536909000096](https://doi.org/10.1142/S1793536909000096)
- Huang NE, Hu K, Yang AC, et al. On Holo-Hilbert spectral analysis: a full
  informational spectral representation for nonlinear and non-stationary data.
  *Philos Trans A Math Phys Eng Sci*. 2016;374(2065):20150206.
  [doi:10.1098/rsta.2015.0206](https://doi.org/10.1098/rsta.2015.0206)
- Rilling G, Flandrin P, Gonçalvès P. On empirical mode decomposition and its
  algorithms. IEEE-EURASIP Workshop on Nonlinear Signal and Image Processing
  (NSIP-03), Grado, Italy, 2003. (Workshop paper, no DOI.)
- Wang YH, Yeh CH, Young HWV, Hu K, Lo MT. On the computational complexity of
  the empirical mode decomposition algorithm. *Physica A*. 2014;400:159-167.
  [doi:10.1016/j.physa.2014.01.020](https://doi.org/10.1016/j.physa.2014.01.020)
- Wu Z, Huang NE. Ensemble empirical mode decomposition: a noise-assisted data
  analysis method. *Adv Adapt Data Anal*. 2009;1(1):1-41.
  [doi:10.1142/S1793536909000047](https://doi.org/10.1142/S1793536909000047)
