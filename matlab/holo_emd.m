function [fm1, am1, fm2, am2, imf1, imf2] = holo_emd(data, fs, rnoise, nensemble, varargin)
%HOLO_EMD  Two layers of ensemble EMD for Holo-Hilbert spectral analysis.
%
%   [fm1, am1, fm2, am2, imf1, imf2] = holo_emd(data, fs, rnoise, nensemble)
%   [...] = holo_emd(data, fs, rnoise, nensemble, 'name', value, ...)
%
%   The signal is decomposed into modes. The amplitude function (envelope)
%   of each mode is then decomposed in the same way.
%
%   data       one time series of n samples
%   fs         sampling frequency in Hz
%   rnoise     amplitude of the added noise, as a fraction of the standard
%              deviation of the series that is decomposed (default 0.1)
%   nensemble  number of noise realisations (default 100)
%
%   Options:
%   'decompose'  function handle that returns the modes of a signal as
%                columns, residue last. Default: eemd.m of Y.-H. Wang, which
%                must be on the path, called as eemd(x, rnoise, nensemble, 0).
%   'envelope'   how the amplitude function of a mode is formed:
%                'mean' (default) half the sum of the upper envelope and the
%                       absolute lower envelope, as in version 1.0
%                'abs'  the upper envelope of the absolute value of the mode,
%                       as described by Huang et al. (2016)
%
%   With K modes besides the residue in the first layer:
%   fm1   n by K, instantaneous frequency of each mode of the signal, in Hz
%         (the carrier frequency)
%   am1   n by K, amplitude function of each mode
%   fm2   K by 1 cell; fm2{i} is n by k2, the instantaneous frequency of each
%         mode of am1(:,i) (the amplitude-modulation frequency)
%   am2   K by 1 cell; am2{i} is n by k2, the amplitude function of each mode
%         of am1(:,i)
%   imf1  n by K+1, modes of the signal, residue last
%   imf2  K by 1 cell; imf2{i} is n by k2+1, modes of am1(:,i), residue last
%
%   Example:
%       fs = 100;                              % sampling rate
%       t = (1/fs:1/fs:10)';                   % ten seconds
%       s = sin(2*pi*10*t) .* sin(2*pi*t);     % 10 Hz carrier, modulated
%       [fm1, am1, fm2, am2] = holo_emd(s, fs, 0.2, 100);
%       [fm_scale, am_scale, m] = holo_spectrogram(fm1, fm2, am2, 0, 10, 0, 20, 50, 100);
%
%   Reference: Huang NE, Hu K, Yang AC, et al. On Holo-Hilbert spectral
%   analysis: a full informational spectral representation for nonlinear and
%   non-stationary data. Philos Trans A Math Phys Eng Sci 2016;374:20150206.
%
%   See also HOLO_SPECTROGRAM, HHSA, PLOT_HHSA, HHT_ENVELOPE, HHT_INSTFREQ.

%   Licence: see the LICENSE file.

if nargin < 3 || isempty(rnoise)
    rnoise = 0.1;
end
if nargin < 4 || isempty(nensemble)
    nensemble = 100;
end
opt = hht_options_(struct('decompose', [], 'envelope', 'mean'), varargin, 'holo_emd');
if ~ischar(opt.envelope) || ~any(strcmp(opt.envelope, {'mean', 'abs'}))
    error('hht:input', 'envelope must be ''mean'' or ''abs''.');
end
data = hht_signal_(data, 'data');
if ~isscalar(fs) || ~(fs > 0) || ~isfinite(fs)
    error('hht:input', 'fs must be a positive number.');
end
run = hht_decomposer_(opt.decompose, rnoise, nensemble);

% First layer: the signal
[imf1, fm1, am1] = layer_(run, data, fs, opt.envelope);

% Second layer: the amplitude function of each mode
nimf1 = size(am1, 2);
imf2 = cell(nimf1, 1);
fm2 = cell(nimf1, 1);
am2 = cell(nimf1, 1);
for i = 1:nimf1
    [imf2{i}, fm2{i}, am2{i}] = layer_(run, am1(:, i), fs, opt.envelope);
end
end

function [imf, fm, am] = layer_(run, x, fs, kind)
imf = run(x);
osc = imf(:, 1:end-1);
if isempty(osc)
    fm = zeros(numel(x), 0);
    am = zeros(numel(x), 0);
    return
end
fm = abs(hht_instfreq(osc, fs));
if strcmp(kind, 'mean')
    [upper, lower] = hht_envelope(osc);
    am = (upper + abs(lower)) / 2;
else
    am = hht_envelope(abs(osc));
end
end
