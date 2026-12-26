function [spectrum, fm, am, layers] = hhsa(data, fs, rnoise, nensemble, maxf, varargin)
%HHSA  Holo-Hilbert spectrum of a signal.
%
%   [spectrum, fm, am, layers] = hhsa(data, fs)
%   [...] = hhsa(data, fs, rnoise, nensemble, maxf)
%   [...] = hhsa(data, fs, rnoise, nensemble, maxf, 'name', value, ...)
%
%   Runs HOLO_EMD and HOLO_SPECTROGRAM and adds up the modes.
%
%   data       one time series
%   fs         sampling frequency in Hz
%   rnoise     noise amplitude for the ensemble EMD (default 0.1)
%   nensemble  number of noise realisations (default 100)
%   maxf       upper limit of the carrier frequency axis, in Hz. The
%              amplitude-modulation axis ends at half of it. Without maxf (or
%              with []) the axes end at fs/4 and fs/8.
%
%   Options:
%   'am_bins'    number of amplitude-modulation frequency bins (default 50)
%   'fm_bins'    number of carrier frequency bins (default 100)
%   'decompose', 'envelope'   as in HOLO_EMD
%
%   spectrum   am_bins by fm_bins: rows are amplitude-modulation frequency,
%              columns are carrier frequency
%   fm, am     centres of the bins, in Hz
%   layers     structure with the output of HOLO_EMD: fm1, am1, fm2, am2,
%              imf1, imf2
%
%   Example:
%       fs = 100;
%       t = (1/fs:1/fs:10)';
%       s = sin(2*pi*10*t) .* sin(2*pi*t);
%       [spectrum, fm, am] = hhsa(s, fs, 0.2, 100, 20);
%
%   See also PLOT_HHSA, HOLO_EMD, HOLO_SPECTROGRAM.

%   Licence: see the LICENSE file.

if nargin < 3 || isempty(rnoise)
    rnoise = 0.1;
end
if nargin < 4 || isempty(nensemble)
    nensemble = 100;
end
if nargin < 5
    maxf = [];
end
opt = struct('am_bins', 50, 'fm_bins', 100, 'decompose', [], 'envelope', 'mean');
opt = hht_options_(opt, varargin, 'hhsa');
if ~isscalar(fs) || ~(fs > 0) || ~isfinite(fs)
    error('hht:input', 'fs must be a positive number.');
end
if isempty(maxf)
    max_fm = fs / 4;
    max_am = fs / 8;
elseif isscalar(maxf) && maxf > 0 && isfinite(maxf)
    max_fm = maxf;
    max_am = maxf / 2;
else
    error('hht:input', 'maxf must be a positive number.');
end

layers = struct();
[layers.fm1, layers.am1, layers.fm2, layers.am2, layers.imf1, layers.imf2] = ...
    holo_emd(data, fs, rnoise, nensemble, 'decompose', opt.decompose, 'envelope', opt.envelope);
[fm_scale, am_scale, parts] = holo_spectrogram(layers.fm1, layers.fm2, layers.am2, ...
    0, max_am, 0, max_fm, opt.am_bins, opt.fm_bins);
spectrum = sum(parts, 3)';
fm = (fm_scale(1:end-1) + fm_scale(2:end)) / 2;
am = (am_scale(1:end-1) + am_scale(2:end))' / 2;
end
