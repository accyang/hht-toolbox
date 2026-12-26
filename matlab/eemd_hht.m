function [p, f, t] = eemd_hht(s, rnoise, nensemble, fs, fbin, minf, maxf, graph_option, varargin)
%EEMD_HHT  Hilbert time-frequency spectrum of a signal (Hilbert-Huang transform).
%
%   [p, f, t] = eemd_hht(s, rnoise, nensemble, fs, fbin, minf, maxf)
%   [p, f, t] = eemd_hht(s, rnoise, nensemble, fs, fbin, minf, maxf, graph_option)
%   [p, f, t] = eemd_hht(..., graph_option, 'name', value, ...)
%
%   The signal is decomposed by ensemble empirical mode decomposition, and
%   the amplitude of every mode is placed at its instantaneous frequency
%   (see HHT_SPECTRUM).
%
%   s             one time series
%   rnoise        amplitude of the added noise, as a fraction of the standard
%                 deviation of the signal (for example 0.1)
%   nensemble     number of noise realisations
%   fs            sampling frequency in Hz
%   fbin          number of frequency bins
%   minf, maxf    centre of the first bin and upper limit of the frequency
%                 axis, in Hz
%   graph_option  1 draws the spectrum; 0 (default) does not
%
%   Options:
%   'decompose'   function handle that returns the modes of a signal as
%                 columns, residue last. Default: eemd.m of Y.-H. Wang, which
%                 must be on the path, called as eemd(s, rnoise, nensemble, 0).
%   'smooth'      true (default) or false, as in HHT_SPECTRUM
%   'residue'     true includes the residue (the last mode) in the spectrum,
%                 as version 1.0 of this function did. Default false.
%   'quantity'    'amplitude' (default) or 'energy', as in HHT_SPECTRUM
%
%   p   n-1 by fbin array, time by frequency
%   f   centres of the frequency bins
%   t   time of each row of p in seconds, starting at 0
%
%   Example:
%       fs = 100;
%       t = (1/fs:1/fs:10)';
%       s = sin(2*pi*10*t);
%       [p, f, t] = eemd_hht(s, 0.05, 100, fs, 200, 0, 20, 1);
%
%   References: Huang et al., Proc R Soc Lond A 1998;454:903-995.
%   Wu and Huang, Adv Adapt Data Anal 2009;1:1-41.
%
%   See also HHT_SPECTRUM, HHT_MARGINAL, HHSA.

%   Licence: see the LICENSE file.

if nargin < 8 || isempty(graph_option)
    graph_option = 0;
end
opt = struct('decompose', [], 'smooth', true, 'residue', false, 'quantity', 'amplitude');
opt = hht_options_(opt, varargin, 'eemd_hht');
s = hht_signal_(s, 's');
run = hht_decomposer_(opt.decompose, rnoise, nensemble);
imf = run(s);
if ~opt.residue
    imf = imf(:, 1:end-1);
end
if isempty(imf)
    error('hht:decomposition', 'The decomposition returned no mode besides the residue.');
end
[p, f, t] = hht_spectrum(imf, fs, fbin, minf, maxf, 'smooth', opt.smooth, 'quantity', opt.quantity);

if graph_option == 1
    df = f(2) - f(1);
    top = mean(p(:)) + std(p(:));
    imagesc(t, f, p');
    set(gca, 'YDir', 'normal', 'TickDir', 'out');
    if top > 0
        set(gca, 'CLim', [0 top]);
    end
    ylim([f(1) - df/2, f(end) + df/2]);
    xlabel('Time (s)');
    ylabel('Frequency (Hz)');
    colorbar;
end
end
