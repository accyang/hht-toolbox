function varargout = plot_HHSA(data, fs, rnoise, nensemble, maxf, caxis_lim, varargin)
%PLOT_HHSA  Compute and draw the Holo-Hilbert spectrum of a signal.
%
%   plot_HHSA(data, fs)
%   plot_HHSA(data, fs, rnoise, nensemble, maxf, caxis_lim)
%   plot_HHSA(data, fs, rnoise, nensemble, maxf, caxis_lim, 'name', value, ...)
%   [spectrum, fm, am, layers] = plot_HHSA(...)
%
%   data       one time series
%   fs         sampling frequency in Hz
%   rnoise     noise amplitude for the ensemble EMD (default 0.1)
%   nensemble  number of noise realisations (default 100)
%   maxf       upper limit of the carrier frequency axis; see HHSA
%   caxis_lim  upper limit of the colour axis; 0 (default) leaves it to the
%              data
%
%   Options and outputs are those of HHSA.
%
%   Example:
%       fs = 100;                              % sampling rate
%       t = (1/fs:1/fs:10)';                   % ten seconds
%       s = sin(2*pi*10*t) .* sin(2*pi*t);     % 10 Hz carrier, modulated
%       plot_HHSA(s, fs, 0.2, 100, 20)
%
%   See also HHSA, HOLO_EMD, HOLO_SPECTROGRAM.

%   Licence: see the LICENSE file.

if nargin < 3
    rnoise = [];
end
if nargin < 4
    nensemble = [];
end
if nargin < 5
    maxf = [];
end
if nargin < 6 || isempty(caxis_lim)
    caxis_lim = 0;
end
[spectrum, fm, am, layers] = hhsa(data, fs, rnoise, nensemble, maxf, varargin{:});

pcolor(fm, am, spectrum);
shading interp;
xlabel('Carrier frequency (Hz)');
ylabel('Amplitude-modulation frequency (Hz)');
colormap(jet);
if caxis_lim > 0
    set(gca, 'CLim', [0 caxis_lim]);
end
colorbar;

if nargout > 0
    varargout = {spectrum, fm, am, layers};
end
end
