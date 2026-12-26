function [p, f, t] = hht_spectrum(imf, fs, fbin, minf, maxf, varargin)
%HHT_SPECTRUM  Hilbert time-frequency spectrum of a set of modes.
%
%   [p, f, t] = hht_spectrum(imf, fs, fbin, minf, maxf)
%   [p, f, t] = hht_spectrum(..., 'smooth', false, 'quantity', 'energy')
%
%   At each time step, the amplitude of every mode is added to the frequency
%   bin that holds the instantaneous frequency of that mode.
%
%   imf    array with one column for each mode (n samples by k modes).
%          Leave the residue out.
%   fs     sampling frequency in Hz
%   fbin   number of frequency bins
%   minf   centre of the first bin, in Hz
%   maxf   upper limit of the frequency axis, in Hz
%
%   Options:
%   'smooth'    true (default) smooths amplitude and frequency over time
%               before binning, with a 13-point low-pass filter (cut-off at
%               0.05 of the sampling frequency)
%   'quantity'  'amplitude' (default) adds the amplitude, 'energy' its square
%
%   p      n-1 by fbin array, time by frequency
%   f      centres of the frequency bins: minf + (0:fbin-1)*(maxf-minf)/fbin
%   t      time of each row of p in seconds, starting at 0
%
%   See also EEMD_HHT, HHT_MARGINAL, HHT_INSTFREQ.

%   Licence: see the LICENSE file.

opt = hht_options_(struct('smooth', true, 'quantity', 'amplitude'), varargin, 'hht_spectrum');
imf = hht_modes_(imf, 'imf');
if ~isscalar(fs) || ~(fs > 0) || ~isfinite(fs)
    error('hht:input', 'fs must be a positive number.');
end
if ~isscalar(fbin) || fbin < 1 || fbin ~= fix(fbin)
    error('hht:input', 'fbin must be a positive whole number.');
end
if ~(maxf > minf)
    error('hht:input', 'maxf must be greater than minf.');
end
if ~any(strcmp(opt.quantity, {'amplitude', 'energy'}))
    error('hht:input', 'quantity must be ''amplitude'' or ''energy''.');
end
[n, k] = size(imf);
dt = 1 / fs;
df = (maxf - minf) / fbin;

h = hht_hilbert_(imf);
a = abs(h);
omg = abs(diff(unwrap(angle(h), [], 1), 1, 1)) / (2*pi*dt);
if opt.smooth
    b = lowpass_(12, 0.1);
    a = smooth_(a, b);
    omg = smooth_(omg, b);
end
a = a(1:n-1, :);
if strcmp(opt.quantity, 'energy')
    a = a .* a;
end

col = floor((omg - minf) / df + 0.5) + 1;
ok = col >= 1 & col <= fbin;
row = repmat((1:n-1)', 1, k);
p = accumarray([row(ok), col(ok)], a(ok), [n-1, fbin]);
f = minf + (0:fbin-1)' * df;
t = (0:n-2)' * dt;
end

function b = lowpass_(order, cutoff)
% Low-pass FIR filter: a sinc truncated by a Hamming window, with unit gain
% at zero frequency. cutoff is a fraction of half the sampling frequency.
k = (0:order)';
u = cutoff * (k - order/2);
s = ones(size(u));
s(u ~= 0) = sin(pi*u(u ~= 0)) ./ (pi*u(u ~= 0));
b = cutoff * s .* (0.54 - 0.46*cos(2*pi*k/order));
b = b / sum(b);
end

function y = smooth_(x, b)
% Filter each column forwards and backwards (no time shift). Each end is
% continued by a point reflection of the data, and the filter starts in the
% state that a constant input would have left.
nb = numel(b);
pad = 3 * (nb - 1);
n = size(x, 1);
if n <= pad
    error('hht:input', 'Smoothing needs more than %d samples.', pad);
end
zi = flipud(cumsum(flipud(b(2:end))));
y = zeros(size(x));
for c = 1:size(x, 2)
    v = [2*x(1, c) - x(pad+1:-1:2, c); x(:, c); 2*x(n, c) - x(n-1:-1:n-pad, c)];
    v = filter(b, 1, v, zi * v(1));
    v = v(end:-1:1);
    v = filter(b, 1, v, zi * v(1));
    v = v(end:-1:1);
    y(:, c) = v(pad+1:pad+n);
end
end
