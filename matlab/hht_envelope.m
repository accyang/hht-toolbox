function [upper, lower] = hht_envelope(x)
%HHT_ENVELOPE  Upper and lower envelope of a signal.
%
%   [upper, lower] = hht_envelope(x)
%
%   x      one signal as a vector, or an array with one column for each mode
%   upper  cubic spline through the maxima
%   lower  cubic spline through the minima
%
%   Beyond each end the splines are continued through mirror images of the
%   two nearest extrema (Rilling, Flandrin and Goncalves, 2003), so that
%   they do not swing away at the ends. A flat top or bottom counts as one
%   extremum, at its middle. A signal with fewer than three extrema gets
%   |x| and -|x|.
%
%   See also HOLO_EMD, HHT_INSTFREQ.

%   Licence: see the LICENSE file.

shape = size(x);
x = hht_modes_(x, 'x');
upper = zeros(size(x));
lower = zeros(size(x));
for c = 1:size(x, 2)
    [upper(:, c), lower(:, c)] = envelope1_(x(:, c));
end
upper = reshape(upper, shape);
lower = reshape(lower, shape);
end

function [upper, lower] = envelope1_(x)
[imax, imin] = extrema_(x);
if numel(imax) + numel(imin) < 3
    upper = abs(x);
    lower = -abs(x);
    return
end
n = numel(x);
t = (1:n)';
[pmax0, vmax0, pmin0, vmin0] = mirror_start_(x, imax, imin, 2);
[pmax1, vmax1, pmin1, vmin1] = mirror_start_(x(n:-1:1), n + 1 - imax(end:-1:1), n + 1 - imin(end:-1:1), 2);
upper = through_([pmax0; imax; n + 1 - pmax1], [vmax0; x(imax); vmax1], t);
lower = through_([pmin0; imin; n + 1 - pmin1], [vmin0; x(imin); vmin1], t);
end

function y = through_(pos, val, t)
[pos, order] = sort(pos);
y = interp1(pos, val(order), t, 'spline');
end

function [imax, imin] = extrema_(x)
% Local maxima and minima. Samples of equal value that follow each other
% form one run; a run that is higher (lower) than both its neighbours is a
% maximum (minimum) at its middle. The two ends are never extrema.
n = numel(x);
first = find([true; x(2:n) ~= x(1:n-1)]);
last = [first(2:end) - 1; n];
v = x(first);
if numel(v) < 3
    imax = zeros(0, 1);
    imin = zeros(0, 1);
    return
end
mid = floor((first(2:end-1) + last(2:end-1) + 1) / 2);
imax = mid(v(2:end-1) > v(1:end-2) & v(2:end-1) > v(3:end));
imin = mid(v(2:end-1) < v(1:end-2) & v(2:end-1) < v(3:end));
end

function [pmax, vmax, pmin, vmin] = mirror_start_(x, imax, imin, nsym)
% Knots that continue the two envelopes before the first sample. The extrema
% nearest the start are reflected about the first extremum, or about the
% first sample when that sample lies beyond the first extremum of the other
% kind (it is then used as an extremum itself).
if imax(1) < imin(1)
    if x(1) > x(imin(1))
        centre = imax(1);
        kmax = imax(2:min(end, nsym + 1));
        kmin = imin(1:min(end, nsym));
    else
        centre = 1;
        kmax = imax(1:min(end, nsym));
        kmin = [1; imin(1:min(end, nsym - 1))];
    end
else
    if x(1) < x(imax(1))
        centre = imin(1);
        kmax = imax(1:min(end, nsym));
        kmin = imin(2:min(end, nsym + 1));
    else
        centre = 1;
        kmax = [1; imax(1:min(end, nsym - 1))];
        kmin = imin(1:min(end, nsym));
    end
end
if centre > 1 && (2*centre - max(kmax) > 1 || 2*centre - max(kmin) > 1)
    % the reflection does not reach the start: reflect about the first sample
    centre = 1;
    kmax = imax(1:min(end, nsym));
    kmin = imin(1:min(end, nsym));
end
pmax = 2*centre - kmax;
vmax = x(kmax);
pmin = 2*centre - kmin;
vmin = x(kmin);
end
