function [fm_scale, am_scale, spectro_matrix] = holo_spectrogram(fm1, fm2, am2, min_am, max_am, min_fm, max_fm, am_bins, fm_bins)
%HOLO_SPECTROGRAM  Holo-Hilbert spectrum from the output of HOLO_EMD.
%
%   [fm_scale, am_scale, spectro_matrix] = holo_spectrogram(fm1, fm2, am2, ...
%       min_am, max_am, min_fm, max_fm, am_bins, fm_bins)
%
%   At each time step, the squared amplitude of every second-layer mode is
%   added to the cell given by the carrier frequency (fm1) and by the
%   amplitude-modulation frequency of that mode (fm2). Values outside the
%   two frequency ranges are left out.
%
%   fm1, fm2, am2    from HOLO_EMD
%   min_am, max_am   range of the amplitude-modulation frequency axis, in Hz
%   min_fm, max_fm   range of the carrier frequency axis, in Hz
%   am_bins, fm_bins number of bins on each axis
%
%   fm_scale         fm_bins+1 edges of the carrier frequency bins
%   am_scale         am_bins+1 edges of the amplitude-modulation bins
%   spectro_matrix   fm_bins by am_bins by K, one page for each mode of the
%                    signal. sum(spectro_matrix, 3)' is the spectrum of the
%                    whole signal, with the carrier frequency along the
%                    columns.
%
%   Example:
%       fs = 100;
%       t = (1/fs:1/fs:10)';
%       s = sin(2*pi*10*t) .* sin(2*pi*t);
%       [fm1, am1, fm2, am2] = holo_emd(s, fs, 0.2, 100);
%       [fm_scale, am_scale, m] = holo_spectrogram(fm1, fm2, am2, 0, 10, 0, 20, 50, 100);
%       spectrum = sum(m, 3)';
%
%   See also HOLO_EMD, HHSA, PLOT_HHSA.

%   Licence: see the LICENSE file.

fm1 = hht_modes_(fm1, 'fm1');
[n, nimf1] = size(fm1);
if ~iscell(fm2) || ~iscell(am2) || numel(fm2) ~= nimf1 || numel(am2) ~= nimf1
    error('hht:input', 'fm2 and am2 must be cell arrays with one cell for each column of fm1.');
end
if ~isscalar(am_bins) || am_bins < 1 || am_bins ~= fix(am_bins) || ...
        ~isscalar(fm_bins) || fm_bins < 1 || fm_bins ~= fix(fm_bins)
    error('hht:input', 'am_bins and fm_bins must be positive whole numbers.');
end
if ~(max_am > min_am) || ~(max_fm > min_fm)
    error('hht:input', 'Each maximum must be greater than its minimum.');
end

step_fm = (max_fm - min_fm) / fm_bins;
fm_scale = min_fm + (0:fm_bins) * step_fm;
step_am = (max_am - min_am) / am_bins;
am_scale = min_am + (0:am_bins) * step_am;
spectro_matrix = zeros(fm_bins, am_bins, nimf1);

for i = 1:nimf1
    fm_i = fm2{i};
    am_i = am2{i};
    if isempty(fm_i)
        continue
    end
    if ~isequal(size(fm_i), size(am_i)) || size(fm_i, 1) ~= n
        error('hht:input', 'fm2{%d} and am2{%d} must both have %d rows and the same number of columns.', i, i, n);
    end
    x = floor((fm1(:, i) - min_fm) / step_fm) + 1;
    x_ok = x >= 1 & x <= fm_bins;
    page = zeros(fm_bins, am_bins);
    for j = 1:size(fm_i, 2)
        y = floor((fm_i(:, j) - min_am) / step_am) + 1;
        ok = x_ok & y >= 1 & y <= am_bins;
        if any(ok)
            page = page + accumarray([x(ok), y(ok)], am_i(ok, j).^2, [fm_bins, am_bins]);
        end
    end
    spectro_matrix(:, :, i) = page;
end
end
