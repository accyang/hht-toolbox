%DEMO_HHSA  Hilbert spectrum and Holo-Hilbert spectrum of a modulated sine.
%
%   Run it from this folder, or from anywhere after adding the matlab folder
%   of the toolbox to the path. eemd.m must be on the path too (see README.md).
%   About 3 seconds.

%   Licence: see the LICENSE file.

addpath(fullfile(fileparts(mfilename('fullpath')), '..'));

fs = 100;                                % sampling frequency in Hz
t = (1/fs:1/fs:10)';                     % ten seconds
s = sin(2*pi*10*t) .* sin(2*pi*t);       % 10 Hz carrier, amplitude modulated at 1 Hz

% Hilbert spectrum: energy against time and frequency
figure;
[p, f] = eemd_hht(s, 0.2, 100, fs, 200, 0, 20, 1);
title('Hilbert spectrum');
[~, k] = max(hht_marginal(p, fs));
fprintf('Marginal spectrum: largest at %.1f Hz\n', f(k));

% Holo-Hilbert spectrum: energy against carrier and modulation frequency
figure;
[spectrum, fm, am] = plot_HHSA(s, fs, 0.2, 100, 20);
title('Holo-Hilbert spectrum');
[~, k] = max(spectrum(:));
[i, j] = ind2sub(size(spectrum), k);
fprintf('Holo-Hilbert spectrum: largest at carrier %.1f Hz, modulation %.1f Hz\n', fm(j), am(i));
% The envelope of this signal is |sin(2*pi*t)|, which repeats twice a second:
% the modulation appears at 2 Hz.
