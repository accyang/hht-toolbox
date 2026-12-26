function h = hht_marginal(p, fs)
%HHT_MARGINAL  Marginal spectrum: the Hilbert spectrum summed over time.
%
%   h = hht_marginal(p, fs)
%
%   p    time by frequency array from HHT_SPECTRUM or EEMD_HHT
%   fs   sampling frequency in Hz
%   h    column with one value for each frequency bin: the sum of p over
%        time, multiplied by the sampling interval
%
%   See also HHT_SPECTRUM, EEMD_HHT.

%   Licence: see the LICENSE file.

if ~isnumeric(p) || ~ismatrix(p)
    error('hht:input', 'p must be a time by frequency array.');
end
if ~isscalar(fs) || ~(fs > 0) || ~isfinite(fs)
    error('hht:input', 'fs must be a positive number.');
end
h = sum(p, 1)' / fs;
end
