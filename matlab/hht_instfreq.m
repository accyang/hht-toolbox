function [freq, amp] = hht_instfreq(imf, fs)
%HHT_INSTFREQ  Instantaneous frequency and amplitude of each mode.
%
%   [freq, amp] = hht_instfreq(imf, fs)
%
%   imf   array with one column for each mode (n samples by k modes), or one
%         mode as a vector
%   fs    sampling frequency in Hz
%
%   freq  n by k, in Hz: the change of the unwrapped phase of the analytic
%         signal from one sample to the next. The last value is repeated so
%         that the array is as long as the data. It can be negative.
%   amp   n by k: the modulus of the analytic signal.
%
%   See also HHT_SPECTRUM, HHT_ENVELOPE, HOLO_EMD.

%   Licence: see the LICENSE file.

imf = hht_modes_(imf, 'imf');
if ~isscalar(fs) || ~(fs > 0) || ~isfinite(fs)
    error('hht:input', 'fs must be a positive number.');
end
dt = 1 / fs;
h = hht_hilbert_(imf);
freq = diff(unwrap(angle(h), [], 1), 1, 1) ./ (2*pi*dt);
freq = [freq; freq(end, :)];
amp = abs(h);
end
