function h = hht_hilbert_(x)
%HHT_HILBERT_  Analytic signal of each column of x.
%
%   The negative frequencies of the discrete Fourier transform are set to
%   zero and the positive ones doubled. The real part of h is x.

%   Licence: see the LICENSE file.

n = size(x, 1);
w = zeros(n, 1);
if mod(n, 2) == 0
    w([1, n/2 + 1]) = 1;
    w(2:n/2) = 2;
else
    w(1) = 1;
    w(2:(n + 1)/2) = 2;
end
h = ifft(bsxfun(@times, fft(x, [], 1), w), [], 1);
end
