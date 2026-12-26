function x = hht_signal_(x, name)
%HHT_SIGNAL_  Check one time series and return it as a column.

%   Licence: see the LICENSE file.

if ~isnumeric(x) || ~isvector(x) || numel(x) < 4
    error('hht:input', '%s must be one time series of at least 4 samples.', name);
end
x = double(x(:));
if any(~isfinite(x))
    error('hht:input', '%s contains NaN or Inf.', name);
end
end
