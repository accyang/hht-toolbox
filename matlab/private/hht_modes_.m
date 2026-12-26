function imf = hht_modes_(imf, name)
%HHT_MODES_  Check an array of modes (samples by modes).

%   Licence: see the LICENSE file.

if ~isnumeric(imf) || ~ismatrix(imf) || isempty(imf)
    error('hht:input', '%s must be an array with one column for each mode.', name);
end
imf = double(imf);
if isrow(imf)
    imf = imf(:);
end
if size(imf, 1) < 4
    error('hht:input', '%s must have at least 4 samples in each column.', name);
end
if any(~isfinite(imf(:)))
    error('hht:input', '%s contains NaN or Inf.', name);
end
end
