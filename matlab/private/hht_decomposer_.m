function run = hht_decomposer_(decompose, rnoise, nensemble)
%HHT_DECOMPOSER_  Function that returns the modes of a signal as columns,
%   residue last.
%
%   Without a function handle, eemd.m of Y.-H. Wang is used; it must be on
%   the MATLAB path (see README.md).

%   Licence: see the LICENSE file.

if isempty(decompose)
    if exist('eemd', 'file') ~= 2
        error('hht:noDecomposition', ['No decomposition function is available. Add eemd.m to the ', ...
            'MATLAB path (see README.md), or pass ''decompose'', @f, where f returns the modes ', ...
            'of a signal as columns, with the residue last.']);
    end
    decompose = @(x) eemd(x(:)', rnoise, nensemble, 0);
elseif ~isa(decompose, 'function_handle')
    error('hht:input', 'decompose must be a function handle.');
end
run = @(x) columns_(decompose(x), numel(x));
end

function imf = columns_(imf, n)
if ~isnumeric(imf) || ~ismatrix(imf) || ~any(size(imf) == n)
    error('hht:decomposition', ['The decomposition function must return an array with one column ', ...
        '(or one row) for each mode of a signal of %d samples.'], n);
end
imf = double(imf);
if size(imf, 1) ~= n
    imf = imf.';
end
end
