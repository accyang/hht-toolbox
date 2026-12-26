function ok = run_tests()
%RUN_TESTS  Tests of the HHT toolbox.
%
%   ok = run_tests()
%
%   Run it from anywhere; it adds the toolbox folder to the path. The values
%   in testdata/reference.json are also checked by the Python tests. The last
%   group needs eemd.m on the path and is skipped without it.

%   Licence: see the LICENSE file.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
ref = jsondecode(fileread(fullfile(here, '..', '..', 'testdata', 'reference.json')));

tests = {@test_instfreq, @test_envelope, @test_spectrum, @test_eemd_hht, @test_holo_emd, ...
    @test_holo_spectrogram, @test_hhsa, @test_errors, @test_with_eemd};
count = [0 0 0];
for i = 1:numel(tests)
    name = func2str(tests{i});
    try
        note = tests{i}(ref);
    catch err
        count(2) = count(2) + 1;
        fprintf('FAIL  %s: %s\n', name, err.message);
        continue
    end
    if isempty(note)
        count(1) = count(1) + 1;
        fprintf('pass  %s\n', name);
    else
        count(3) = count(3) + 1;
        fprintf('skip  %s (%s)\n', name, note);
    end
end
fprintf('%d passed, %d failed, %d skipped\n', count(1), count(2), count(3));
ok = count(2) == 0;
end

% ------------------------------------------------------------------ helpers

function imf = bank_(x)
% Stand-in for an EMD: three differences of running means and a residue.
x = x(:);
s1 = conv(x, ones(3, 1)/3, 'same');
s2 = conv(x, ones(9, 1)/9, 'same');
s3 = conv(x, ones(27, 1)/27, 'same');
imf = [x - s1, s1 - s2, s2 - s3, s3];
end

function close_(a, b, tol)
if nargin < 3
    tol = 1e-8;
end
a = double(a);
b = double(b);
if ~isequal(size(a), size(b))
    error('sizes differ: %s and %s', mat2str(size(a)), mat2str(size(b)));
end
if isempty(a)
    return
end
scale = max(1, max(abs(b(:))));
worst = max(abs(a(:) - b(:)));
if ~(worst <= tol * scale)
    error('difference %.3g, allowed %.3g', worst, tol * scale);
end
end

function raises_(f, id)
try
    f();
catch err
    if ~strncmp(err.identifier, id, numel(id))
        error('expected an error %s, got %s (%s)', id, err.identifier, err.message);
    end
    return
end
error('no error was raised (expected %s)', id);
end

function check_(condition, text)
if ~condition
    error('%s', text);
end
end

function c = pages_(a)
% reference lists of arrays (modes by samples) -> cell of samples by modes
c = cell(size(a, 1), 1);
for i = 1:size(a, 1)
    c{i} = reshape(a(i, :, :), size(a, 2), size(a, 3)).';
end
end

% -------------------------------------------------------------------- tests

function note = test_instfreq(ref)
note = '';
a = ref.A;
imf = a.imf.';
close_(bank_(a.x), imf, 1e-12);
[freq, amp] = hht_instfreq(imf(:, 1:end-1), a.fs);
close_(freq, a.freq.');
close_(amp, a.amp.');
fs = 200;
t = (0:1999)'/fs;
[f, am] = hht_instfreq(3*sin(2*pi*12.5*t), fs);
check_(isequal(size(f), [2000 1]) && isequal(size(am), [2000 1]), 'size of the output');
close_(f, 12.5*ones(2000, 1), 1e-9);
close_(am, 3*ones(2000, 1), 1e-9);
check_(f(end) == f(end-1), 'last value repeated');
[f2, am2] = hht_instfreq(3*sin(2*pi*12.5*t)', fs);          % a row is one mode
close_(f2, f, 0);
close_(am2, am, 0);
end

function note = test_envelope(ref)
note = '';
a = ref.A;
imf = a.imf(1:end-1, :).';
[upper, lower] = hht_envelope(imf);
close_(upper, a.upper.');
close_(lower, a.lower.');
[one_up, one_lo] = hht_envelope(imf(:, 2));
close_(one_up, upper(:, 2), 0);
close_(one_lo, lower(:, 2), 0);
names = fieldnames(ref.B);
for i = 1:numel(names)
    c = ref.B.(names{i});
    [up, lo] = hht_envelope(c.x);
    close_(up, c.upper);
    close_(lo, c.lower);
    [upr, lor] = hht_envelope(c.x.');                         % a row gives rows
    check_(isrow(upr) && isrow(lor), 'row in, row out');
    close_(upr.', up, 0);
end
x = ref.B.rising.x;
[up, lo] = hht_envelope(x);
inner = (2:numel(x)-1)';
imax = inner(x(inner) > x(inner-1) & x(inner) > x(inner+1));
imin = inner(x(inner) < x(inner-1) & x(inner) < x(inner+1));
check_(numel(imax) > 1 && numel(imin) > 1, 'extrema of the test signal');
close_(up(imax), x(imax), 1e-12);
close_(lo(imin), x(imin), 1e-12);
few = ref.B.few.x;
[up, lo] = hht_envelope(few);
close_(up, abs(few), 0);
close_(lo, -abs(few), 0);
end

function note = test_spectrum(ref)
note = '';
a = ref.A;
imf = a.imf(1:end-1, :).';
fs = a.fs;
[p, f, t] = hht_spectrum(imf, fs, 24, 0, 16);
check_(isequal(size(p), [255 24]), 'size of p');
close_(p, a.spectrum.p);
close_(f, a.spectrum.f, 1e-12);
close_(t, a.spectrum.t, 1e-12);
close_(hht_marginal(p, fs), a.spectrum.marginal);
close_(hht_marginal(p, fs), sum(p, 1)'/fs, 1e-12);
[p2, f2] = hht_spectrum(imf, fs, 24, 1, 16, 'smooth', false, 'quantity', 'energy');
close_(p2, a.spectrum_energy.p);
close_(f2, a.spectrum_energy.f, 1e-12);
[~, amp] = hht_instfreq(imf, fs);
wide = hht_spectrum(imf, fs, 64, 0, fs, 'smooth', false);
close_(sum(wide(:)), sum(sum(amp(1:end-1, :))), 1e-10);
energy = hht_spectrum(imf, fs, 64, 0, fs, 'smooth', false, 'quantity', 'energy');
close_(sum(energy(:)), sum(sum(amp(1:end-1, :).^2)), 1e-10);
k = (0:399)';
[ps, fsine] = hht_spectrum(2*sin(2*pi*10*k/100), 100, 50, 0, 25, 'smooth', false);
[~, where] = max(ps, [], 2);
check_(all(where == 21) && fsine(21) == 10, 'a steady sine falls in one bin');
close_(ps(:, 21), 2*ones(399, 1), 1e-9);
end

function note = test_eemd_hht(ref)
note = '';
a = ref.A;
fs = a.fs;
p = eemd_hht(a.x, 0.1, 10, fs, 24, 0, 16, 0, 'decompose', @bank_);
close_(p, a.spectrum.p);
pr = eemd_hht(a.x, 0.1, 10, fs, 24, 0, 16, 0, 'decompose', @bank_, 'residue', true);
close_(pr, a.spectrum_residue);
direct = hht_spectrum(a.imf.', fs, 24, 0, 16);
close_(pr, direct, 1e-12);
pt = eemd_hht(a.x, 0.1, 10, fs, 24, 0, 16, 0, 'decompose', @(x) bank_(x).');   % modes as rows
close_(pt, p, 0);
p7 = eemd_hht(a.x, 0.1, 10, fs, 24, 0, 16, [], 'decompose', @bank_);
close_(p7, p, 0);
pe = eemd_hht(a.x, 0.1, 10, fs, 24, 1, 16, 0, 'decompose', @bank_, 'smooth', false, 'quantity', 'energy');
close_(pe, a.spectrum_energy.p);
end

function note = test_holo_emd(ref)
note = '';
a = ref.A;
fs = a.fs;
h = a.holo;
[fm1, am1, fm2, am2, imf1, imf2] = holo_emd(a.x, fs, [], [], 'decompose', @bank_);
check_(isequal(size(fm1), [256 3]) && isequal(size(imf1), [256 4]) && isequal(size(fm2), [3 1]), 'sizes');
close_(imf1, a.imf.', 1e-12);
close_(fm1, h.fm1.');
close_(am1, h.am1.');
rfm2 = pages_(h.fm2);
ram2 = pages_(h.am2);
for i = 1:3
    check_(isequal(size(imf2{i}), [256 4]), 'size of imf2');
    close_(imf2{i}, bank_(am1(:, i)), 0);
    close_(fm2{i}, rfm2{i});
    close_(am2{i}, ram2{i});
    check_(all(fm2{i}(:) >= 0), 'fm2 is not negative');
end
check_(all(fm1(:) >= 0), 'fm1 is not negative');
[upper, lower] = hht_envelope(imf1(:, 1:end-1));
close_(am1, (upper + abs(lower))/2, 0);
close_(fm1, abs(hht_instfreq(imf1(:, 1:end-1), fs)), 0);
[qfm1, qam1, ~, qam2, qimf1] = holo_emd(a.x, fs, 0.1, 100, 'decompose', @bank_, 'envelope', 'abs');
close_(qam1, a.holo_abs.am1.');
rq = pages_(a.holo_abs.am2);
for i = 1:3
    close_(qam2{i}, rq{i});
end
close_(qam1, hht_envelope(abs(qimf1(:, 1:end-1))), 0);
close_(qfm1, fm1, 0);
[efm1, ~, efm2, ~, eimf1] = holo_emd(a.x, fs, 0.1, 100, 'decompose', @(x) x(:));   % only a residue
check_(isequal(size(efm1), [256 0]) && isempty(efm2) && isequal(size(eimf1), [256 1]), 'empty layers');
end

function note = test_holo_spectrogram(ref)
note = '';
a = ref.A;
fm1 = a.holo.fm1.';
fm2 = pages_(a.holo.fm2);
am2 = pages_(a.holo.am2);
[fm_scale, am_scale, m] = holo_spectrogram(fm1, fm2, am2, 0.5, 6, 1, 16, 10, 20);
check_(isequal(size(m), [20 10 3]), 'size of the spectrum');
close_(m, a.spectrogram.m);
close_(fm_scale(:), a.spectrogram.fm_scale, 1e-12);
close_(am_scale(:), a.spectrogram.am_scale, 1e-12);
[~, ~, wide] = holo_spectrogram(fm1, fm2, am2, 0, 40, 0, 40, 8, 8);
total = 0;
for i = 1:3
    close_(sum(sum(wide(:, :, i))), sum(am2{i}(:).^2), 1e-10);
    total = total + sum(am2{i}(:).^2);
end
close_(sum(wide(:)), total, 1e-10);
one = [0.2; 1.0; 2.5; 3.99; 4.0; -0.3];
[~, ~, cell1] = holo_spectrogram(one, {1.5*ones(6, 1)}, {2*ones(6, 1)}, 1, 2, 1, 4, 2, 3);
close_(cell1, [0 4; 0 4; 0 4], 0);
[~, ~, low] = holo_spectrogram(one, {0.9*ones(6, 1)}, {2*ones(6, 1)}, 1, 2, 1, 4, 2, 3);
check_(sum(low(:)) == 0, 'values below the minimum are left out');
end

function note = test_hhsa(ref)
note = '';
a = ref.A;
[spectrum, fm, am, layers] = hhsa(a.x, a.fs, [], [], 16, 'am_bins', 10, 'fm_bins', 20, 'decompose', @bank_);
check_(isequal(size(spectrum), [10 20]), 'size of the spectrum');
close_(spectrum, a.hhsa.spectrum);
close_(fm(:), a.hhsa.fm, 1e-12);
close_(am(:), a.hhsa.am, 1e-12);
close_(layers.fm1, a.holo.fm1.');
[d, dfm, dam] = hhsa(a.x, a.fs, 0.1, 100, [], 'decompose', @bank_);
check_(isequal(size(d), [50 100]), 'default size');
close_(dfm(end) + dfm(1), a.fs/4, 1e-12);
close_(dam(end) + dam(1), a.fs/8, 1e-12);
fig = figure('Visible', 'off');
cleanup = onCleanup(@() close(fig));
[s2, fm2] = plot_HHSA(a.x, a.fs, [], [], 16, 0, 'am_bins', 10, 'fm_bins', 20, 'decompose', @bank_);
close_(s2, spectrum, 0);
close_(fm2, fm, 0);
check_(~isempty(findobj(fig, 'Type', 'surface')), 'plot_HHSA draws a surface');
clf(fig);
eemd_hht(a.x, 0.1, 10, a.fs, 24, 0, 16, 1, 'decompose', @bank_);
check_(~isempty(findobj(fig, 'Type', 'image')), 'eemd_hht draws an image');
end

function note = test_errors(ref)
note = '';
x = ref.A.x;
bad = x;
bad(6) = NaN;
raises_(@() holo_emd(bad, 64, 0.1, 100, 'decompose', @bank_), 'hht:input');
raises_(@() holo_emd(x(1:3), 64, 0.1, 100, 'decompose', @bank_), 'hht:input');
raises_(@() holo_emd(x, 0, 0.1, 100, 'decompose', @bank_), 'hht:input');
raises_(@() holo_emd(x, 64, 0.1, 100, 'decompose', @bank_, 'envelope', 'upper'), 'hht:input');
raises_(@() holo_emd(x, 64, 0.1, 100, 'decompose', @(v) zeros(3, 7)), 'hht:decomposition');
raises_(@() holo_emd(x, 64, 0.1, 100, 'decompose', 'eemd'), 'hht:input');
raises_(@() holo_emd(x, 64, 0.1, 100, 'decomp', @bank_), 'hht:options');
raises_(@() holo_emd(x, 64, 0.1, 100, 'decompose'), 'hht:options');
raises_(@() hht_spectrum(bank_(x), 64, 0, 0, 16), 'hht:input');
raises_(@() hht_spectrum(bank_(x), 64, 24, 16, 16), 'hht:input');
raises_(@() hht_spectrum(bank_(x), 64, 24, 0, 16, 'quantity', 'power'), 'hht:input');
raises_(@() hht_spectrum(bank_(x(1:30)), 64, 24, 0, 16), 'hht:input');
raises_(@() holo_spectrogram(ones(8, 2), {ones(8, 1)}, {ones(8, 1)}, 0, 1, 0, 1, 2, 2), 'hht:input');
raises_(@() hht_envelope(bad), 'hht:input');
raises_(@() eemd_hht(x, 0.1, 10, 64, 24, 0, 16, 0, 'decompose', @(v) v(:)), 'hht:decomposition');
if exist('eemd', 'file') ~= 2
    raises_(@() holo_emd(x, 64), 'hht:noDecomposition');
end
end

function note = test_with_eemd(ref)
% End to end with the ensemble EMD.
note = '';
if exist('eemd', 'file') ~= 2
    note = 'skipped: eemd.m is not on the path';
    return
end
c = ref.C;
fs = c.fs;
[~, fm1, am1, ~, ~, imf1] = evalc('holo_emd(c.x, fs, c.rnoise, c.nensemble)'); %#ok<ASGLU>
close_(imf1, c.imf1.', 1e-9);
close_(fm1, c.fm1.', 1e-6);
close_(am1, c.am1.', 1e-9);
[~, spectrum, fm, am] = evalc('hhsa(c.x, fs, c.rnoise, c.nensemble, c.maxf)');
[~, where] = max(spectrum(:));
[i, j] = ind2sub(size(spectrum), where);
check_(abs(fm(j) - c.peak_fm) <= 0.2 + 1e-9 && abs(am(i) - c.peak_am) <= 0.2 + 1e-9, 'place of the peak');
check_(abs(sum(spectrum(:))/c.total - 1) < 0.01, 'total of the spectrum');
% the stored samples are used: one bit of difference in the input changes the slow modes
[~, p, f] = evalc('eemd_hht(c.sine, 0.05, c.nensemble, fs, 200, 0, 20)');
[~, where] = max(sum(p, 1));
check_(f(where) == c.sine_peak && c.sine_peak == 10, 'peak of the sine');
close_(hht_marginal(p, fs), c.sine_marginal, 1e-9);
end
