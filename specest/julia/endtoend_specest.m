function result = endtoend_specest(varargin)

% ENDTOEND_SPECEST calls FT_FREQANALYSIS with many configurations, once with the
% original MATLAB implementation of the ported FT_SPECEST_xxx functions and once with
% the Julia implementation (FieldTrip.Specest), and compares the output frequency
% structures. Neither specest nor FT_FREQANALYSIS is changed: a temporary folder on the
% front of the path holds functions FT_SPECEST_MTMFFT, FT_SPECEST_MTMCONVOL,
% FT_SPECEST_WAVELET, FT_SPECEST_HILBERT and FT_SPECEST_NEUVAR that call
% ENDTOEND_SPECEST_WRAPPER, which calls the original (a renamed copy, orig_ft_specest_xxx,
% with access to specest/private) or the Julia function. A third run calls both for every
% trial and logs the largest difference per call, which shows where a difference starts.
%
% The data sources are
%   equal     synthetic data in memory: 16 channels at 1000 Hz, 5 trials of 2 s
%   variable  the same with 4 trials of 2, 2.5, 3.001 and 1.5 s
%   dataset   a real dataset, read in 5 trials of 2 s (only if the option dataset is given)
%
% Use as
%   result = endtoend_specest(...)
% with the options specified as key-value pairs
%   dataset       name of a real dataset, e.g. the FieldTrip tutorial dataset Subject01.ds
%                 (default = '', not used)
%   channel       channel selection for the real dataset (default = 'MEG')
%   tol           relative difference above which a configuration counts as a mismatch
%                 (default = 1e-6)
%   names         cell-array with the names of the configurations to run (default = all)
%   patchwavelet  true or false, whether the original FT_SPECEST_WAVELET is used with
%                 fft(wavelet,[],1).' instead of fft(wavelet,[],1)' (a convolution, as in
%                 the Julia implementation), if it does not have that already
%                 (default = true)
%   patchthresholds  true or false, whether the original FT_SPECEST_NEUVAR,
%                 FT_SPECEST_HILBERT, FT_SPECEST_MTMCONVOL and FT_SPECEST_WAVELET are used with
%                 the numbers of samples from ceil, floor and the NaN criterion taken as
%                 whole numbers within a relative tolerance of 1e-9, as in the Julia
%                 implementation (default = true)
%
% The output is a structure array, one element per configuration and data source,
% with the fields name, source, errml and errjl (the error message of each
% implementation), reldiff (the largest difference over the numeric fields of the freq
% structure, relative to the largest absolute value of the MATLAB output; inf for a
% difference in size, NaNs or the non-numeric fields; NaN if one of them gave an error),
% callreldiff (the largest difference per call to a ported FT_SPECEST_xxx function, from
% the run with both), ncall, mismatch, and timeml and timejl (the time of
% FT_FREQANALYSIS with each, in s; Julia after a first run, so without compilation).
%
% The reference for specest is the Signal Processing Toolbox (dpss, window, the filters
% of FT_SPECEST_HILBERT), so fieldtrip/external/signal is removed from the path while
% this runs. The Julia backend has to be available (Mex.jl on the path).
%
% See also SPECEST_COMPARE_REFERENCE, BENCHMARK_SPECEST

dataset      = '';
channel      = 'MEG';
tol          = 1e-6;
names        = {};
patchwavelet = true;
patchthresholds = true;
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'dataset',      dataset      = varargin{i+1};
    case 'channel',      channel      = varargin{i+1};
    case 'tol',          tol          = varargin{i+1};
    case 'names',        names        = varargin{i+1};
    case 'patchwavelet', patchwavelet = varargin{i+1};
    case 'patchthresholds', patchthresholds = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end

ws = warning('off', 'all');
restorews = onCleanup(@() warning(ws));
try, ft_notice off; end
try, ft_info off;   end
try, ft_warning off; end
global ft_default
ft_default.feedback = 'no';
rng(1, 'twister');

[ok, msg] = ft_julia_call();
assert(ok, 'Julia is not available: %s', msg);

% the toolbox versions of dpss, window and the filters, as for the reference
ftroot  = fileparts(which('ft_defaults'));
oldpath = path;
restorepath = onCleanup(@() path(oldpath));
p = strsplit(path, pathsep);
p = p(startsWith(p, fullfile(ftroot, 'external', 'signal')));
if ~isempty(p)
  rmpath(p{:});
end

% the temporary folder with the wrappers and the renamed originals
fnames  = {'ft_specest_mtmfft', 'ft_specest_mtmconvol', 'ft_specest_wavelet', 'ft_specest_hilbert', 'ft_specest_neuvar'};
here    = fileparts(mfilename('fullpath'));
tmpdir  = tempname;
mkdir(tmpdir);
removetmp = onCleanup(@() cleanup(tmpdir));
for i=1:numel(fnames)
  f   = fnames{i};
  src = fileread(fullfile(ftroot, 'specest', [f '.m']));
  % rename the function on its first line
  nl  = find(src==newline, 1);
  src = [strrep(src(1:nl), [f '('], ['orig_' f '(']) src(nl+1:end)];
  if strcmp(f, 'ft_specest_wavelet') && patchwavelet
    n = numel(strfind(src, "fft(wavelet,[],1)';"));
    src = strrep(src, "fft(wavelet,[],1)';", "fft(wavelet,[],1).';");
    if n>0
      fprintf('ft_specest_wavelet is used with fft(wavelet,[],1).'' (a convolution), as the Julia implementation\n');
    end
  end
  if patchthresholds
    src = patchthreshold(f, src);
  end
  writefile(fullfile(tmpdir, ['orig_' f '.m']), src);
  writefile(fullfile(tmpdir, [f '.m']), sprintf([ ...
    'function varargout = %s(varargin)\n' ...
    '%% calls the original or the Julia implementation, see ENDTOEND_SPECEST\n' ...
    'varargout = cell(1, max(nargout, 1));\n' ...
    '[varargout{:}] = endtoend_specest_dispatch(''call'', ''%s'', max(nargout, 1), varargin);\n'], f, f));
end
% the wrapper is copied under another name: the copy in private would otherwise be the
% one that this function calls, with its own persistent mode and log
src = fileread(fullfile(here, 'private', 'endtoend_specest_wrapper.m'));
writefile(fullfile(tmpdir, 'endtoend_specest_dispatch.m'), strrep(src, 'function varargout = endtoend_specest_wrapper(', 'function varargout = endtoend_specest_dispatch('));
copyfile(fullfile(here, 'private', 'ft_julia_call.m'), tmpdir);
writefile(fullfile(tmpdir, 'e2e_snap.m'), sprintf([ ...
  'function x = e2e_snap(x)\n' ...
  '%% a number of samples within a relative tolerance of 1e-9 of a whole number is that number\n' ...
  'r = round(x);\n' ...
  'sel = abs(x - r) <= 1e-9 * max(1, abs(x));\n' ...
  'x(sel) = r(sel);\n']));
[status, msg] = system(sprintf('ln -s "%s" "%s"', fullfile(ftroot, 'specest', 'private'), fullfile(tmpdir, 'private')));
assert(status==0, 'cannot link specest/private: %s', msg);
% FT_FREQANALYSIS adds specest to the front of the path (ft_hastoolbox), so the temporary
% folder is also made the current folder, which comes before the path
addpath(tmpdir);
olddir = pwd;
cd(tmpdir);
restoredir = onCleanup(@() cd(olddir));
ft_hastoolbox('specest', 1);
for i=1:numel(fnames)
  assert(strcmp(fileparts(which(fnames{i})), tmpdir), '%s does not resolve to the wrapper', fnames{i});
end

% the data sources
source = struct('name', {}, 'data', {});
source(end+1) = struct('name', 'equal',    'data', synthetic(16, 1000, 2000*ones(1,5)));
source(end+1) = struct('name', 'variable', 'data', synthetic(16, 1000, [2000 2500 3001 1500]));
if ~isempty(dataset)
  hdr = ft_read_header(dataset);
  n   = round(2*hdr.Fs);
  beg = round((10:10:50)'*hdr.Fs) + 1;
  cfg = struct('dataset', dataset, 'trl', [beg, beg+n-1, -round(0.5*hdr.Fs)*ones(5,1)], 'continuous', 'yes', 'channel', channel);
  source(end+1) = struct('name', 'dataset', 'data', ft_preprocessing(cfg));
end

configs = configurations;
if ~isempty(names)
  configs = configs(ismember({configs.name}, names));
end

result = struct('name', {}, 'source', {}, 'errml', {}, 'errjl', {}, 'reldiff', {}, 'callreldiff', {}, 'ncall', {}, 'mismatch', {}, 'timeml', {}, 'timejl', {});
for s=1:numel(source)
  for c=1:numel(configs)
    cfg = configs(c).cfg;
    r = struct('name', configs(c).name, 'source', source(s).name, 'errml', '', 'errjl', '', 'reldiff', nan, 'callreldiff', nan, 'ncall', 0, 'mismatch', false, 'timeml', nan, 'timejl', nan);
    clearoriginals(fnames);
    [outml, r.errml, r.timeml] = run(cfg, 'matlab', source(s).data);
    run(cfg, 'julia', source(s).data);  % the first run compiles
    [outjl, r.errjl, r.timejl] = run(cfg, 'julia', source(s).data);
    if isempty(r.errml) && isempty(r.errjl)
      r.reldiff = compare(outml, outjl);
    end
    % all calls with both, the output of the original is passed on
    clearoriginals(fnames);
    endtoend_specest_dispatch('resetlog');
    run(cfg, 'both', source(s).data);
    log = endtoend_specest_dispatch('getlog');
    r.ncall = numel(log);
    if isempty(log) && isempty(r.errml)
      % the wrappers were not called
      r.callreldiff = inf;
    elseif ~isempty(log)
      r.callreldiff = max([log.reldiff]);
      if any(cellfun(@isempty, {log.errml}) ~= cellfun(@isempty, {log.errjl}))
        r.callreldiff = inf;
      end
    end
    r.mismatch = isempty(r.errml)~=isempty(r.errjl) || r.reldiff > tol || r.callreldiff > tol;
    result(end+1) = r; %#ok<AGROW>
    status = 'ok';
    if ~isempty(r.errml) && ~isempty(r.errjl)
      status = 'both error';
    elseif ~isempty(r.errml)
      status = 'MATLAB error';
    elseif ~isempty(r.errjl)
      status = 'JULIA ERROR';
    end
    fprintf('%-8s %-26s %-12s reldiff %8.1e per call %8.1e (%2d calls) %s time %7.3f %7.3f s\n', source(s).name, configs(c).name, status, ...
      r.reldiff, r.callreldiff, r.ncall, repmat('*', 1, r.mismatch), r.timeml, r.timejl);
  end
end

% summary
fprintf('\n%d runs: %d with an error in both, %d with a difference in error status, %d with a relative difference above %g\n', numel(result), ...
  sum(~cellfun(@isempty, {result.errml}) & ~cellfun(@isempty, {result.errjl})), ...
  sum(cellfun(@isempty, {result.errml}) ~= cellfun(@isempty, {result.errjl})), sum([result.reldiff] > tol | [result.callreldiff] > tol), tol);
for i=find([result.mismatch] | ~cellfun(@isempty, {result.errml}))
  fprintf('%-8s %-26s reldiff %8.1e per call %8.1e\n  matlab: %s\n  julia:  %s\n', result(i).source, result(i).name, result(i).reldiff, result(i).callreldiff, result(i).errml, result(i).errjl);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = configurations
% typical calls of FT_FREQANALYSIS with the ported methods; the data have a time axis
% from -0.5 s
toi = -0.3:0.05:1.0;
c = struct('name', {}, 'cfg', {});
c(end+1) = mk('mtmfft_hanning',            'method', 'mtmfft', 'taper', 'hanning', 'output', 'pow', 'foilim', [1 100]);
c(end+1) = mk('mtmfft_hanning_fourier',    'method', 'mtmfft', 'taper', 'hanning', 'output', 'fourier', 'foi', 1:40);
c(end+1) = mk('mtmfft_dpss_powandcsd',     'method', 'mtmfft', 'taper', 'dpss', 'tapsmofrq', 4, 'output', 'powandcsd', 'foilim', [1 80]);
c(end+1) = mk('mtmfft_dpss_keeptapers',    'method', 'mtmfft', 'taper', 'dpss', 'tapsmofrq', 2, 'output', 'fourier', 'keeptapers', 'yes', 'foilim', [1 40]);
c(end+1) = mk('mtmfft_dpss_adapt',         'method', 'mtmfft', 'taper', 'dpss', 'tapsmofrq', 4, 'mtmadapt', 'adapt', 'output', 'pow', 'foilim', [1 80]);
c(end+1) = mk('mtmfft_keeptrials',         'method', 'mtmfft', 'taper', 'hanning', 'output', 'pow', 'keeptrials', 'yes', 'foilim', [1 100]);
c(end+1) = mk('mtmfft_pad_nextpow2',       'method', 'mtmfft', 'taper', 'hanning', 'output', 'pow', 'pad', 'nextpow2', 'foilim', [1 100]);
c(end+1) = mk('mtmfft_polyremoval1',       'method', 'mtmfft', 'taper', 'hanning', 'output', 'pow', 'polyremoval', 1, 'foilim', [1 100]);
c(end+1) = mk('mtmconvol_hanning',         'method', 'mtmconvol', 'taper', 'hanning', 'output', 'pow', 'foi', 2:2:40, 't_ftimwin', 5./(2:2:40), 'toi', toi);
c(end+1) = mk('mtmconvol_hanning_fourier', 'method', 'mtmconvol', 'taper', 'hanning', 'output', 'fourier', 'foi', 4:4:40, 't_ftimwin', 5./(4:4:40), 'toi', toi);
c(end+1) = mk('mtmconvol_dpss_powandcsd',  'method', 'mtmconvol', 'taper', 'dpss', 'output', 'powandcsd', 'foi', 4:4:40, 't_ftimwin', 0.5*ones(1,10), 'tapsmofrq', max(4, 0.4*(4:4:40)), 'toi', toi);
c(end+1) = mk('mtmconvol_toi_all',         'method', 'mtmconvol', 'taper', 'hanning', 'output', 'pow', 'foi', [10 20], 't_ftimwin', [0.3 0.3], 'toi', 'all');
c(end+1) = mk('wavelet',                   'method', 'wavelet', 'output', 'pow', 'foi', 2:2:40, 'width', 7, 'toi', toi);
c(end+1) = mk('wavelet_fourier',           'method', 'wavelet', 'output', 'fourier', 'foi', 4:4:40, 'width', 5, 'gwidth', 4, 'toi', toi);
c(end+1) = mk('superlet',                  'method', 'superlet', 'output', 'pow', 'foi', 10:10:40, 'width', 3, 'order', [1 2 3 4], 'combine', 'multiplicative', 'toi', toi);
c(end+1) = mk('hilbert_but',               'method', 'hilbert', 'output', 'pow', 'foi', [10 20 40], 'width', 2, 'toi', toi);
c(end+1) = mk('hilbert_firws',             'method', 'hilbert', 'output', 'pow', 'foi', [10 20 40], 'width', 4, 'bpfilttype', 'firws', 'toi', toi);
c(end+1) = mk('neuvar',                    'method', 'neuvar', 'output', 'pow');

function c = mk(name, varargin)
c = struct('name', name, 'cfg', struct(varargin{:}));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [out, err, t] = run(cfg, mode, data)
endtoend_specest_dispatch('setmode', mode);
out = [];
err = '';
t0 = tic;
try
  out = ft_freqanalysis(cfg, data);
catch e
  err = e.message;
end
t = toc(t0);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function clearoriginals(fnames)
% the persistent variables of the originals (the tapers of the previous call)
for i=1:numel(fnames)
  clear(['orig_' fnames{i}]);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function d = compare(a, b)
% the largest difference over the numeric fields relative to the largest absolute value
% of the MATLAB output; inf for a difference in the fields, sizes, NaNs or in the
% non-numeric fields
d = inf;
fa = setdiff(fieldnames(a), {'cfg'});
fb = setdiff(fieldnames(b), {'cfg'});
if ~isequal(sort(fa), sort(fb))
  return
end
d = 0;
for i=1:numel(fa)
  x = a.(fa{i});
  y = b.(fa{i});
  if isnumeric(x) || islogical(x)
    if ~isequal(size(x), size(y)) || ~isequal(isnan(x), isnan(y))
      d = inf;
      return
    end
    sel = isfinite(x) & isfinite(y);
    if any(sel(:))
      scale = max(abs(double(x(sel))));
      delta = max(abs(double(x(sel)) - double(y(sel))));
      if scale>0
        delta = delta/scale;
      end
      d = max(d, delta);
    end
  elseif ~isequaln(x, y)
    d = inf;
    return
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function data = synthetic(nchan, fs, nsamples)
% raw data with oscillations at 10 and 40 Hz, line noise at 50 and 100 Hz, 1/f noise,
% a linear drift and an offset per channel, with a time axis from -0.5 s
data.label   = arrayfun(@(i) sprintf('chan%02d', i), (1:nchan)', 'UniformOutput', false);
data.fsample = fs;
offset = 0;
for k=1:numel(nsamples)
  n = nsamples(k);
  t = (0:n-1)/fs - 0.5;
  pink = cumsum(randn(nchan, n), 2);
  pink = pink - mean(pink, 2);
  dat = randn(nchan,1)*sin(2*pi*10*t) + 0.5*randn(nchan,1)*sin(2*pi*40*t + 1) + ...
    2*sin(2*pi*50*t) + 0.3*sin(2*pi*100*t) + 0.05*pink + randn(nchan, n) + ...
    10*randn(nchan,1) + randn(nchan,1)*(t/t(end));
  data.trial{k} = dat;
  data.time{k}  = t;
  data.sampleinfo(k,:) = offset + [1 n];
  offset = offset + n;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function src = patchthreshold(f, src)
% the same tolerance for whole numbers of samples as in the Julia implementation, at the
% lines with ceil, floor and the NaN criterion
old = src;
switch f
  case 'ft_specest_neuvar'
    src = strrep(src, 'postpad    = ceil((pad - dattime) * fsample);', 'postpad    = ceil(e2e_snap((pad - dattime) * fsample));');
  case 'ft_specest_hilbert'
    src = strrep(src, 'prepad     = floor(((pad - dattime) * fsample) ./ 2);', 'prepad     = floor(e2e_snap((pad - dattime) * fsample) ./ 2);');
    src = strrep(src, 'postpad    = ceil(((pad - dattime) * fsample) ./ 2);', 'postpad    = ceil(e2e_snap((pad - dattime) * fsample) ./ 2);');
  case {'ft_specest_mtmconvol', 'ft_specest_wavelet'}
    src = regexprep(src, 'find\(\(timeboi >=\s*\(nsamplefreqoi \./ 2\)\) & \(timeboi <\s*\(?ndatsample - \(nsamplefreqoi \./2\)\)?\)\)', ...
      'find((timeboi >= e2e_snap(nsamplefreqoi ./ 2)) & (timeboi < e2e_snap(ndatsample - (nsamplefreqoi ./2))))');
  otherwise
    return
end
assert(~isequal(src, old), 'the thresholds of %s could not be patched', f);
fprintf('%s is used with a tolerance for whole numbers of samples, as the Julia implementation\n', f);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function writefile(filename, str)
fid = fopen(filename, 'w');
fwrite(fid, str);
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function cleanup(tmpdir)
if strcmp(pwd, tmpdir)
  cd(tempdir);
end
% remove the link to specest/private first (rm on a link removes only the link), and
% only then the folder, so that rmdir can never follow the link into specest/private
link = fullfile(tmpdir, 'private');
system(sprintf('test -L "%s" && rm "%s"', link, link));
if any(strcmp(strsplit(path, pathsep), tmpdir))
  rmpath(tmpdir);
end
if exist(link, 'dir') || exist(link, 'file')
  warning('the link %s could not be removed, the folder %s is left in place', link, tmpdir);
  return
end
rmdir(tmpdir, 's');
