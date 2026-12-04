function result = backend_tests(varargin)

% BACKEND_TESTS runs FieldTrip tests that call FT_PREPROCESSING with both the MATLAB
% and the Julia implementation of the FT_PREPROC_xxx functions, without changing the
% tests or FT_PREPROCESSING itself.
%
% A temporary folder is put on the front of the path with
%   ft_preprocessing_ml.m  an exact copy of FT_PREPROCESSING under another name
%   ft_preprocessing_jl.m  the same, but with cfg.backend = 'julia' as the default
%   ft_preprocessing.m     a wrapper that calls both copies with the same input,
%                          compares their output, and returns one of them
%   private                a link to fieldtrip/private
% Every test is run twice: with the wrapper returning the MATLAB output (the baseline)
% and returning the Julia output. A test that passes in the first run and fails in the
% second points to a difference in the Julia implementation; one that fails in both runs
% fails for another reason (e.g. missing data). In both runs every call to
% FT_PREPROCESSING is compared, and the preprocessing options that were active in it
% are recorded.
%
% Use as
%   result = backend_tests(...)
% with the options specified as key-value pairs
%   tests    cell-array with the names of the tests (default = the tests in
%            fieldtrip/test that call ft_preprocessing and that do not need the DCCN
%            data, see below)
%   tol      relative difference above which a call counts as a mismatch (default = 1e-6)
%
% The output is a structure with the fields
%   test     structure array, one element per test, with the fields name, passml and
%            passjl (true or false), errml and errjl (the error message), ncall (the
%            number of calls to FT_PREPROCESSING in the Julia run), and time (in s)
%   call     structure array, one element per call to FT_PREPROCESSING (both runs), with
%            the fields test, mode, options (the active preprocessing options), errml,
%            errjl, reldiff (the largest difference over the trials, relative to the
%            largest absolute value of the MATLAB output; inf for a difference in size,
%            NaNs, time or labels; NaN if there is no data to compare) and mismatch
%
% The Julia backend has to be available (Mex.jl on the path). The private link is a
% symbolic link, so this only works on macOS and Linux.
%
% See also PARITY_REPORT, STRESS_TEST

ftroot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
tests  = {};
tol    = 1e-6;
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'tests', tests = varargin{i+1};
    case 'tol',   tol   = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end
if isempty(tests)
  tests = defaulttests(fullfile(ftroot, 'test'));
end

% the Julia backend must be available, otherwise the dispatch falls back to MATLAB
% with a warning and the comparison is meaningless
assert(any(exist('jl') == [2 3 8]), 'Mex.jl (the function jl) is not on the path');
ws = warning('off', 'all');
lastwarn('');
warning('on', 'FieldTrip:preproc:julia');
x = ft_preproc_rectify(-1, 'backend', 'julia');
[~, id] = lastwarn;
warning(ws);
assert(isequal(x, 1) && ~strcmp(id, 'FieldTrip:preproc:julia'), 'the Julia backend is not available');

% the temporary folder with the copies and the wrapper
tmpdir = tempname;
mkdir(tmpdir);
src = fileread(fullfile(ftroot, 'ft_preprocessing.m'));
writecopy(fullfile(tmpdir, 'ft_preprocessing_ml.m'), src, 'ft_preprocessing_ml', false);
writecopy(fullfile(tmpdir, 'ft_preprocessing_jl.m'), src, 'ft_preprocessing_jl', true);
copyfile(fullfile(fileparts(mfilename('fullpath')), 'private', 'backend_tests_wrapper.m'), fullfile(tmpdir, 'ft_preprocessing.m'));
[status, msg] = system(sprintf('ln -s "%s" "%s"', fullfile(ftroot, 'private'), fullfile(tmpdir, 'private')));
assert(status==0, msg);
addpath(tmpdir);
% the current folder comes before the path, so the tests run in the temporary folder
olddir  = pwd;
cd(tmpdir);
cleanup = onCleanup(@() removetmp(tmpdir, olddir));
[~, wrapper] = fileparts(fileparts(which('ft_preprocessing')));
[~, expected] = fileparts(tmpdir);
assert(strcmp(wrapper, expected), 'the wrapper does not shadow ft_preprocessing: %s', which('ft_preprocessing'));

global backend_tests_state
backend_tests_state = struct('mode', '', 'test', '', 'tol', tol, 'call', struct('test', {}, 'mode', {}, 'options', {}, 'errml', {}, 'errjl', {}, 'reldiff', {}, 'mismatch', {}));

test = struct('name', {}, 'passml', {}, 'passjl', {}, 'errml', {}, 'errjl', {}, 'ncall', {}, 'time', {});
for i=1:numel(tests)
  name = tests{i};
  t = struct('name', name, 'passml', false, 'passjl', false, 'errml', '', 'errjl', '', 'ncall', 0, 'time', 0);
  t0 = tic;
  for mode = {'matlab', 'julia'}
    backend_tests_state.mode = mode{1};
    backend_tests_state.test = name;
    ncall = numel(backend_tests_state.call);
    [pass, err] = runtest(name);
    if strcmp(mode{1}, 'matlab')
      t.passml = pass; t.errml = err;
    else
      t.passjl = pass; t.errjl = err;
      t.ncall  = numel(backend_tests_state.call) - ncall;
    end
    close all
  end
  t.time = toc(t0);
  test(end+1) = t; %#ok<AGROW>
  call = backend_tests_state.call(strcmp({backend_tests_state.call.test}, name));
  fprintf('%-28s matlab %-4s julia %-4s calls %3d mismatches %2d  max reldiff %8.1e  %5.0f s\n', name, ...
    passfail(t.passml), passfail(t.passjl), t.ncall, sum([call.mismatch]), max([call.reldiff, 0]), t.time);
end

result.test = test;
result.call = backend_tests_state.call;
clear global backend_tests_state

% summary
call = result.call;
fprintf('\n%d tests: %d pass with both, %d fail with both, %d fail only with julia, %d fail only with matlab\n', numel(test), ...
  sum([test.passml] & [test.passjl]), sum(~[test.passml] & ~[test.passjl]), sum([test.passml] & ~[test.passjl]), sum(~[test.passml] & [test.passjl]));
fprintf('%d calls to ft_preprocessing, %d with an error in both, %d with a difference in error status, %d with a relative difference above %g\n', numel(call), ...
  sum(~cellfun(@isempty, {call.errml}) & ~cellfun(@isempty, {call.errjl})), sum(cellfun(@isempty, {call.errml}) ~= cellfun(@isempty, {call.errjl})), ...
  sum([call.reldiff] > tol), tol);
opts = [call.options];
[u, ~, k] = unique(opts);
n = accumarray(k(:), 1);
fprintf('options used (number of calls): %s\n', strjoin(cellfun(@(a, b) sprintf('%s (%d)', a, b), u(:)', num2cell(n(:)'), 'UniformOutput', false), ', '));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [pass, err] = runtest(name)
% a test is either a function without output, or a function-based unit test
pass = false;
err  = '';
src = fileread(which(name));
try
  if contains(src, 'functiontests')
    r = runtests(name);
    pass = all([r.Passed]);
    if ~pass
      err = strjoin({r(~[r.Passed]).Name}, ', ');
    end
  else
    feval(name);
    pass = true;
  end
catch e
  err = e.message;
  if ~isempty(e.stack)
    err = sprintf('%s (in %s line %d)', err, e.stack(1).name, e.stack(1).line);
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function writecopy(filename, src, fname, julia)
src = regexprep(src, '^function \[data\] = ft_preprocessing\(', ['function [data] = ' fname '('], 'once', 'lineanchors');
if julia
  old = 'cfg.backend        = ft_getopt(cfg, ''backend'', ''matlab'');';
  assert(contains(src, old), 'the default of cfg.backend is not found in ft_preprocessing');
  src = strrep(src, old, 'cfg.backend        = ft_getopt(cfg, ''backend'', ''julia'');');
end
fid = fopen(filename, 'w');
fwrite(fid, src);
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function removetmp(tmpdir, olddir)
cd(olddir);
rmpath(tmpdir);
delete(fullfile(tmpdir, '*.m'));
delete(fullfile(tmpdir, 'private'));   % the link, not its target
rmdir(tmpdir);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tests = defaulttests(testdir)
% the tests that call ft_preprocessing and do not refer to the DCCN data
d = dir(fullfile(testdir, 'test_*.m'));
tests = {};
for i=1:numel(d)
  src = fileread(fullfile(testdir, d(i).name));
  if contains(src, 'ft_preprocessing') && ~contains(src, {'dccnpath', '/home/common', '/project/'})
    tests{end+1} = d(i).name(1:end-2); %#ok<AGROW>
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function s = passfail(pass)
if pass, s = 'pass'; else, s = 'FAIL'; end
