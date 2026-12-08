function result = benchmark_preproc(varargin)

% BENCHMARK_PREPROC measures the speed of the Julia implementation of the ported
% FT_PREPROC_xxx functions, called from MATLAB, relative to the MATLAB implementation.
% It should be run in a fresh MATLAB session, since the first call to Julia (starting
% Julia, loading the package and compiling) is measured as well.
%
% Use as
%   result = benchmark_preproc(...)
% with the options specified as key-value pairs
%   sizes          cell-array with the data sizes [nchan nsample] (default =
%                  {[4 1000], [64 10000], [128 60000]})
%   functions      cell-array with the names of the FT_PREPROC_xxx functions (default = all
%                  ported functions)
%   mintime        each call is repeated until this much time (in s) has passed, at
%                  least 3 and at most 20 times, and the minimum is taken (default = 0.5)
%   matlabthreads  number of MATLAB computational threads (default = [], unchanged)
%   preprocessing  true or false, whether to time FT_PREPROCESSING with a few pipelines
%                  (default = true)
%
% The output is a structure with the fields
%   info       the MATLAB and Julia versions and the number of threads
%   firstcall  the time of the first call to Julia in the session (starting Julia, loading
%              the package, compiling rectify), in s
%   compile    per function the time of the first Julia call (mostly compilation), in s
%   timing     per function and size the minimum time of a call with MATLAB, with Julia
%              (the total as seen from MATLAB), of the Julia function itself, and of
%              FieldTrip.mexcall, in s
%   overhead   per data size the time of rectify with Julia (total, function, mexcall),
%              which is dominated by the transfer of the data between MATLAB and Julia
%   pipeline   per FT_PREPROCESSING configuration the minimum time with each backend
%
% The time of the Julia function itself and of FieldTrip.mexcall are measured in Julia
% (FieldTrip._TIMING). The difference between the total and mexcall is the MATLAB side
% (gateway, dispatch, ft_julia_call) plus the conversion of the input and output by
% Mex.jl; the difference between mexcall and the function is the handling of the
% options in Julia.
%
% The Julia backend has to be available (Mex.jl on the path).
%
% See also ENDTOEND_TEST, STRESS_TEST

sizes         = {[4 1000], [64 10000], [128 60000]};
functions     = {};
mintime       = 0.5;
matlabthreads = [];
preprocessing = true;
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'sizes',         sizes         = varargin{i+1};
    case 'functions',     functions     = varargin{i+1};
    case 'mintime',       mintime       = varargin{i+1};
    case 'matlabthreads', matlabthreads = varargin{i+1};
    case 'preprocessing', preprocessing = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end
if isempty(functions)
  functions = {'rectify', 'derivative', 'polyremoval', 'detrend', 'baselinecorrect', 'standardize', ...
    'rereference', 'padding', 'medianfilter', 'slidingrange', 'smooth', 'hilbert', 'denoise', ...
    'dftfilter', 'resample', 'lowpassfilter', 'highpassfilter', 'bandpassfilter', 'bandstopfilter'};
end

ws = warning('off', 'all');
restorews = onCleanup(@() warning(ws));
try, ft_notice off; end %#ok<*TRYNC>
try, ft_info off;   end
if ~isempty(matlabthreads)
  oldthreads = maxNumCompThreads(matlabthreads);
  restorethreads = onCleanup(@() maxNumCompThreads(oldthreads));
end

% the first call to Julia, which starts it
t = tic;
ft_preproc_rectify(1, 'backend', 'julia');
result.firstcall = toc(t);

result.info = struct( ...
  'matlab',         version, ...
  'matlabthreads',  maxNumCompThreads, ...
  'julia',          jl.eval('string(VERSION)'), ...
  'juliathreads',   double(jl.eval('Threads.nthreads()')), ...
  'interactive',    double(jl.eval('Threads.nthreads(:interactive)')), ...
  'blasthreads',    double(jl.eval('Int(FieldTrip.Shared.LinearAlgebra.BLAS.get_num_threads())')), ...
  'fftwthreads',    double(jl.eval('try; Int(FieldTrip.Shared.FFTW.get_num_threads()); catch; -1; end')), ...
  'computer',       computer);
fprintf('MATLAB %s with %d threads, Julia %s with %d threads (%d interactive), BLAS %d threads, FFTW %d threads\n', ...
  result.info.matlab, result.info.matlabthreads, result.info.julia, result.info.juliathreads, result.info.interactive, ...
  result.info.blasthreads, result.info.fftwthreads);
fprintf('first call to Julia (start, load, compile rectify): %.1f s\n\n', result.firstcall);

rng(1, 'twister');

% the first call of each function, at the smallest size, is mostly compilation
result.compile = struct('fname', functions, 'time', nan);
for i=1:numel(functions)
  args = arguments(functions{i}, randn(sizes{1}));
  t = tic;
  feval(['ft_preproc_' functions{i}], args{:}, 'backend', 'julia');
  result.compile(i).time = toc(t);
end
fprintf('first call per function (mostly compilation), s:\n');
fprintf('  %s\n', strjoin(cellfun(@(f, t) sprintf('%s %.2f', f, t), {result.compile.fname}, {result.compile.time}, 'UniformOutput', false), ', '));

% per function and size
timing = struct('fname', {}, 'size', {}, 'matlab', {}, 'julia', {}, 'function', {}, 'mexcall', {});
fprintf('\n%-16s %-12s %10s %10s %10s %10s %8s %8s\n', 'function', 'size', 'matlab', 'julia', 'jl func', 'overhead', 'jl/ml', 'func/ml');
for i=1:numel(functions)
  for j=1:numel(sizes)
    dat  = randn(sizes{j}) + 10*randn(sizes{j}(1), 1);
    args = arguments(functions{i}, dat);
    fun  = str2func(['ft_preproc_' functions{i}]);
    tm = measure(@() fun(args{:}, 'backend', 'matlab'), mintime, false);
    [tj, tf, tx] = measure(@() fun(args{:}, 'backend', 'julia'), mintime, true);
    timing(end+1) = struct('fname', functions{i}, 'size', sizes{j}, 'matlab', tm, 'julia', tj, 'function', tf, 'mexcall', tx); %#ok<AGROW>
    fprintf('%-16s %-12s %10s %10s %10s %10s %8.2f %8.2f\n', functions{i}, sprintf('%dx%d', sizes{j}), ...
      ms(tm), ms(tj), ms(tf), ms(tj-tf), tj/tm, tf/tm);
  end
end
result.timing = timing;

% the overhead of the bridge as a function of the data size, with rectify
nel = [1 1e2 1e3 1e4 1e5 1e6 1e7];
overhead = struct('numel', num2cell(nel), 'matlab', nan, 'julia', nan, 'function', nan, 'mexcall', nan);
fprintf('\nbridge overhead with rectify (ms): %10s %10s %10s %10s %12s\n', 'matlab', 'julia', 'jl func', 'mexcall', 'MB/s (in+out)');
for k=1:numel(nel)
  dat = randn(1, nel(k));
  overhead(k).matlab = measure(@() ft_preproc_rectify(dat, 'backend', 'matlab'), mintime, false);
  [overhead(k).julia, overhead(k).function, overhead(k).mexcall] = measure(@() ft_preproc_rectify(dat, 'backend', 'julia'), mintime, true);
  fprintf('  %9d elements:            %10s %10s %10s %10s %12.0f\n', nel(k), ms(overhead(k).matlab), ms(overhead(k).julia), ...
    ms(overhead(k).function), ms(overhead(k).mexcall), 2*8*nel(k)/2^20/(overhead(k).julia - overhead(k).function));
end
result.overhead = overhead;

% ft_preprocessing with a few typical pipelines
if preprocessing
  data = synthetic(64, 1000, 50, 2000);
  cfgs = {
    'erp',      struct('demean', 'yes', 'baselinewindow', [-0.5 0], 'bpfilter', 'yes', 'bpfreq', [1 40])
    'firws',    struct('hpfilter', 'yes', 'hpfreq', 1, 'hpfilttype', 'firws', 'lpfilter', 'yes', 'lpfreq', 40, 'lpfilttype', 'firws', 'dftfilter', 'yes')
    'reref',    struct('reref', 'yes', 'refchannel', 'all', 'detrend', 'yes', 'bsfilter', 'yes', 'bsfreq', [48 52])
    'envelope', struct('bpfilter', 'yes', 'bpfreq', [8 12], 'bpfiltord', 2, 'hilbert', 'abs', 'boxcar', 0.1)
    };
  pipeline = struct('name', cfgs(:,1), 'matlab', nan, 'julia', nan);
  fprintf('\nft_preprocessing, 64 channels, 50 trials of 2 s at 1000 Hz (s): %10s %10s %8s\n', 'matlab', 'julia', 'jl/ml');
  for k=1:size(cfgs, 1)
    cfg = cfgs{k,2};
    cfg.feedback = 'no';
    cfg.backend = 'matlab'; pipeline(k).matlab = measure(@() ft_preprocessing(cfg, data), 3*mintime, false);
    cfg.backend = 'julia';  pipeline(k).julia  = measure(@() ft_preprocessing(cfg, data), 3*mintime, false);
    fprintf('  %-61s %10.3f %10.3f %8.2f\n', cfgs{k,1}, pipeline(k).matlab, pipeline(k).julia, pipeline(k).julia/pipeline(k).matlab);
  end
  result.pipeline = pipeline;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [t, tf, tx] = measure(fun, mintime, julia)
% the minimum time over repeated calls, after one call to warm up; for Julia also the
% minimum time of the Julia function itself and of mexcall
fun();
t = inf; tf = inf; tx = inf;
total = 0;
n = 0;
while n<3 || (total<mintime && n<20)
  t0 = tic;
  fun();
  dt = toc(t0);
  total = total + dt;
  n = n + 1;
  t = min(t, dt);
  if julia
    tj = jl.eval('FieldTrip._TIMING');
    tf = min(tf, tj(1));
    tx = min(tx, tj(2));
  end
end
if ~julia
  tf = nan; tx = nan;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function args = arguments(fname, dat)
% typical arguments, the options as key-value pairs
fs = 1000;
switch fname
  case 'rectify',         args = {dat};
  case 'derivative',      args = {dat};
  case 'polyremoval',     args = {dat, 2};
  case 'detrend',         args = {dat};
  case 'baselinecorrect', args = {dat};
  case 'standardize',     args = {dat};
  case 'rereference',     args = {dat};
  case 'padding',         args = {dat, 'mirror', round(size(dat,2)/10)};
  case 'medianfilter',    args = {dat, 9};
  case 'slidingrange',    args = {dat, 11};
  case 'smooth',          args = {dat, 11};
  case 'hilbert',         args = {dat, 'option', 'abs'};
  case 'denoise',         args = {dat, randn(3, size(dat,2))};
  case 'dftfilter',       args = {dat, fs, [50 100 150]};
  case 'resample',        args = {dat, fs, 250, 'resample'};
  case 'lowpassfilter',   args = {dat, fs, 40};
  case 'highpassfilter',  args = {dat, fs, 1};
  case 'bandpassfilter',  args = {dat, fs, [1 40], 'type', 'firws'};
  case 'bandstopfilter',  args = {dat, fs, [48 52]};
  otherwise
    error('no arguments defined for %s', fname);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function s = ms(t)
s = sprintf('%.3f', 1000*t);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function data = synthetic(nchan, fs, ntrial, nsample)
data.label   = arrayfun(@(i) sprintf('chan%02d', i), (1:nchan)', 'UniformOutput', false);
data.fsample = fs;
for k=1:ntrial
  data.trial{k} = randn(nchan, nsample) + 10*randn(nchan, 1) + sin(2*pi*50*(0:nsample-1)/fs);
  data.time{k}  = (0:nsample-1)/fs - 0.5;
end
data.sampleinfo = [(0:ntrial-1)'*nsample+1, (1:ntrial)'*nsample];
