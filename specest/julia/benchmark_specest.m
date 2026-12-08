function result = benchmark_specest(varargin)

% BENCHMARK_SPECEST measures the speed of the Julia implementation of the ported
% FT_SPECEST_xxx functions (FieldTrip.Specest), called from MATLAB through FT_JULIA_CALL,
% relative to the MATLAB implementation. It should be run in a fresh MATLAB session,
% since the first call to Julia (starting Julia, loading the package and compiling) is
% measured as well.
%
% Use as
%   result = benchmark_specest(...)
% with the options specified as key-value pairs
%   sizes          cell-array with the data sizes [nchan nsample], at 1000 Hz (default =
%                  {[32 1000], [64 2000], [128 10000]})
%   configs        cell-array with the names of the configurations, see below (default =
%                  all)
%   mintime        each call is repeated until this much time (in s) has passed, at
%                  least 3 and at most 20 times, and the minimum is taken (default = 0.5)
%   matlabthreads  number of MATLAB computational threads (default = [], unchanged)
%
% The configurations are typical calls by FT_FREQANALYSIS:
%   mtmfft_hanning     hanning taper, 1-100 Hz
%   mtmfft_dpss        dpss tapers with 4 Hz smoothing, 1-100 Hz
%   mtmfft_dpss_adapt  as mtmfft_dpss, with adaptive weights
%   mtmconvol_hanning  hanning taper, 2-60 Hz in steps of 2 Hz, windows of 5 cycles,
%                      every 10 ms
%   mtmconvol_dpss     dpss tapers, 2-60 Hz, windows of 0.5 s, smoothing 0.4 times the
%                      frequency but at least 4 Hz, every 10 ms
%   wavelet            Morlet wavelets of 7 cycles, 2-60 Hz, every 10 ms
%   irasa              IRASA fractal spectrum (hanning taper, 10 windows, 17 factors in
%                      hset), 1-100 Hz
%   irasa_original     the original spectrum of IRASA (the same windows), 1-100 Hz
%
% The output is a structure with the fields
%   info       the MATLAB and Julia versions and the number of threads
%   firstcall  the time of the first call to Julia in the session (starting Julia, loading
%              the package, compiling), in s
%   compile    per configuration the time of the first Julia call (mostly compilation)
%   timing     per configuration and size the minimum time of a call with MATLAB (with the
%              tapers of the previous call reused, as for trials of equal length, and with
%              the function cleared before every call, so that the tapers are computed),
%              with Julia (the total as seen from MATLAB), of the Julia function itself,
%              and of FieldTrip.mexcall, in s
%
% MATLAB's FT_SPECEST_MTMFFT and FT_SPECEST_MTMCONVOL keep the tapers (and wavelets) of
% the previous call in persistent variables, which FT_FREQANALYSIS benefits from for
% trials of equal length; the Julia functions compute them at every call. The time of
% MATLAB with the function cleared includes reading the function again (about 1 ms).
%
% The Julia backend has to be available (Mex.jl on the path), and the Signal Processing
% Toolbox (dpss).
%
% See also SPECEST_CASES, BENCHMARK_PREPROC

sizes         = {[32 1000], [64 2000], [128 10000]};
configs       = {'mtmfft_hanning', 'mtmfft_dpss', 'mtmfft_dpss_adapt', 'mtmconvol_hanning', 'mtmconvol_dpss', 'wavelet', 'irasa', 'irasa_original'};
mintime       = 0.5;
matlabthreads = [];
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'sizes',         sizes         = varargin{i+1};
    case 'configs',       configs       = varargin{i+1};
    case 'mintime',       mintime       = varargin{i+1};
    case 'matlabthreads', matlabthreads = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end

if ~isempty(matlabthreads)
  maxNumCompThreads(matlabthreads);
end
try, ft_warning off; end

% the first call to Julia, which starts it
t0 = tic;
[ok, msg] = ft_julia_call();
assert(ok, 'Julia is not available: %s', msg);
firstcall = toc(t0);

info = struct( ...
  'matlab',         version, ...
  'matlabthreads',  maxNumCompThreads, ...
  'julia',          jl.eval('string(VERSION)'), ...
  'juliathreads',   double(jl.eval('Threads.nthreads()')), ...
  'blasthreads',    double(jl.eval('Int(FieldTrip.Shared.LinearAlgebra.BLAS.get_num_threads())')), ...
  'dpss',           which('dpss'));
fprintf('MATLAB %s with %d threads, Julia %s with %d threads (BLAS %d)\n', info.matlab, info.matlabthreads, info.julia, info.juliathreads, info.blasthreads);
fprintf('first call to Julia (start, load, compile): %.1f s\n', firstcall);

% the compilation of each configuration, with the smallest data
compile = struct('config', configs, 'time', nan);
for i=1:numel(configs)
  [fname, args] = arguments(configs{i}, sizes{1});
  t0 = tic;
  ft_julia_call(fname, args(1:2), args(3:end));
  compile(i).time = toc(t0);
  fprintf('first Julia call of %-18s %6.2f s\n', configs{i}, compile(i).time);
end

fprintf('\n%-18s %-11s %10s %10s %10s %10s %10s %9s %9s\n', 'config', 'size', 'matlab', 'mat.cold', 'julia', 'jl func', 'mexcall', 'jl/mat', 'jl/cold');
timing = struct('config', {}, 'size', {}, 'matlab', {}, 'matlabcold', {}, 'julia', {}, 'function', {}, 'mexcall', {});
for i=1:numel(configs)
  for j=1:numel(sizes)
    [fname, args] = arguments(configs{i}, sizes{j});
    tm = measure(@() feval(fname, args{:}), mintime, false);
    tc = measure(@() coldcall(fname, args), mintime, false);
    [tj, tf, tx] = measure(@() ft_julia_call(fname, args(1:2), args(3:end)), mintime, true);
    timing(end+1) = struct('config', configs{i}, 'size', sizes{j}, 'matlab', tm, 'matlabcold', tc, 'julia', tj, 'function', tf, 'mexcall', tx); %#ok<AGROW>
    fprintf('%-18s %-11s %10s %10s %10s %10s %10s %9.2f %9.2f\n', configs{i}, sprintf('%dx%d', sizes{j}), ms(tm), ms(tc), ms(tj), ms(tf), ms(tx), tj/tm, tj/tc);
  end
end

result = struct('info', info, 'firstcall', firstcall, 'compile', compile, 'timing', timing);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function coldcall(fname, args)
% clear the persistent variables (the tapers of the previous call) before the call
clear(fname);
feval(fname, args{:});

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
function [fname, args] = arguments(config, sz)
% the data (seeded) and the arguments of a configuration
fs   = 1000;
s    = RandStream('mt19937ar', 'Seed', 1);
dat  = randn(s, sz(1), sz(2)) + sin(2*pi*10*(0:sz(2)-1)/fs);
time = (0:sz(2)-1)/fs;
toi  = time(1):0.01:time(end);
foi  = 2:2:60;
switch config
  case 'mtmfft_hanning'
    fname = 'ft_specest_mtmfft';
    opt = {'taper', 'hanning', 'freqoi', 1:100};
  case 'mtmfft_dpss'
    fname = 'ft_specest_mtmfft';
    opt = {'taper', 'dpss', 'tapsmofrq', 4, 'freqoi', 1:100};
  case 'mtmfft_dpss_adapt'
    fname = 'ft_specest_mtmfft';
    opt = {'taper', 'dpss', 'tapsmofrq', 4, 'freqoi', 1:100, 'weightopt', 'adapt'};
  case 'mtmconvol_hanning'
    fname = 'ft_specest_mtmconvol';
    opt = {'taper', 'hanning', 'freqoi', foi, 'timwin', 5./foi, 'timeoi', toi};
  case 'mtmconvol_dpss'
    fname = 'ft_specest_mtmconvol';
    opt = {'taper', 'dpss', 'freqoi', foi, 'timwin', 0.5*ones(size(foi)), 'tapsmofrq', max(4, 0.4*foi), 'timeoi', toi};
  case 'wavelet'
    fname = 'ft_specest_wavelet';
    opt = {'freqoi', foi, 'width', 7, 'timeoi', toi};
  case 'irasa'
    fname = 'ft_specest_irasa';
    opt = {'freqoi', 1:100};
  case 'irasa_original'
    fname = 'ft_specest_irasa';
    opt = {'freqoi', 1:100, 'output', 'original'};
  otherwise
    error('unknown configuration %s', config);
end
args = [{dat, time}, opt, {'verbose', false}];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function s = ms(t)
s = sprintf('%.1f ms', 1000*t);
