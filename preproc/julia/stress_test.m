function result = stress_test(varargin)

% STRESS_TEST calls the Julia implementation of the ported FT_PREPROC_xxx functions many
% times in one MATLAB session, to check the stability of the MATLAB-Julia bridge: no
% crashes, no growth of the memory, and errors that are passed on as MATLAB errors.
% Half of the calls are cases from PREPROC_CASES (including the edge cases and the
% cases that give an error), the other half are calls with random data (random size,
% type and NaNs) and random option values, which can also be invalid. A fraction of
% the random calls is also run with the MATLAB backend, and the error status and the
% output are compared.
%
% Use as
%   result = stress_test(...)
% with the options specified as key-value pairs
%   ncall      number of calls (default = 10000)
%   seed       seed of the random number generator (default = 1)
%   compare    fraction of the random calls that is also run with the MATLAB backend
%              (default = 0.1)
%   meminterval  the memory is recorded every this many calls (default = 250)
%   logfile    name of a text file to which every call is written before it is made,
%              so that the call is known if MATLAB crashes (default = '', no file)
%
% The output is a structure with the fields
%   call     structure array, one element per call, with the fields fname, label,
%            size, class, err, time, compared, and for the compared calls merr (the
%            error of the MATLAB backend) and reldiff (the largest relative difference
%            over the outputs), and case (the call, only for compared calls that differ
%            in error status or with a relative difference above 1e-6)
%   memory   structure array with the fields call, rss (resident memory of the MATLAB
%            process, which includes Julia, in MB) and jlive (the live bytes of the
%            Julia heap, in MB)
%   gc       the live bytes of the Julia heap after a full garbage collection, at the
%            start and at the end, in MB
%
% The Julia backend has to be available (Mex.jl on the path).
%
% See also PREPROC_CASES, PREPROC_RUNCASE, PARITY_REPORT

ncall       = 10000;
seed        = 1;
compare     = 0.1;
meminterval = 250;
logfile     = '';
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'ncall',       ncall       = varargin{i+1};
    case 'seed',        seed        = varargin{i+1};
    case 'compare',     compare     = varargin{i+1};
    case 'meminterval', meminterval = varargin{i+1};
    case 'logfile',     logfile     = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end

ws = warning('off', 'all');
restorews = onCleanup(@() warning(ws));
try, ft_warning off; end
try, ft_notice off;  end
try, ft_info off;    end

% the cases of the ported functions, the online functions are not ported
functions = preproc_cases;
functions = functions(~contains(functions, 'online'));
cases = [];
for i=1:numel(functions)
  cases = [cases, preproc_cases(functions{i})]; %#ok<AGROW>
end

rng(seed, 'twister');

% start Julia, and the memory at the start after a garbage collection
preproc_runcase(cases(1), 'julia');
result.gc = [juliagc, nan];

call   = struct('fname', {}, 'label', {}, 'size', {}, 'class', {}, 'err', {}, 'time', {}, 'compared', {}, 'merr', {}, 'reldiff', {}, 'case', {});
memory = struct('call', {}, 'rss', {}, 'jlive', {});
memory(end+1) = memstate(0);
t0 = tic;
for i=1:ncall
  if rand<0.5
    c = cases(randi(numel(cases)));
    israndom = false;
  else
    c = randomcall(functions{randi(numel(functions))});
    israndom = true;
  end
  dat = c.args{1};
  if ~isempty(logfile)
    fid = fopen(logfile, 'a');
    fprintf(fid, '%d %s %s [%s] %s\n', i, c.fname, c.label, num2str(size(dat)), class(dat));
    fclose(fid);
  end
  t = tic;
  [out, err] = preproc_runcase(c, 'julia');
  r = struct('fname', c.fname, 'label', c.label, 'size', size(dat), 'class', class(dat), 'err', err, 'time', toc(t), 'compared', false, 'merr', '', 'reldiff', nan, 'case', []);
  if israndom && rand<compare
    [mout, merr] = preproc_runcase(c, 'matlab');
    r.compared = true;
    r.merr = merr;
    if isempty(err) && isempty(merr)
      r.reldiff = maxreldiff(out, mout);
    end
    if isempty(err)~=isempty(merr) || r.reldiff>1e-6
      r.case = c;
    end
  end
  call(end+1) = r; %#ok<AGROW>
  if mod(i, meminterval)==0
    memory(end+1) = memstate(i); %#ok<AGROW>
    fprintf('%5d calls, %5.0f s, rss %6.0f MB, julia heap %6.1f MB\n', i, toc(t0), memory(end).rss, memory(end).jlive);
  end
end
result.gc(2)  = juliagc;
result.call   = call;
result.memory = memory;

% summary
fprintf('\n%d calls in %.0f s, %d with an error\n', ncall, toc(t0), sum(~cellfun(@isempty, {call.err})));
fprintf('%-28s %6s %6s %8s %8s %10s\n', 'function', 'calls', 'errors', 'compared', 'status', 'reldiff');
for i=1:numel(functions)
  sel  = strcmp({call.fname}, functions{i});
  cmp  = sel & [call.compared];
  cmpd = call(cmp);
  nstatus = sum(cellfun(@isempty, {cmpd.err}) ~= cellfun(@isempty, {cmpd.merr}));
  fprintf('%-28s %6d %6d %8d %8d %10.1e\n', functions{i}, sum(sel), sum(sel & ~cellfun(@isempty, {call.err})), sum(cmp), nstatus, max([cmpd.reldiff, 0]));
end
fprintf('memory: rss %.0f MB at the start, %.0f MB at the end (max %.0f MB); julia heap after GC %.1f MB at the start, %.1f MB at the end\n', ...
  memory(1).rss, memory(end).rss, max([memory.rss]), result.gc(1), result.gc(2));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function m = memstate(i)
[~, rss] = system(sprintf('ps -o rss= -p %d', feature('getpid')));
m = struct('call', i, 'rss', str2double(rss)/1024, 'jlive', double(jl.eval('Int64(Base.gc_live_bytes())'))/2^20);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function mb = juliagc
mb = double(jl.eval('begin GC.gc(); Int64(Base.gc_live_bytes()) end'))/2^20;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function d = maxreldiff(a, b)
% the largest difference over the numeric outputs, relative to the largest absolute
% value of the MATLAB output; inf for a difference in number, class, size or NaNs
d = 0;
if numel(a)~=numel(b)
  d = inf;
  return
end
for k=1:numel(a)
  x = a{k}; y = b{k};
  if ~(isnumeric(y) || islogical(y))
    continue
  elseif ~strcmp(class(x), class(y)) || ~isequal(size(x), size(y)) || ~isequal(isnan(x), isnan(y))
    d = inf;
    return
  end
  x = double(x(isfinite(y))); y = double(y(isfinite(y)));
  if ~isempty(y) && max(abs(y))>0
    d = max(d, max(abs(x-y))/max(abs(y)));
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = randomcall(fname)
% a call with random data and random option values, some of which are invalid
nchan   = randi(64);
nsample = round(exp(rand*log(50000)));
dat     = randn(nchan, nsample) + 10*randn(nchan, 1);
u = rand;
if u<0.1
  dat = single(dat);
elseif u<0.15
  dat = int16(100*dat);
end
if rand<0.05 && ~isinteger(dat)
  dat(randi(numel(dat))) = nan;
end
n  = nsample;
b  = randi(n);
e  = randi([b n]);
Fs = pick({250, 500, 1000, 1017.25, 2048});
nyq = Fs/2;
switch fname
  case 'ft_preproc_rectify',         args = {dat};                                              nout = 1;
  case 'ft_preproc_derivative',      args = {dat, randi(3)};                                    nout = 1;
  case 'ft_preproc_detrend',         args = {dat, b, e};                                        nout = 3;
  case 'ft_preproc_baselinecorrect', args = {dat, b, e};                                        nout = 2;
  case 'ft_preproc_polyremoval',     args = {dat, randi([0 4]), b, e, rand<0.8};                nout = 3;
  case 'ft_preproc_standardize',     args = {dat, b, e, []};                                    nout = 2;
  case 'ft_preproc_rereference'
    if rand<0.5, ref = 1:nchan; else, ref = unique(randi(nchan, 1, randi(nchan))); end
    args = {dat, ref, pick({'avg', 'median'}), rand<0.3};                                       nout = 2;
  case 'ft_preproc_medianfilter',    args = {dat, randi(51)};                                   nout = 1;
  case 'ft_preproc_slidingrange',    args = {dat, 2*randi(50)-1, rand<0.5};                     nout = 1;
  case 'ft_preproc_smooth',          args = {dat, randi(101)};                                  nout = 1;
  case 'ft_preproc_padding'
    args = {dat, pick({'zero', 'mean', 'localmean', 'edge', 'mirror', 'nan', 'remove'}), randi([0 min(n, 500)])};  nout = 1;
  case 'ft_preproc_hilbert'
    args = {dat, pick({'abs', 'complex', 'real', 'imag', 'absreal', 'absimag', 'angle'}), [], []};  nout = 1;
  case 'ft_preproc_denoise'
    ref = randn(randi(3), nsample);
    if isa(dat, 'single'), ref = single(ref); end
    args = {dat, ref, rand<0.3};                                                                nout = 2;
  case 'ft_preproc_dftfilter',       args = {dat, Fs, pick({50, [50 100 150], 60})};            nout = 1;
  case 'ft_preproc_resample'
    args = {dat, Fs, pick({100, 250, 333.3, 500, 1500}), pick({'resample', 'decimate', 'downsample', 'fft'})};  nout = 3;
  otherwise
    % the filters, with frequencies that are mostly valid
    switch fname
      case 'ft_preproc_lowpassfilter',  F = rand*0.6*Fs;
      case 'ft_preproc_highpassfilter', F = 0.5 + rand*0.5*nyq;
      otherwise,                        F = sort(0.5 + rand(1, 2)*0.9*nyq);
    end
    type = pick({'but', 'but', 'firws', 'fir', 'firls'});
    if strcmp(type, 'but')
      order = randi(6);
      dir   = pick({'twopass', 'onepass', 'onepass-reverse', 'twopass-reverse', 'twopass-average'});
    else
      order = [];
      dir   = pick({'twopass', 'onepass', 'onepass-zerophase', 'onepass-minphase'});
    end
    args = {dat, Fs, F, order, type, dir, [], [], [], [], [], []};
    nout = 3;
end
c = struct('label', 'random', 'fname', fname, 'args', {args}, 'nout', nout, 'seq', []);

function x = pick(list)
x = list{randi(numel(list))};
