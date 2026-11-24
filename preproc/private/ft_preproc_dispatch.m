function [out, backend] = ft_preproc_dispatch(fname, args, extra, nout)

% FT_PREPROC_DISPATCH is the backend selection for the FT_PREPROC_xxx gateway
% functions. It is called by the gateways, not by the user.
%
% Use as
%   [out, backend] = ft_preproc_dispatch(fname, args, extra, nout)
% where
%   fname = string, name of the FT_PREPROC_xxx function
%   args  = cell-array with the positional input arguments, as specified by the caller
%   extra = cell-array with the remaining input arguments (varargin of the gateway),
%           which may end with the key-value pair 'backend', 'matlab' or 'julia'
%   nout  = number of output arguments requested from the gateway
% The output is a cell-array with the output arguments.
%
% The default backend is 'matlab', which is the original implementation that is in the
% subdirectory PREPROC/MATLAB. The 'julia' backend is implemented for a subset of the
% functions (see the local function JULIAPORTED), for the others it gives an error.
% If Julia is not available, the 'julia' backend falls back to the 'matlab' backend
% with a warning with the identifier 'FieldTrip:preproc:julia'.
%
% See also FT_JULIA_CALL, FT_PREPROC_LOWPASSFILTER, FT_PREPROC_SMOOTH

backend = 'matlab';  % this is the default for all gateways

% an optional trailing key-value pair specifies the backend
if numel(extra)>=2 && ischar(extra{end-1}) && strcmp(extra{end-1}, 'backend')
  backend = extra{end};
  extra   = extra(1:end-2);
  if isempty(extra)
    % To specify the backend, the caller has to supply all positional arguments, with []
    % for the defaults. Those are removed again, so that the implementation sees the same
    % number of input arguments as without the backend (some functions, e.g.
    % ft_preproc_rereference, check nargin). The data itself is never removed.
    while numel(args)>1 && isempty(args{end})
      args(end) = [];
    end
  end
end

% the remaining input arguments are passed to the implementation as they are
args = [args(:)' extra(:)'];

nout = max(nout, 1);
out  = cell(1, nout);

switch backend
  case 'matlab'
    fun = matlabhandle(fname);
    [out{:}] = fun(args{:});
  case 'julia'
    if ~juliaported(fname)
      error('FieldTrip:preproc:backend', 'the ''julia'' backend is not implemented yet for %s', fname);
    end
    [ok, msg] = ft_julia_call();
    if ok
      out = ft_julia_call(fname, juliaargs(fname, args), julianout(fname, nout));
      out = juliaout(fname, out, nout);
    else
      warning('FieldTrip:preproc:julia', 'Julia is not available (%s), falling back to the ''matlab'' backend', msg);
      backend = 'matlab';
      fun = matlabhandle(fname);
      [out{:}] = fun(args{:});
    end
  otherwise
    error('FieldTrip:preproc:backend', 'unsupported backend ''%s'', should be ''matlab'' or ''julia''', string(backend));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tf = juliaported(fname)
% the functions that have a Julia implementation in the package FieldTripPreproc
ported = {
  'ft_preproc_rectify'
  'ft_preproc_derivative'
  'ft_preproc_detrend'
  'ft_preproc_polyremoval'
  'ft_preproc_baselinecorrect'
  'ft_preproc_standardize'
  'ft_preproc_rereference'
  'ft_preproc_padding'
  'ft_preproc_medianfilter'
  'ft_preproc_slidingrange'
  'ft_preproc_smooth'
  'ft_preproc_hilbert'
  'ft_preproc_denoise'
  'ft_preproc_dftfilter'
  'ft_preproc_resample'
  };
tf = any(strcmp(fname, ported));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function args = juliaargs(fname, args)
% The options are handled on the MATLAB side: the Julia functions get explicit
% arguments, without the [] and optional-argument conventions of the MATLAB
% originals. The defaults here are those of the originals in PREPROC/MATLAB.
if isempty(args)
  error('FieldTrip:preproc:args', 'not enough input arguments');
end
dat = args{1};
nin = numel(args);
switch fname
  case 'ft_preproc_rectify'
    maxargs = 1;
    args = {dat};
  case 'ft_preproc_derivative'
    maxargs = 3;
    args = {dat, opt(args, 2, 1), opt(args, 3, 1)};
    nanwarning(dat);
  case 'ft_preproc_detrend'
    maxargs = 3;
    args = {dat, opt(args, 2, 1), opt(args, 3, size(dat,2))};
    nanwarning(dat);
  case 'ft_preproc_polyremoval'
    maxargs = 5;
    if numel(args)<2 || isempty(args{2})
      error('FieldTrip:preproc:args', 'the order of the polynomial should be specified');
    end
    args = {dat, args{2}, opt(args, 3, 1), opt(args, 4, size(dat,2)), opt(args, 5, true)};
    nanwarning(dat);
  case 'ft_preproc_baselinecorrect'
    maxargs = 3;
    args = {dat, opt(args, 2, 1), opt(args, 3, size(dat,2))};
    nanwarning(dat);
  case 'ft_preproc_standardize'
    maxargs = 4;
    state = opt(args, 4, []);
    if isempty(state)
      state = struct('s', [], 'ss', [], 'n', []);
    end
    args = {dat, opt(args, 2, 1), opt(args, 3, size(dat,2)), state.s, state.ss, state.n};
    nanwarning(dat);
  case 'ft_preproc_rereference'
    maxargs = 5;
    refchan = opt(args, 2, 1:size(dat,1));
    if ischar(refchan) && strcmp(refchan, 'all')
      refchan = 1:size(dat,1);
    end
    method    = opt(args, 3, 'avg');
    handlenan = opt(args, 4, false);
    if nin<5 && isequal(method, 'rest')
      ft_error('Leadfield is required to re-refer to REST');
    elseif nin==5 && isempty(args{5})
      ft_error('Leadfield is empty');
    end
    leadfield = opt(args, 5, []);
    hasnan = any(any(isnan(dat(refchan,:))));
    if ~(hasnan && handlenan)
      nanwarning(dat);
    end
    args = {dat, refchan, method, handlenan, leadfield};
  case 'ft_preproc_padding'
    maxargs = 4;
    if nin<3
      error('FieldTrip:preproc:args', 'not enough input arguments');
    end
    args = {dat, args{2}, args{3}, opt(args, 4, args{3})};
  case 'ft_preproc_medianfilter'
    maxargs = 2;
    if nin<2 || isempty(args{2})
      ft_error('the order of the median filter is not specified');
    end
    args = {dat, args{2}};
    nanwarning(dat);
  case 'ft_preproc_slidingrange'
    % the original takes a varargin, of which only the first element is used (as 'normalize')
    maxargs = inf;
    normalize = opt(args, 3, false);
    if nin>3
      normalize = opt(args, 4, false);
    end
    args = {dat, args{2}, istrue(normalize)};
    nanwarning(dat);
  case 'ft_preproc_smooth'
    maxargs = 3;
    if nin<2
      error('FieldTrip:preproc:args', 'not enough input arguments');
    end
    if isequal(args{2}, 'regsmooth')
      error('FieldTrip:preproc:backend', 'the ''regsmooth'' option of %s is not implemented for the ''julia'' backend', fname);
    end
    args = {dat, args{2}};
    nanwarning(dat);
  case 'ft_preproc_hilbert'
    maxargs = 4;
    nanwarning(dat);
    args = {dat, opt(args, 2, 'abs'), logical(opt(args, 3, false)), opt(args, 4, 0)};
  case 'ft_preproc_denoise'
    maxargs = 3;
    if nin<2
      error('FieldTrip:preproc:args', 'not enough input arguments');
    end
    refdat = args{2};
    if any(isnan(dat(:))) || any(isnan(refdat(:)))
      ft_warning('FieldTrip:dataContainsNaN', 'data contains NaN values');
    end
    args = {dat, refdat, double(opt(args, 3, 0))};
  case 'ft_preproc_dftfilter'
    % ft_preproc_dftfilter(dat, Fs, Fl, varargin), the options are key-value pairs
    maxargs = inf;
    if nin<2
      error('FieldTrip:preproc:args', 'not enough input arguments');
    end
    Fs = args{2};
    Fl = opt(args, 3, 50);
    keyval = args(4:end);
    dftreplace        = ft_getopt(keyval, 'dftreplace',        'zero');
    dftbandwidth      = ft_getopt(keyval, 'dftbandwidth',      [1 2 3]);
    dftneighbourwidth = ft_getopt(keyval, 'dftneighbourwidth', [2 2 2]);
    if isequal(dftreplace, 'zero')
      dftbandwidth      = nan(size(Fl));
      dftneighbourwidth = nan(size(Fl));
    end
    nanwarning(dat);
    args = {dat, double(Fs), double(Fl(:)), char(dftreplace), double(dftbandwidth(:)), double(dftneighbourwidth(:))};
  case 'ft_preproc_resample'
    maxargs = 4;
    if nin<4
      error('FieldTrip:preproc:args', 'not enough input arguments');
    end
    [Fold, Fnew, method] = args{2:4};
    if Fold==Fnew
      ft_warning('requested sampling rate after resampling is the same as the sampling rate of the data, no resampling is performed');
    end
    nanwarning(dat);
    % the Julia function reproduces either the Signal Processing Toolbox or the
    % replacements in fieldtrip/external/signal, whichever is used by the original
    switch method
      case 'decimate'
        variant = signalvariant('filtfilt');
      otherwise
        variant = signalvariant('resample');
    end
    args = {dat, double(Fold), double(Fnew), char(method), variant};
  otherwise
    error('FieldTrip:preproc:backend', 'no Julia arguments defined for %s', fname);
end
if nin>maxargs
  error('FieldTrip:preproc:args', 'too many input arguments');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function n = julianout(fname, nout)
% the number of outputs of the Julia function, which can differ from that of the original
switch fname
  case 'ft_preproc_standardize'
    n = 4;  % dat, s, ss, n, which are assembled into dat and state
  otherwise
    n = nout;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function out = juliaout(fname, out, nout)
% convert the outputs of the Julia function to those of the original
switch fname
  case 'ft_preproc_standardize'
    out = {out{1}, struct('s', out{2}, 'ss', out{3}, 'n', out{4})};
end
out = out(1:nout);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val = opt(args, i, default)
% optional input argument i, which is the default if it is missing or empty
if numel(args)>=i && ~isempty(args{i})
  val = args{i};
else
  val = default;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function variant = signalvariant(fun)
% 'compat' if the signal processing function is the replacement in
% fieldtrip/external/signal, 'matlab' if it is that of the Signal Processing Toolbox
if contains(which(fun), fullfile('external', 'signal'))
  variant = 'compat';
else
  variant = 'matlab';
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function nanwarning(dat)
% the same warning as in the MATLAB originals
if any(isnan(dat(:)))
  ft_warning('FieldTrip:dataContainsNaN', 'data contains NaN values');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fun = matlabhandle(fname)
% The original functions are in the subdirectory PREPROC/MATLAB, which is deliberately
% not on the MATLAB path, since they have the same name as the gateways. A function
% handle that is created while that directory is the current directory stays bound to
% the file in that directory. The handles are cached.
persistent handles
if isempty(handles)
  handles = struct();
end
if ~isfield(handles, fname)
  mdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'matlab');
  old  = cd(mdir);
  restore = onCleanup(@() cd(old));
  fun  = str2func(fname);
  info = functions(fun);
  if ~isempty(info.file) && ~strcmp(fileparts(info.file), mdir)
    error('FieldTrip:preproc:backend', 'the function %s resolved to %s instead of the file in %s', fname, info.file, mdir);
  end
  handles.(fname) = fun;
end
fun = handles.(fname);
