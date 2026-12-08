function [out, backend] = ft_preproc_dispatch(fname, nout, args, varargin)

% FT_PREPROC_DISPATCH is the backend selection for the FT_PREPROC_xxx gateway
% functions. It is called by the gateways, not by the user.
%
% Use as
%   [out, backend] = ft_preproc_dispatch(fname, nout, args, ...)
% where
%   fname = string, name of the FT_PREPROC_xxx function
%   nout  = number of output arguments requested from the gateway
%   args  = cell-array with the required input arguments
%   ...   = the optional input arguments as key-value pairs, which may include the
%           key-value pair 'backend', 'matlab' or 'julia'
% The output is a cell-array with the output arguments. The gateway converts the
% optional input arguments into key-value pairs with FIXVARARGIN.
%
% The default backend is 'matlab', which is the original implementation that is in the
% subdirectory PREPROC/MATLAB. The 'julia' backend is implemented for a subset of the
% functions (see the local function JULIAPORTED), for the others it gives an error.
% If Julia is not available, the 'julia' backend falls back to the 'matlab' backend
% with a warning with the identifier 'FieldTrip:preproc:julia'.
%
% See also FT_JULIA_CALL, FT_PREPROC_LOWPASSFILTER, FT_PREPROC_SMOOTH

% the backend is not passed on to the implementation
backend = ft_getopt(varargin, 'backend', 'matlab');
sel = find(strcmp(varargin(1:2:end), 'backend'));
varargin([2*sel-1 2*sel]) = [];

nout = max(nout, 1);
out  = cell(1, nout);

switch backend
  case 'matlab'
    fun = matlabhandle(fname);
    [out{:}] = fun(args{:}, varargin{:});
  case 'julia'
    if ~juliaported(fname)
      error('FieldTrip:preproc:backend', 'the ''julia'' backend is not implemented yet for %s', fname);
    end
    [ok, msg] = ft_julia_call();
    if ok
      % the options are passed as keyword arguments, see FieldTrip.mexcall
      out = ft_julia_call(fname, args, [varargin juliavariants(fname)]);
      if numel(out)<nout
        % e.g. the brickwall filter has no filter coefficients
        error('FieldTrip:preproc:args', 'Output argument (and possibly others) not assigned a value in the execution with "%s" function.', fname);
      end
      out = out(1:nout);
    else
      warning('FieldTrip:preproc:julia', 'Julia is not available (%s), falling back to the ''matlab'' backend', msg);
      backend = 'matlab';
      fun = matlabhandle(fname);
      [out{:}] = fun(args{:}, varargin{:});
    end
  otherwise
    error('FieldTrip:preproc:backend', 'unsupported backend ''%s'', should be ''matlab'' or ''julia''', string(backend));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function tf = juliaported(fname)
% the functions that have a Julia implementation in the Julia package (FieldTrip.Preproc)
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
  'ft_preproc_lowpassfilter'
  'ft_preproc_highpassfilter'
  'ft_preproc_bandpassfilter'
  'ft_preproc_bandstopfilter'
  };
tf = any(strcmp(fname, ported));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function opt = juliavariants(fname)
% The Julia implementations of these functions reproduce either the Signal Processing
% Toolbox or the replacements in fieldtrip/external/signal, whichever is used by the
% original, which depends on the MATLAB path.
switch fname
  case {'ft_preproc_lowpassfilter', 'ft_preproc_highpassfilter', 'ft_preproc_bandpassfilter', 'ft_preproc_bandstopfilter'}
    opt = {'variants', struct('butter', signalvariant('butter'), 'fir1', signalvariant('fir1'), 'filtfilt', signalvariant('filtfilt'), 'firls', signalvariant('firls'))};
  case 'ft_preproc_resample'
    opt = {'variants', struct('resample', signalvariant('resample'), 'filtfilt', signalvariant('filtfilt'))};
  otherwise
    opt = {};
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function variant = signalvariant(fun)
% 'compat' if the signal processing function is the replacement in
% fieldtrip/external/signal, 'matlab' if it is that of the Signal Processing Toolbox
%
% WHICH takes a few ms, which is called for up to four functions at every call of a
% filter, so the result is remembered. FT_DEFAULTS adds or removes external/signal on
% the path according to ft_default.toolbox.signal, so the remembered results are
% discarded when that changes; after changing the path otherwise, use
%   clear ft_preproc_dispatch
global ft_default
persistent cache cachekey
key = '';
if isfield(ft_default, 'toolbox') && isfield(ft_default.toolbox, 'signal')
  key = ft_default.toolbox.signal;
end
if isempty(cache) || ~isequal(cachekey, key)
  cache    = struct();
  cachekey = key;
end
if ~isfield(cache, fun)
  if contains(which(fun), fullfile('external', 'signal'))
    cache.(fun) = 'compat';
  else
    cache.(fun) = 'matlab';
  end
end
variant = cache.(fun);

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
