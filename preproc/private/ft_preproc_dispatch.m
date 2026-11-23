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
      out = ft_julia_call(fname, args, nout);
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
  };
tf = any(strcmp(fname, ported));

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
