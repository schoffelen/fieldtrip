function varargout = ft_julia_call(fname, args, nout)

% FT_JULIA_CALL calls a function of the Julia package FieldTripPreproc (in
% PREPROC/JULIA/FIELDTRIPPREPROC) from MATLAB. It is used by FT_PREPROC_DISPATCH and
% not by the user. The Julia session is embedded in MATLAB with Mex.jl, it is started
% at the first call and kept alive for the rest of the MATLAB session.
%
% Use as
%   [ok, msg] = ft_julia_call()
% to start Julia if that has not happened yet and to check whether it is available,
% where ok is true or false and msg describes the reason in case of false, and as
%   out = ft_julia_call(fname, args, nout)
% where
%   fname = string, name of the FT_PREPROC_xxx function, e.g. 'ft_preproc_rectify'
%   args  = cell-array with the positional input arguments
%   nout  = number of output arguments requested (default = 1)
% The function FieldTripPreproc.xxx is called, and the output is a cell-array with
% the output arguments. A function that returns multiple outputs should return a
% tuple. Errors in Julia are re-raised as MATLAB errors with the identifier
% 'FieldTrip:preproc:julia'.
%
% The dependencies of the Julia package have to be installed once, see
% PREPROC/JULIA/README.md.
%
% See also FT_PREPROC_DISPATCH

persistent state
if isempty(state)
  state = struct('ok', [], 'msg', '');
end

% only a successful start is remembered, so that a failed start (e.g. because the
% Mex.jl folder was not on the path yet) is retried at the next call
if isempty(state.ok) || ~state.ok
  [state.ok, state.msg] = julia_start();
end

if nargin==0
  varargout = {state.ok, state.msg};
  return
end

if nargin<3
  nout = 1;
end
nout = max(nout, 1);

if ~state.ok
  error('FieldTrip:preproc:julia', 'Julia is not available: %s', state.msg);
end

jfun = ['FieldTripPreproc.' regexprep(fname, '^ft_preproc_', '')];
try
  result = jl.call(jfun, args{:});
catch err
  error('FieldTrip:preproc:julia', 'error in the Julia function %s: %s', jfun, strtrim(err.message));
end

if nout==1
  varargout = {{result}};
elseif iscell(result) && numel(result)>=nout
  varargout = {result(1:nout)};
else
  error('FieldTrip:preproc:julia', 'the Julia function %s should return a tuple with %d outputs', jfun, nout);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ok, msg] = julia_start()
ok  = false;
msg = '';
if ~any(exist('jl') == [2 3 8])
  msg = sprintf('the Mex.jl function ''jl'' is not on the MATLAB path (exist=%d, which=''%s'')', exist('jl'), which('jl'));
  return
end
pkgdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'julia', 'FieldTripPreproc');
if ~exist(fullfile(pkgdir, 'Project.toml'), 'file')
  msg = sprintf('the Julia package is not found in %s', pkgdir);
  return
end
try
  jl.eval('import Pkg');
  jl.eval(sprintf('Pkg.activate("%s"; io=devnull)', strrep(pkgdir, '\', '/')));
  jl.eval('using FieldTripPreproc');
  ok = true;
catch err
  msg = sprintf('could not load the Julia package FieldTripPreproc (has julia/setup.jl been run?): %s', strtrim(err.message));
end
