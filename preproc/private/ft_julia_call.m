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
% the output arguments. A Julia function that returns multiple outputs returns them
% in a Vector{Any}, which arrives in MATLAB as a cell-array. Errors in Julia are re-raised as MATLAB
% errors with the identifier 'FieldTrip:preproc:julia'.
%
% The functions are called through FieldTripPreproc.mexcall, which catches errors in
% Julia and returns them as a message. A Julia exception must not reach Mex.jl, since
% its conversion into a MATLAB exception leaves mxArrays behind that are freed twice,
% which crashes MATLAB at a later call. For the same reason the Julia code that is
% evaluated at the start catches its own errors.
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

jname = regexprep(fname, '^ft_preproc_', '');
jfun  = ['FieldTripPreproc.' jname];
status = jl.call('FieldTripPreproc.mexcall', jname, args{:});
if ~status{1}
  error('FieldTrip:preproc:julia', 'error in the Julia function %s: %s', jfun, strtrim(status{2}));
end
result = status{2};

% a function with one output returns an array, a function with multiple outputs
% returns a vector of arrays (a cell-array in MATLAB)
if iscell(result)
  if numel(result)<nout
    error('FieldTrip:preproc:julia', 'the Julia function %s returns %d outputs, %d requested', jfun, numel(result), nout);
  end
  varargout = {result(1:nout)};
elseif nout==1
  varargout = {{result}};
else
  error('FieldTrip:preproc:julia', 'the Julia function %s returns 1 output, %d requested', jfun, nout);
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
% the Julia code returns an empty string on success, or the error message
code = [ ...
  'try; ' ...
  '@eval Main import Pkg; ' ...
  sprintf('@eval Main Pkg.activate("%s"; io=devnull); ', strrep(pkgdir, '\', '/')) ...
  '@eval Main using FieldTripPreproc; ' ...
  '""; ' ...
  'catch err; sprint(showerror, err); end'];
try
  err = jl.eval(code);
catch e
  err = e.message;
end
if isempty(err)
  ok = true;
else
  msg = sprintf('could not load the Julia package FieldTripPreproc (has julia/setup.jl been run?): %s', strtrim(err));
end
