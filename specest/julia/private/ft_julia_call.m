function varargout = ft_julia_call(fname, args, options)

% FT_JULIA_CALL calls a function of the Julia package FieldTrip (in
% FIELDTRIP/JULIA/FIELDTRIP) from MATLAB. It is used by FT_PREPROC_DISPATCH and by
% the test tools in SPECEST/JULIA, not by the user. The Julia session is embedded in MATLAB with Mex.jl, it is started
% at the first call and kept alive for the rest of the MATLAB session.
%
% Use as
%   [ok, msg] = ft_julia_call()
% to start Julia if that has not happened yet and to check whether it is available,
% where ok is true or false and msg describes the reason in case of false, and as
%   out = ft_julia_call(fname, args, options)
% where
%   fname   = string, name of the FT_<MODULE>_xxx function, e.g. 'ft_preproc_rectify'
%   args    = cell-array with the required input arguments
%   options = cell-array with the optional input arguments as key-value pairs (default = {})
% The function FieldTrip.<Module>.xxx (e.g. FieldTrip.Preproc.rectify) is called
% with the options as keyword arguments, and the output is a cell-array with all its
% output arguments. A Julia function that returns multiple outputs returns them in a
% Vector{Any}, which arrives in MATLAB as a cell-array. The warnings that the Julia function gives are given with FT_WARNING.
% Errors in Julia are re-raised as MATLAB errors with the identifier
% 'FieldTrip:preproc:julia'.
%
% The functions are called through FieldTrip.mexcall, which catches errors in
% Julia and returns them as a message. A Julia exception must not reach Mex.jl, since
% its conversion into a MATLAB exception leaves mxArrays behind that are freed twice,
% which crashes MATLAB at a later call. For the same reason the Julia code that is
% evaluated at the start catches its own errors.
%
% The dependencies of the Julia package have to be installed once, see
% JULIA/README.md.
%
% See also FT_PREPROC_DISPATCH

persistent state
if isempty(state)
  state = struct('ok', [], 'msg', '', 'nthreads', []);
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
  options = {};
end

if ~state.ok
  error('FieldTrip:preproc:julia', 'Julia is not available: %s', state.msg);
end

% BLAS in Julia uses as many threads as MATLAB (see julia_start)
nthreads = maxNumCompThreads;
if ~isequal(nthreads, state.nthreads)
  jl.eval(sprintf('FieldTrip.setthreads(%d)', nthreads));
  state.nthreads = nthreads;
end

% ft_preproc_rectify is FieldTrip.Preproc.rectify
tok = regexp(fname, '^ft_([a-z]+)_(\w+)$', 'tokens', 'once');
if isempty(tok)
  error('FieldTrip:preproc:julia', 'cannot determine the Julia function for %s', fname);
end
jmod  = [upper(tok{1}(1)) tok{1}(2:end)];
jname = tok{2};
jfun  = ['FieldTrip.' jmod '.' jname];
status = jl.call('FieldTrip.mexcall', jmod, jname, args, options);

% the warnings, as identifier and message pairs
warnings = status{3};
for i=1:numel(warnings)
  if isempty(warnings{i}{1})
    ft_warning('%s', warnings{i}{2});
  else
    ft_warning(warnings{i}{1}, '%s', warnings{i}{2});
  end
end

if ~status{1}
  error('FieldTrip:preproc:julia', 'error in the Julia function %s: %s', jfun, strtrim(status{2}));
end
result = status{2};
if ~iscell(result)
  % a single output
  result = {result};
end
varargout = {result};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ok, msg] = julia_start()
ok  = false;
msg = '';
if ~any(exist('jl') == [2 3 8])
  msg = sprintf('the Mex.jl function ''jl'' is not on the MATLAB path (exist=%d, which=''%s'')', exist('jl'), which('jl'));
  return
end
% the package is in fieldtrip/julia/FieldTrip; there are copies of this file in several
% folders (see .github/scripts/synchronize-private.py), so it is found from ft_defaults
pkgdir = fullfile(fileparts(which('ft_defaults')), 'julia', 'FieldTrip');
if ~exist(fullfile(pkgdir, 'Project.toml'), 'file')
  msg = sprintf('the Julia package is not found in %s', pkgdir);
  return
end
% Julia is started in this MATLAB process at the first jl.eval below, with one thread
% and no interactive thread, also if the user has set JULIA_NUM_THREADS (e.g. for Julia
% outside MATLAB). Mex.jl starts Julia without its signal handlers, which Julia needs for
% the garbage collector to stop other threads (a safepoint is a memory page that is made
% unreadable): with more threads MATLAB crashes (bus error) when the garbage collector
% runs while Julia code runs in parallel. An idle interactive thread (started by default
% since Julia 1.12) crashes MATLAB at exit in the same way. Multithreading is therefore
% limited to BLAS, which has its own threads, see FieldTrip.setthreads.
setenv('JULIA_NUM_THREADS', '1,0');
% the Julia code returns an empty string on success, or the error message
code = [ ...
  'try; ' ...
  '@eval Main import Pkg; ' ...
  sprintf('@eval Main Pkg.activate("%s"; io=devnull); ', strrep(pkgdir, '\', '/')) ...
  '@eval Main using FieldTrip; ' ...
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
  msg = sprintf('could not load the Julia package FieldTrip (has julia/setup.jl been run, and do Mex.jl and MATLAB.jl match, see julia/README.md?): %s', strtrim(err));
end
