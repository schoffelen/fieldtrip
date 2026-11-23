function [out, err] = preproc_runcase(c, backend)

% PREPROC_RUNCASE runs a single test case from PREPROC_CASES with the specified
% backend, and returns the output arguments in a cell-array. If the function has
% fewer output arguments than requested in the case, fewer are returned. If the
% function errors, the output is empty and err contains the error message.
%
% Use as
%   [out, err] = preproc_runcase(c, backend)
% where backend is 'matlab' (the original MATLAB implementation, default) or 'julia'.
% With the 'julia' backend a fallback to MATLAB (because Julia is not available) is
% treated as an error, and the sequences of calls of the online functions, which are
% not ported, always run with the MATLAB backend.
%
% See also PREPROC_CASES, MAKE_REFERENCE, COMPARE_WITH_REFERENCE

if nargin<2
  backend = 'matlab';
end
if ~any(strcmp(backend, {'matlab', 'julia'}))
  error('the backend ''%s'' is not available', backend);
end
extra = {};
if strcmp(backend, 'julia')
  extra = {'backend', 'julia'};
  % make a silent fallback to MATLAB impossible
  ws = warning('error', 'FieldTrip:preproc:julia');
  cleanup = onCleanup(@() warning(ws));
end

out = {};
err = '';
if ~isempty(c.seq)
  try
    out = c.seq();
  catch e
    err = e.message;
  end
  return
end
for n=c.nout:-1:1
  try
    tmp = cell(1, n);
    [tmp{:}] = feval(c.fname, c.args{:}, extra{:});
    out = tmp;
    err = '';
    return
  catch e
    err = e.message;
  end
end
