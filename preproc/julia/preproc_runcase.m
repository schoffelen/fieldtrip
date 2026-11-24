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
if ~isempty(c.fname)
  % the original in preproc/matlab must not shadow the gateway, otherwise the backend
  % option would be ignored or rejected and the wrong code would be tested
  [~, folder] = fileparts(fileparts(which(c.fname)));
  if strcmp(folder, 'matlab')
    error('%s resolves to the original in preproc/matlab, which shadows the gateway; is preproc/matlab on the path or the current folder?', c.fname);
  end
end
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
    args = c.args;
    if ~isempty(extra)
      % the key-value pair is only recognised after all positional arguments
      npos = -nargin(c.fname) - 1;
      args(end+1:npos) = {[]};
    end
    [tmp{:}] = feval(c.fname, args{:}, extra{:});
    out = tmp;
    err = '';
    return
  catch e
    err = e.message;
  end
end
