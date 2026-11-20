function [out, err] = preproc_runcase(c, backend)

% PREPROC_RUNCASE runs a single test case from PREPROC_CASES with the specified
% backend, and returns the output arguments in a cell-array. If the function has
% fewer output arguments than requested in the case, fewer are returned. If the
% function errors, the output is empty and err contains the error message.
%
% Use as
%   [out, err] = preproc_runcase(c, backend)
% where backend is 'matlab' (the original MATLAB implementation, which is the
% only one available for now).
%
% See also PREPROC_CASES, MAKE_REFERENCE, COMPARE_WITH_REFERENCE

if nargin<2
  backend = 'matlab';
end
if ~strcmp(backend, 'matlab')
  error('the backend ''%s'' is not available', backend);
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
    [tmp{:}] = feval(c.fname, c.args{:});
    out = tmp;
    err = '';
    return
  catch e
    err = e.message;
  end
end
