function [out, err] = specest_runcase(c, backend)

% SPECEST_RUNCASE runs a single test case from SPECEST_CASES with the specified
% backend, and returns the output arguments in a cell-array. If the function has
% fewer output arguments than requested in the case, fewer are returned. If the
% function errors, the output is empty and err contains the error message.
%
% Use as
%   [out, err] = specest_runcase(c, backend)
% where backend is
%   'matlab'  the original MATLAB implementation in fieldtrip/specest (default)
%   'julia'   the Julia implementation, FieldTrip.Specest.xxx, called through
%             FT_JULIA_CALL; this does not fall back to MATLAB
%
% With the 'matlab' backend the persistent variables of the function (in which
% ft_specest_mtmfft and ft_specest_mtmconvol keep the tapers of the previous call) are
% cleared first, so that every case is computed from scratch.
%
% See also SPECEST_CASES, SPECEST_MAKE_REFERENCE, SPECEST_COMPARE_REFERENCE

if nargin<2
  backend = 'matlab';
end

out = {};
err = '';
switch backend
  case 'matlab'
    clear(c.fname);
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

  case 'julia'
    % the Julia function returns all its outputs, as many as the MATLAB function can
    % give for these options
    try
      result = ft_julia_call(c.fname, c.args(1:2), c.args(3:end));
      out = result(1:min(c.nout, numel(result)));
    catch e
      err = e.message;
    end

  otherwise
    error('the backend ''%s'' is not available', backend);
end
