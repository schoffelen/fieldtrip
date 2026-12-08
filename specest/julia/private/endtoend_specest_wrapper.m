function varargout = endtoend_specest_wrapper(command, varargin)

% ENDTOEND_SPECEST_WRAPPER is used by ENDTOEND_SPECEST, which copies it into a temporary
% folder on the path, together with renamed copies of the original FT_SPECEST_xxx
% functions (orig_ft_specest_xxx) and small functions named FT_SPECEST_xxx that call
% this function. FT_FREQANALYSIS thereby calls this function instead of the original.
%
% Use as
%   endtoend_specest_wrapper('setmode', mode)
% where mode is 'matlab' (call the original), 'julia' (call FieldTrip.Specest through
% FT_JULIA_CALL) or 'both' (call both, compare their outputs, log the result, and
% return the output of the original), and
%   log = endtoend_specest_wrapper('getlog')
%   endtoend_specest_wrapper('resetlog')
% to get or clear the log of the comparisons per call (mode 'both'), and
%   [out1, out2, ...] = endtoend_specest_wrapper('call', fname, nout, args)
% from the functions named FT_SPECEST_xxx.
%
% See also ENDTOEND_SPECEST

persistent mode log
if isempty(mode)
  mode = 'matlab';
end
if isempty(log)
  log = struct('fname', {}, 'errml', {}, 'errjl', {}, 'reldiff', {});
end

switch command
  case 'setmode'
    mode = varargin{1};
    return
  case 'getlog'
    varargout = {log};
    return
  case 'resetlog'
    log = [];
    return
  case 'call'
    [fname, nout, args] = deal(varargin{:});
  otherwise
    error('unknown command ''%s''', command);
end

switch mode
  case 'matlab'
    varargout = cell(1, nout);
    [varargout{:}] = feval(['orig_' fname], args{:});

  case 'julia'
    varargout = julia(fname, nout, args);

  case 'both'
    outml = cell(1, nout);
    errml = '';
    try
      [outml{:}] = feval(['orig_' fname], args{:});
    catch e
      errml = e.message;
    end
    errjl = '';
    try
      outjl = julia(fname, nout, args);
    catch e
      errjl = e.message;
    end
    reldiff = nan;
    if isempty(errml) && isempty(errjl)
      reldiff = 0;
      for i=1:nout
        reldiff = max(reldiff, difference(outml{i}, outjl{i}));
      end
    end
    log(end+1) = struct('fname', fname, 'errml', errml, 'errjl', errjl, 'reldiff', reldiff);
    if ~isempty(errml)
      error(errml);
    end
    varargout = outml;

  otherwise
    error('unknown mode ''%s''', mode);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function out = julia(fname, nout, args)
% the Julia function returns all outputs that the MATLAB function defines for these
% options, the caller may request fewer
result = ft_julia_call(fname, args(1:2), args(3:end));
if numel(result)<nout
  error('the Julia function %s returned %d outputs, %d were requested', fname, numel(result), nout);
end
out = result(1:nout);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function d = difference(a, b)
% the largest difference relative to the largest absolute value of a; inf for a
% difference in size or in the NaN pattern
if ~(isnumeric(a) || islogical(a)) || ~(isnumeric(b) || islogical(b))
  d = 0;
  if ~isequaln(a, b)
    d = inf;
  end
  return
end
if ~isequal(size(a), size(b)) || ~isequal(isnan(a), isnan(b))
  d = inf;
  return
end
sel = isfinite(a) & isfinite(b);
d = 0;
if any(sel(:))
  d = max(abs(double(a(sel)) - double(b(sel))));
  scale = max(abs(double(a(sel))));
  if scale>0
    d = d / scale;
  end
end
