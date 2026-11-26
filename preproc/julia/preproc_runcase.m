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
      % the backend can only be combined with optional arguments as key-value pairs
      args = keyvalargs(c.fname, args);
    end
    [tmp{:}] = feval(c.fname, args{:}, extra{:});
    out = tmp;
    err = '';
    return
  catch e
    err = e.message;
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function args = keyvalargs(fname, args)
% convert the optional input arguments that are given as positional arguments into
% key-value pairs, with the names in the list of the gateway function
npos = -nargin(fname) - 1;  % the number of required arguments, before varargin
if numel(args)<=npos
  % some of these can be optional, e.g. Fl of ft_preproc_dftfilter
  args(end+1:npos) = {[]};
  return
end
tok  = regexp(fileread(which(fname)), '\nlist\s*=\s*\{([^}]*)\}', 'tokens', 'once');
list = regexp(tok{1}, '''(\w+)''', 'tokens');
list = [list{:}];
opt  = args(npos+1:end);
keys = opt(1:2:end);
if mod(numel(opt), 2)==0 && all(cellfun(@ischar, keys)) && all(ismember(keys, list))
  % these are already key-value pairs
  return
elseif numel(opt)<=numel(list)
  opt = reshape([list(1:numel(opt)); opt], 1, []);
end
args = [args(1:npos) opt];
