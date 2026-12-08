function specest_compare_reference(testCase, fname, varargin)

% SPECEST_COMPARE_REFERENCE runs the test cases of a FT_SPECEST_xxx function (see
% SPECEST_CASES) and compares all output arguments with the reference, i.e. with the
% output of the original MATLAB implementation (see SPECEST_MAKE_REFERENCE). If the
% reference data does not exist yet on this system, it is generated first.
%
% Use as
%   specest_compare_reference(testCase, fname, ...)
% where testCase is the test case of the MATLAB unit test framework, or empty if the
% test is run from the command line (in which case problems result in an error),
% and fname is the name of the function, e.g. 'ft_specest_mtmfft'.
%
% Additional options can be specified as key-value pairs
%   backend  string, 'matlab' (default) or 'julia', which implementation to test
%   abstol   scalar, absolute tolerance (default = 0)
%   reltol   scalar, relative tolerance (default = 0)
%   labels   string, regular expression: only the cases with a matching label are run
%            (default = all), e.g. '^dpss' or '^(?!edge_)'. This is used to give
%            different tolerances to different cases.
%   report   boolean, if true the maximum difference with the reference is printed for
%            every output of every case, and nothing is checked (default = false). The
%            relative difference is the maximum absolute difference divided by the
%            maximum absolute value of the reference. Use it to choose the tolerances.
%   expecterror  string, if given the selected cases have to give an error that contains
%            this text, irrespective of the reference; this is used for the documented
%            cases where the backend deliberately does not support the input
%            (default = '')
% An element is accepted if abs(actual-expected) <= abstol + reltol*abs(expected). With
% both tolerances equal to 0 the output has to be identical to the reference.
%
% The reference is made with the Signal Processing Toolbox. With the 'matlab' backend
% fieldtrip/external/signal is therefore removed from the path during the comparison (its
% window functions, e.g. tukeywin and kaiser, differ slightly from those of the toolbox).
%
% See also SPECEST_CASES, SPECEST_MAKE_REFERENCE, SPECEST_RUNCASE

backend = 'matlab';
abstol  = 0;
reltol  = 0;
report  = false;
labels  = '';
expecterror = '';
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'backend', backend = varargin{i+1};
    case 'abstol',  abstol  = varargin{i+1};
    case 'reltol',  reltol  = varargin{i+1};
    case 'report',  report  = varargin{i+1};
    case 'labels',  labels  = varargin{i+1};
    case 'expecterror', expecterror = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end

thisfolder = fileparts(mfilename('fullpath'));

% generate the reference data on this system if it is not there yet
reffile = fullfile(thisfolder, 'reference', 'matlab', [fname '.mat']);
if ~exist(reffile, 'file')
  fprintf('generating the reference data for %s\n', fname);
  specest_make_reference('functions', {fname});
end
ref   = load(reffile);
cases = specest_cases(fname);

if strcmp(backend, 'matlab')
  % the reference is made with the window functions of the Signal Processing Toolbox,
  % which the versions in fieldtrip/external/signal shadow if they are on the path
  oldpath = path;
  restore = onCleanup(@() path(oldpath));
  extsignal = fullfile(fileparts(which('ft_defaults')), 'external', 'signal');
  p = strsplit(path, pathsep);
  p = p(startsWith(p, extsignal));
  if ~isempty(p)
    rmpath(p{:});
  end
end

check(testCase, isequal({cases.label}, ref.labels), ...
  sprintf('%s: the reference data is out of date, remove %s and run again', fname, fileparts(reffile)));
if ~isequal({cases.label}, ref.labels)
  return
end

for i=1:numel(cases)
  if ~isempty(labels) && isempty(regexp(cases(i).label, labels, 'once', 'emptymatch'))
    continue
  end
  where = sprintf('%s, case ''%s''', fname, cases(i).label);
  [out, err] = specest_runcase(cases(i), backend);

  if ~isempty(expecterror)
    check(testCase, contains(err, expecterror), ...
      sprintf('%s: expected an error with ''%s'', got ''%s''', where, expecterror, err));
    continue
  end

  if report
    if ~isempty(err) || ~isempty(ref.errors{i})
      fprintf('%-45s error: ''%s'' (reference: ''%s'')\n', where, err, ref.errors{i});
    else
      for k=1:min(numel(out), numel(ref.output{i}))
        [da, dr, note] = maxdiff(out{k}, ref.output{i}{k});
        fprintf('%-45s output %d: max abs diff %9.3g, relative %9.3g %s\n', where, k, da, dr, note);
      end
    end
    continue
  end

  check(testCase, isempty(err)==isempty(ref.errors{i}), ...
    sprintf('%s: error status differs from the reference (''%s'' vs ''%s'')', where, err, ref.errors{i}));
  if ~isempty(err) || ~isempty(ref.errors{i})
    continue
  end

  check(testCase, numel(out)==numel(ref.output{i}), ...
    sprintf('%s: %d output arguments, expected %d', where, numel(out), numel(ref.output{i})));
  for k=1:min(numel(out), numel(ref.output{i}))
    [ok, msg] = isclose(out{k}, ref.output{i}{k}, abstol, reltol);
    check(testCase, ok, sprintf('%s, output %d: %s', where, k, msg));
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function check(testCase, condition, msg)
if isempty(testCase)
  assert(condition, '%s', msg);
else
  verifyTrue(testCase, logical(condition), msg);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ok, msg] = isclose(a, b, abstol, reltol)
% recursive comparison of numeric arrays, cell-arrays and structures
ok  = true;
msg = '';
if ~strcmp(class(a), class(b))
  ok  = false;
  msg = sprintf('class %s, expected %s', class(a), class(b));
elseif isstruct(a)
  if ~isequal(sort(fieldnames(a)), sort(fieldnames(b))) || ~isequal(size(a), size(b))
    ok  = false;
    msg = 'the structures differ in size or fields';
    return
  end
  fn = fieldnames(a);
  for i=1:numel(a)
    for j=1:numel(fn)
      [ok, msg] = isclose(a(i).(fn{j}), b(i).(fn{j}), abstol, reltol);
      if ~ok
        msg = sprintf('field %s: %s', fn{j}, msg);
        return
      end
    end
  end
elseif iscell(a)
  if ~isequal(size(a), size(b))
    ok  = false;
    msg = 'the cell-arrays differ in size';
    return
  end
  for i=1:numel(a)
    [ok, msg] = isclose(a{i}, b{i}, abstol, reltol);
    if ~ok
      msg = sprintf('element %d: %s', i, msg);
      return
    end
  end
elseif isnumeric(a) || islogical(a)
  if ~isequal(size(a), size(b))
    ok  = false;
    msg = sprintf('size [%s], expected [%s]', num2str(size(a)), num2str(size(b)));
  elseif abstol==0 && reltol==0
    ok = isequaln(a, b);
    if ~ok
      msg = 'not identical to the reference';
    end
  else
    a = double(a);
    b = double(b);
    close = (abs(a-b) <= abstol + reltol*abs(b)) | (isnan(a) & isnan(b)) | (a==b);
    ok = all(close(:));
    if ~ok
      msg = sprintf('maximum absolute difference %g (tolerances: abs %g, rel %g)', max(abs(a(~close)-b(~close))), abstol, reltol);
    end
  end
else
  ok = isequaln(a, b);
  if ~ok
    msg = 'not identical to the reference';
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [da, dr, note] = maxdiff(a, b)
% maximum absolute difference, and that relative to the maximum of abs(b)
da = 0; dr = 0; note = '';
if ~strcmp(class(a), class(b))
  da = inf; dr = inf; note = sprintf('(class %s, expected %s)', class(a), class(b));
elseif isstruct(a) || iscell(a)
  if isstruct(a)
    a = struct2cell(a(:)); b = struct2cell(b(:));
  end
  if ~isequal(size(a), size(b))
    da = inf; dr = inf; note = '(different size)';
    return
  end
  for i=1:numel(a)
    [x, y, n] = maxdiff(a{i}, b{i});
    da = max(da, x); dr = max(dr, y);
    if ~isempty(n), note = n; end
  end
elseif isnumeric(a) || islogical(a)
  if ~isequal(size(a), size(b))
    da = inf; dr = inf; note = '(different size)';
  else
    a = double(a); b = double(b);
    same = (a==b) | (isnan(a) & isnan(b));
    if ~all(same(:))
      d  = abs(a(~same) - b(~same));
      da = max(d);
      dr = da / max(abs(b(~isnan(b))));
    end
  end
elseif ~isequaln(a, b)
  da = inf; dr = inf; note = '(not equal)';
end
