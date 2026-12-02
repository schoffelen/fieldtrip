function result = parity_report(varargin)

% PARITY_REPORT runs all test cases of the ported FT_PREPROC_xxx functions (see
% PREPROC_CASES) with the Julia backend, compares every output with the reference data
% of the original MATLAB implementation (see MAKE_REFERENCE), and prints a summary
% per function. It also checks that the MATLAB originals still reproduce the stored
% reference, i.e. that the reference is not stale.
%
% Use as
%   result = parity_report(...)
% with the options specified as key-value pairs
%   signal      cell-array with the reference sets, default = {'compat', 'matlab'}
%   functions   cell-array with function names, default = all ported functions
%   outputfile  string, name of a tab-separated text file with one line per output of
%               every case (default = '', no file)
%   labels      string, regular expression: only the cases with a matching label are run
%               (default = all), e.g. '^edge_' or '^(?!edge_opt_resample)'
%
% The output is a structure array with one element per output of every case (or per
% case if it errors) and the fields signal, fname, label, out, absdiff, reldiff,
% group, note, err and referr. The relative difference is the maximum absolute
% difference divided by the maximum absolute value of the reference. Differences in
% the NaN pattern, class or size are reported in the note.
%
% The cases are grouped as 'single' (single precision), 'but4' (4th order Butterworth
% filters), 'unstable' (10th order Butterworth filters that are unstable in the
% transfer-function form), 'decimate' (resample with decimate), 'unscaled'
% (polyremoval of order 2-4 without the standardized time axis) and 'regular' (all
% other cases); these groups have known, larger, differences.
%
% The Julia backend has to be available (Mex.jl on the path), and the signal sets are
% selected by adding or removing fieldtrip/external/signal on the path; the path is
% restored afterwards. For the 'matlab' set the Signal Processing Toolbox is needed.
%
% See also PREPROC_CASES, MAKE_REFERENCE, COMPARE_WITH_REFERENCE, PREPROC_RUNCASE

signal     = {'compat', 'matlab'};
functions  = {};
outputfile = '';
labels     = '';
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'signal',     signal     = varargin{i+1};
    case 'functions',  functions  = varargin{i+1};
    case 'outputfile', outputfile = varargin{i+1};
    case 'labels',     labels     = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end
if ischar(signal), signal = {signal}; end
if ischar(functions), functions = {functions}; end

thisfolder = fileparts(mfilename('fullpath'));
ftdir      = fileparts(fileparts(thisfolder)); % this file is in fieldtrip/preproc/julia
extsignal  = fullfile(ftdir, 'external', 'signal');
if isempty(functions)
  % the online functions are not ported
  functions = preproc_cases;
  functions = functions(~contains(functions, 'online'));
end

oldpath = path;
restore = onCleanup(@() path(oldpath));
ws = warning('off', 'all');
restorews = onCleanup(@() warning(ws));
try, ft_warning off; end
try, ft_notice off;  end
try, ft_info off;    end

result = struct('signal', {}, 'fname', {}, 'label', {}, 'out', {}, 'absdiff', {}, 'reldiff', {}, 'group', {}, 'note', {}, 'err', {}, 'referr', {});
for s=1:numel(signal)
  switch signal{s}
    case 'compat'
      addpath(extsignal);
    case 'matlab'
      if contains(path, extsignal)
        rmpath(extsignal);
      end
    otherwise
      error('unknown signal set ''%s''', signal{s});
  end
  fprintf('===== %s, butter: %s\n', signal{s}, which('butter'));
  for i=1:numel(functions)
    fname = functions{i};
    ref   = load(fullfile(thisfolder, 'reference', signal{s}, [fname '.mat']));
    cases = preproc_cases(fname);
    assert(isequal({cases.label}, ref.labels), '%s: the reference data is out of date', fname);
    stale = {};
    for j=1:numel(cases)
      if ~isempty(labels) && isempty(regexp(cases(j).label, labels, 'once', 'emptymatch'))
        continue
      end
      [mout, merr] = preproc_runcase(cases(j), 'matlab');
      if ~(isequaln(mout, ref.output{j}) && isequal(merr, ref.errors{j}))
        stale{end+1} = cases(j).label; %#ok<AGROW>
      end
      [out, err] = preproc_runcase(cases(j), 'julia');
      r = struct('signal', signal{s}, 'fname', fname, 'label', cases(j).label, 'out', 0, 'absdiff', nan, 'reldiff', nan, ...
        'group', casegroup(fname, cases(j).label), 'note', '', 'err', err, 'referr', ref.errors{j});
      if ~isempty(err) || ~isempty(ref.errors{j})
        if isempty(err)~=isempty(ref.errors{j})
          r.note = 'error status differs';
        end
        result(end+1) = r; %#ok<AGROW>
        continue
      end
      if numel(out)~=numel(ref.output{j})
        r.absdiff = inf; r.reldiff = inf;
        r.note = sprintf('%d outputs, expected %d', numel(out), numel(ref.output{j}));
        result(end+1) = r; %#ok<AGROW>
      end
      for k=1:min(numel(out), numel(ref.output{j}))
        [r.absdiff, r.reldiff, r.note] = maxdiff(out{k}, ref.output{j}{k});
        r.out = k;
        result(end+1) = r; %#ok<AGROW>
      end
    end
    if isempty(stale)
      fprintf('%-30s %3d cases\n', fname, numel(cases));
    else
      fprintf('%-30s %3d cases, STALE reference for %s\n', fname, numel(cases), strjoin(stale, ', '));
    end
  end
end

% summary per function: the largest relative difference per group, over the signal sets
fprintf('\n%-28s %5s %8s', 'function', 'cases', 'errors');
groups = {'regular', 'single', 'but4', 'unstable', 'decimate', 'unscaled'};
fprintf(' %9s', groups{:});
fprintf('\n');
for i=1:numel(functions)
  sel = strcmp({result.fname}, functions{i});
  r   = result(sel);
  ncase = numel(unique({r.label}));
  nerr  = numel(unique({r([r.out]==0).label}));
  fprintf('%-28s %5d %8d', functions{i}, ncase, nerr);
  for g=1:numel(groups)
    rel = [r(strcmp({r.group}, groups{g}) & [r.out]>0).reldiff];
    if isempty(rel)
      fprintf(' %9s', '');
    else
      fprintf(' %9.1e', max(rel));
    end
  end
  fprintf('\n');
end
notes = result(~cellfun(@isempty, {result.note}));
for i=1:numel(notes)
  fprintf('NOTE %s %s %s output %d: %s\n', notes(i).signal, notes(i).fname, notes(i).label, notes(i).out, notes(i).note);
end
fprintf('%d outputs, %.0f%% identical to the reference, %d with a note\n', sum([result.out]>0), 100*mean([result([result.out]>0).absdiff]==0), numel(notes));

if ~isempty(outputfile)
  fid = fopen(outputfile, 'w');
  fprintf(fid, 'signal\tfname\tlabel\tout\tabsdiff\treldiff\tgroup\tnote\terr\treferr\n');
  for i=1:numel(result)
    fprintf(fid, '%s\t%s\t%s\t%d\t%.3g\t%.3g\t%s\t%s\t%s\t%s\n', result(i).signal, result(i).fname, result(i).label, result(i).out, ...
      result(i).absdiff, result(i).reldiff, result(i).group, result(i).note, oneline(result(i).err), oneline(result(i).referr));
  end
  fclose(fid);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function g = casegroup(fname, label)
% the groups of cases with known, larger, differences
if contains(label, 'single')
  g = 'single';
elseif contains(label, 'unstable')
  g = 'unstable';
elseif ~isempty(regexp(label, '^but.*order4$', 'once'))
  g = 'but4';
elseif strcmp(fname, 'ft_preproc_resample') && startsWith(label, 'decimate')
  g = 'decimate';
elseif strcmp(fname, 'ft_preproc_polyremoval') && ~isempty(regexp(label, '^order[234]_beg', 'once')) && ~contains(label, 'flag')
  g = 'unscaled';
else
  g = 'regular';
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function s = oneline(s)
s = strrep(s, newline, ' ');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [da, dr, note] = maxdiff(a, b)
% the maximum absolute difference, and that relative to the maximum of abs(b);
% differences in class, size or NaN pattern are reported in the note
da = 0; dr = 0; note = '';
if ~strcmp(class(a), class(b))
  da = inf; dr = inf; note = sprintf('class %s, expected %s', class(a), class(b));
elseif isstruct(a) || iscell(a)
  if isstruct(a)
    if ~isequal(sort(fieldnames(a)), sort(fieldnames(b)))
      da = inf; dr = inf; note = 'different fields';
      return
    end
    b = orderfields(b, a);
    a = struct2cell(a(:)); b = struct2cell(b(:));
  end
  if ~isequal(size(a), size(b))
    da = inf; dr = inf; note = 'different size';
    return
  end
  for i=1:numel(a)
    [x, y, n] = maxdiff(a{i}, b{i});
    da = max(da, x); dr = max(dr, y);
    if ~isempty(n), note = n; end
  end
elseif isnumeric(a) || islogical(a)
  if ~isequal(size(a), size(b))
    da = inf; dr = inf; note = sprintf('size [%s], expected [%s]', num2str(size(a)), num2str(size(b)));
  else
    a = double(a); b = double(b);
    if ~isequal(isnan(a), isnan(b))
      note = sprintf('NaN pattern differs (%d vs %d NaNs)', nnz(isnan(a)), nnz(isnan(b)));
    end
    same = (a==b) | (isnan(a) & isnan(b));
    d = abs(a(~same) - b(~same));
    d = d(~isnan(d));
    if ~isempty(d)
      da = max(d);
      dr = da / max(abs(b(isfinite(b))));
    end
  end
elseif ~isequaln(a, b)
  da = inf; dr = inf; note = 'not equal';
end
