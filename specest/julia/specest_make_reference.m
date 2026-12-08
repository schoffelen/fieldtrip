function specest_make_reference(varargin)

% SPECEST_MAKE_REFERENCE runs the test cases defined in SPECEST_CASES through the
% original MATLAB implementation of the FT_SPECEST_xxx functions, and stores the
% output as reference for the comparison with the Julia implementation.
%
% Use as
%   specest_make_reference(...)
% with the options specified as key-value pairs
%   functions  cell-array with function names, default is all, see SPECEST_CASES
%   outputdir  string, default is the folder 'reference/matlab' next to this file
%   mode       'write' (default) or 'verify'. In verify mode the cases are run again
%              and compared with the existing reference files, nothing is written.
%              Use this to check that the reference is reproducible.
%
% The reference is made with the Signal Processing Toolbox, which has to be available:
% DPSS is only in the toolbox (the replacement in fieldtrip/external/signal/dpss_hack
% interpolates precomputed tapers and sets the eigenvalues to 1), and WINDOW, the
% window functions, and the filter functions that FT_SPECEST_HILBERT uses (BUTTER,
% FILTFILT, FIR1, FIRLS, HILBERT) and RESAMPLE (FT_SPECEST_IRASA) are taken from the
% toolbox as well.
%
% One file is written per function, named <function>.mat, containing
%   labels   cell-array with the case labels
%   output   cell-array, per case a cell-array with the output arguments
%   errors   cell-array, per case the error message (empty if there was no error)
%   meta     structure with information about the system that generated the data
%
% See also SPECEST_CASES, SPECEST_RUNCASE, SPECEST_COMPARE_REFERENCE

functions = [];
outputdir = [];
mode      = 'write';
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'functions', functions = varargin{i+1};
    case 'outputdir', outputdir = varargin{i+1};
    case 'mode',      mode      = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end
assert(ismember(mode, {'write', 'verify'}), 'mode should be ''write'' or ''verify''');

thisfolder = fileparts(mfilename('fullpath'));
ftdir      = fileparts(fileparts(thisfolder)); % this file is in fieldtrip/specest/julia
assert(exist(fullfile(ftdir, 'ft_defaults.m'), 'file')>0, 'cannot find FieldTrip at %s', ftdir);

if isempty(outputdir)
  outputdir = fullfile(thisfolder, 'reference', 'matlab');
end
if isempty(functions)
  functions = specest_cases;
end
if strcmp(mode, 'write') && ~exist(outputdir, 'dir')
  mkdir(outputdir);
end

% initialize FieldTrip with the Signal Processing Toolbox
if ~license('test', 'signal_toolbox')
  error('the Signal Processing Toolbox is not available in this MATLAB, cannot make the reference');
end
addpath(ftdir);
global ft_default
ft_default.toolbox.signal = 'matlab';
ft_defaults
extsignal = fullfile(ftdir, 'external', 'signal');
p = strsplit(path, pathsep);
p = p(startsWith(p, extsignal));
if ~isempty(p)
  rmpath(p{:});
end

% verify that the toolbox versions are used
swfunctions = {'dpss', 'window', 'hanning', 'hamming', 'blackmanharris', 'tukeywin', 'kaiser', 'butter', 'filtfilt', 'fir1', 'firls', 'hilbert', 'resample'};
implementation = struct();
for i=1:numel(swfunctions)
  w = which(swfunctions{i});
  implementation.(swfunctions{i}) = w;
  if isempty(w) || contains(w, extsignal)
    error('%s is not the version of the Signal Processing Toolbox (%s)', swfunctions{i}, w);
  end
end

% the metadata, the date is the only item that is not expected to be reproducible
meta = struct();
meta.matlab_version  = version;
meta.matlab_arch     = computer('arch');
meta.date            = datestr(now, 'yyyy-mm-dd HH:MM:SS');
meta.signal          = 'matlab';
meta.implementation  = implementation;
meta.ft_commit       = '';
try
  [status, result] = system(sprintf('git -C "%s" rev-parse HEAD', ftdir));
  if status==0
    meta.ft_commit = strtrim(result);
  end
end

% there is a lot of output from the FieldTrip functions that is not relevant here
try, ft_warning off; end
try, ft_notice off;  end
try, ft_info off;    end

nfail = 0;
for i=1:numel(functions)
  fname = functions{i};
  cases = specest_cases(fname);
  labels = {cases.label};
  output = cell(1, numel(cases));
  errors = cell(1, numel(cases));
  for j=1:numel(cases)
    [output{j}, errors{j}] = specest_runcase(cases(j), 'matlab');
  end
  nerror = sum(~cellfun(@isempty, errors));
  filename = fullfile(outputdir, [fname '.mat']);
  switch mode
    case 'write'
      save(filename, 'labels', 'output', 'errors', 'meta', '-v7');
      fprintf('%-24s %3d cases, %d with an error, written to %s\n', fname, numel(cases), nerror, filename);
    case 'verify'
      ref = load(filename);
      ok  = isequal(ref.labels, labels) && isequaln(ref.output, output) && isequal(ref.errors, errors);
      if ok
        fprintf('%-24s %3d cases, identical to the reference\n', fname, numel(cases));
      else
        nfail = nfail+1;
        fprintf('%-24s DIFFERENT from the reference\n', fname);
        if isequal(ref.labels, labels)
          for j=find(~cellfun(@(a,b) isequaln(a,b), ref.output, output) | ~cellfun(@isequal, ref.errors, errors))
            fprintf('    case %s differs\n', labels{j});
          end
        end
      end
  end
end

if strcmp(mode, 'verify')
  if nfail==0
    fprintf('all reference files are reproducible\n');
  else
    fprintf('%d out of %d functions are not reproducible\n', nfail, numel(functions));
  end
end
