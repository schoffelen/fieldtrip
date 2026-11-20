function make_reference(varargin)

% MAKE_REFERENCE runs the test cases defined in PREPROC_CASES through the original
% MATLAB implementation of the FT_PREPROC_xxx functions, and stores the output as
% reference for the comparison with other implementations (e.g. the Julia backend).
%
% Use as
%   make_reference('signal', 'compat')
%   make_reference('signal', 'matlab')
% where the signal option specifies which implementation of the signal processing
% functions (butter, filtfilt, fir1, firls, hilbert, resample, downsample) is used:
%   'compat'  the drop-in replacements in fieldtrip/external/signal (default)
%   'matlab'  the functions from the MATLAB Signal Processing Toolbox
%
% Additional options are to be specified as key-value pairs
%   functions  cell-array with function names, default is all, see PREPROC_CASES
%   outputdir  string, default is the folder 'reference/<signal>' next to this file
%   mode       'write' (default) or 'verify'. In verify mode the cases are run again
%              and compared with the existing reference files, nothing is written.
%              Use this to check that the reference is reproducible.
%
% One file is written per function, named <function>.mat, containing
%   labels   cell-array with the case labels
%   output   cell-array, per case a cell-array with the output arguments
%   errors   cell-array, per case the error message (empty if there was no error)
%   meta     structure with information about the system that generated the data
%
% See also PREPROC_CASES

signal    = 'compat';
functions = [];
outputdir = [];
mode      = 'write';
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'signal',    signal    = varargin{i+1};
    case 'functions', functions = varargin{i+1};
    case 'outputdir', outputdir = varargin{i+1};
    case 'mode',      mode      = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end
assert(ismember(signal, {'compat', 'matlab'}), 'signal should be ''compat'' or ''matlab''');
assert(ismember(mode, {'write', 'verify'}), 'mode should be ''write'' or ''verify''');

thisfolder = fileparts(mfilename('fullpath'));
ftdir      = fileparts(fileparts(thisfolder)); % this file is in fieldtrip/preproc/julia
assert(exist(fullfile(ftdir, 'ft_defaults.m'), 'file')>0, 'cannot find FieldTrip at %s', ftdir);

if isempty(outputdir)
  outputdir = fullfile(thisfolder, 'reference', signal);
end
if isempty(functions)
  functions = preproc_cases;
end
if strcmp(mode, 'write') && ~exist(outputdir, 'dir')
  mkdir(outputdir);
end

% initialize FieldTrip, with the requested signal processing implementation
addpath(ftdir);
global ft_default
ft_default.toolbox.signal = signal;
ft_defaults
extsignal = fullfile(ftdir, 'external', 'signal');
switch signal
  case 'compat'
    addpath(extsignal); % make sure that this is at the top of the path
  case 'matlab'
    if ~license('test', 'signal_toolbox')
      error('the Signal Processing Toolbox is not available in this MATLAB, cannot make the ''matlab'' reference');
    end
    if contains(path, extsignal)
      rmpath(extsignal);
    end
end

% verify that the requested implementation is the one that will be used
swfunctions = {'butter', 'filtfilt', 'fir1', 'firls', 'hilbert', 'resample', 'downsample'};
implementation = struct();
for i=1:numel(swfunctions)
  w = which(swfunctions{i});
  implementation.(swfunctions{i}) = w;
  incompat = contains(w, extsignal);
  if strcmp(signal, 'compat') && ~incompat
    error('%s does not use the version in external/signal (%s)', swfunctions{i}, w);
  elseif strcmp(signal, 'matlab') && incompat
    error('%s uses the version in external/signal, but the MATLAB version was requested (%s)', swfunctions{i}, w);
  end
end

% the metadata, the date is the only item that is not expected to be reproducible
meta = struct();
meta.matlab_version  = version;
meta.matlab_arch     = computer('arch');
meta.date            = datestr(now, 'yyyy-mm-dd HH:MM:SS');
meta.signal          = signal;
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
  cases = preproc_cases(fname);
  labels = {cases.label};
  output = cell(1, numel(cases));
  errors = cell(1, numel(cases));
  for j=1:numel(cases)
    [output{j}, errors{j}] = runcase(cases(j));
  end
  nerror = sum(~cellfun(@isempty, errors));
  filename = fullfile(outputdir, [fname '.mat']);
  switch mode
    case 'write'
      save(filename, 'labels', 'output', 'errors', 'meta', '-v7');
      fprintf('%-34s %3d cases, %d with an error, written to %s\n', fname, numel(cases), nerror, filename);
    case 'verify'
      ref = load(filename);
      ok  = isequal(ref.labels, labels) && isequaln(ref.output, output) && isequal(ref.errors, errors);
      if ok
        fprintf('%-34s %3d cases, identical to the reference\n', fname, numel(cases));
      else
        nfail = nfail+1;
        fprintf('%-34s DIFFERENT from the reference\n', fname);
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [out, err] = runcase(c)
% run a single case, requesting fewer outputs if the function has fewer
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
