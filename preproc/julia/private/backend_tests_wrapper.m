function [data] = ft_preprocessing(cfg, varargin)

% This file is copied by BACKEND_TESTS as ft_preprocessing.m into a temporary folder
% on the front of the path, next to ft_preprocessing_ml.m and ft_preprocessing_jl.m
% (copies of FT_PREPROCESSING with the MATLAB and the Julia backend as the default).
% It calls both with the same input, records the comparison in the global variable
% backend_tests_state, and returns the output of the copy that corresponds to
% backend_tests_state.mode ('matlab' or 'julia'). An error of that copy is rethrown.
% It is not meant to be called in any other way.

global backend_tests_state
s = backend_tests_state;

errml = ''; errjl = '';
dataml = []; datajl = [];
try
  dataml = ft_preprocessing_ml(cfg, varargin{:});
catch e
  errml = e;
end
try
  datajl = ft_preprocessing_jl(cfg, varargin{:});
catch e
  errjl = e;
end

reldiff = nan;
if isempty(errml) && isempty(errjl)
  reldiff = compare(dataml, datajl);
end
c.test     = s.test;
c.mode     = s.mode;
c.options  = options(cfg);
c.errml    = msg(errml);
c.errjl    = msg(errjl);
c.reldiff  = reldiff;
c.mismatch = isempty(errml)~=isempty(errjl) || reldiff > s.tol;
backend_tests_state.call(end+1) = c;

if strcmp(s.mode, 'julia')
  if ~isempty(errjl), rethrow(errjl); end
  data = datajl;
else
  if ~isempty(errml), rethrow(errml); end
  data = dataml;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function m = msg(e)
if isempty(e), m = ''; else, m = e.message; end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function d = compare(a, b)
% the largest difference over the trials relative to the largest absolute value of
% the MATLAB output; inf for a difference in size, NaNs, time or labels
d = nan;
if ~isstruct(a) || ~isfield(a, 'trial')
  return
end
if ~iscell(a.trial)
  % e.g. timelock data, where trial is a numeric array
  a.trial = {a.trial};
  b.trial = {b.trial};
end
if ~isequal(a.label, b.label) || numel(a.trial)~=numel(b.trial) || ...
    (isfield(a, 'time') && ~isequaln(a.time, b.time))
  d = inf;
  return
end
d = 0;
scale = 0;
for i=1:numel(a.trial)
  x = a.trial{i}; y = b.trial{i};
  if ~isequal(size(x), size(y)) || ~strcmp(class(x), class(y)) || ~isequal(isnan(x), isnan(y))
    d = inf;
    return
  end
  sel = isfinite(x);
  if any(sel(:))
    scale = max(scale, max(abs(double(x(sel)))));
    d = max(d, max(abs(double(x(sel)) - double(y(sel)))));
  end
end
if scale>0
  d = d / scale;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function o = options(cfg)
% the preprocessing options that are active, with the filter type where it applies
o = {};
for f = {'lpfilter', 'hpfilter', 'bpfilter', 'bsfilter'}
  if isfield(cfg, f{1}) && istrue(cfg.(f{1}))
    t = 'but';
    if isfield(cfg, [f{1}(1:2) 'filttype']) && ~isempty(cfg.([f{1}(1:2) 'filttype']))
      t = cfg.([f{1}(1:2) 'filttype']);
    end
    o{end+1} = [f{1} ':' t]; %#ok<AGROW>
  end
end
for f = {'dftfilter', 'medianfilter', 'demean', 'detrend', 'polyremoval', 'reref', 'derivative', 'rectify', 'absdiff', 'standardize'}
  if isfield(cfg, f{1}) && istrue(cfg.(f{1}))
    o{end+1} = f{1}; %#ok<AGROW>
  end
end
if isfield(cfg, 'hilbert') && ~isempty(cfg.hilbert) && ~any(strcmp(cfg.hilbert, {'no'}))
  o{end+1} = 'hilbert';
end
if isfield(cfg, 'denoise') && ~isempty(cfg.denoise)
  o{end+1} = 'denoise';
end
if isfield(cfg, 'padding') && ~isempty(cfg.padding) && cfg.padding>0
  o{end+1} = 'padding';
end
if isempty(o)
  o = {'none'};
end

function t = istrue(x)
t = (ischar(x) && any(strcmpi(x, {'yes', 'on', 'true'}))) || (~ischar(x) && ~isempty(x) && isscalar(x) && x);
