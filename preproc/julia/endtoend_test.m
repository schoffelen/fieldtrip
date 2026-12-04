function result = endtoend_test(varargin)

% ENDTOEND_TEST calls FT_PREPROCESSING with many configurations, once with
% cfg.backend = 'matlab' and once with cfg.backend = 'julia', and compares the output
% data structures. The configurations cover the preprocessing options of PREPROC that
% reach a ported FT_PREPROC_xxx function, a few combined pipelines and the padding
% types. The data sources are
%   memory    synthetic data in memory: 16 channels at 1000 Hz, 4 trials of different
%             length, with oscillations, line noise at 50 Hz, a drift and offsets
%   file      synthetic continuous data (16 channels at 1000 Hz, 60 s) written to a
%             temporary file, read in 6 trials of 2 s with padding from the data
%   dataset   a real dataset, read in 5 trials of 2 s with padding from the data (only
%             if the option dataset is given)
%
% Use as
%   result = endtoend_test(...)
% with the options specified as key-value pairs
%   dataset   name of a real dataset, e.g. the FieldTrip tutorial dataset Subject01.ds
%             (default = '', not used)
%   channel   channel selection for the real dataset (default = 'MEG')
%   tol       relative difference above which a call counts as a mismatch (default = 1e-6)
%   names     cell-array with the names of the configurations to run (default = all)
%
% The output is a structure array, one element per configuration and data source,
% with the fields name, source, cfg, errml and errjl (the error message of each
% backend), reldiff (the largest difference over the trials, relative to the largest
% absolute value of the MATLAB output; inf for a difference in size, class, NaNs, time,
% labels, fsample or sampleinfo; NaN if one of them gave an error), mismatch, and timeml
% and timejl (the time of each call, in s; not a benchmark).
%
% The Julia backend has to be available (Mex.jl on the path).
%
% See also BACKEND_TESTS, PARITY_REPORT, STRESS_TEST

dataset = '';
channel = 'MEG';
tol     = 1e-6;
names   = {};
assert(mod(numel(varargin), 2)==0, 'the options should be specified as key-value pairs');
for i=1:2:numel(varargin)
  switch varargin{i}
    case 'dataset', dataset = varargin{i+1};
    case 'channel', channel = varargin{i+1};
    case 'tol',     tol     = varargin{i+1};
    case 'names',   names   = varargin{i+1};
    otherwise
      error('unknown option ''%s''', varargin{i});
  end
end

ws = warning('off', 'all');
restorews = onCleanup(@() warning(ws));
try, ft_notice off; end
try, ft_info off;   end
global ft_default
ft_default.feedback = 'no';

rng(1, 'twister');

% the data sources, each with the cfg fields that select the data
source = struct('name', {}, 'data', {}, 'cfg', {});
data = synthetic(16, 1000, [2000 2500 3001 1500]);
source(end+1) = struct('name', 'memory', 'data', data, 'cfg', struct());

filename = [tempname '.mat'];
cont = synthetic(16, 1000, 60000);
hdr  = struct('Fs', 1000, 'nChans', 16, 'nSamples', 60000, 'nSamplesPre', 0, 'nTrials', 1, 'label', {cont.label});
ft_write_data(filename, cont.trial{1}, 'header', hdr, 'dataformat', 'fcdc_matbin');
cleanup = onCleanup(@() delete(filename, strrep(filename, '.mat', '.bin')));
trl = [(5:9:50)'*1000+1, (5:9:50)'*1000+2000, -500*ones(6,1)];
source(end+1) = struct('name', 'file', 'data', [], 'cfg', struct('dataset', filename, 'trl', trl, 'padding', 4, 'continuous', 'yes'));

if ~isempty(dataset)
  hdr = ft_read_header(dataset);
  n   = round(2*hdr.Fs);
  beg = round((10:10:50)'*hdr.Fs) + 1;
  trl = [beg, beg+n-1, -round(0.5*hdr.Fs)*ones(5,1)];
  source(end+1) = struct('name', 'dataset', 'data', [], 'cfg', struct('dataset', dataset, 'trl', trl, 'padding', 4, 'continuous', 'yes', 'channel', channel));
end

configs = configurations;
if ~isempty(names)
  configs = configs(ismember({configs.name}, names));
end

result = struct('name', {}, 'source', {}, 'cfg', {}, 'errml', {}, 'errjl', {}, 'reldiff', {}, 'mismatch', {}, 'timeml', {}, 'timejl', {});
for s=1:numel(source)
  for c=1:numel(configs)
    cfg = mergestruct(source(s).cfg, configs(c).cfg);
    if strcmp(source(s).name, 'memory') && isfield(cfg, 'padding')
      % padding of data in memory needs a padtype that is not 'data'
      if ~isfield(cfg, 'padtype'), cfg.padtype = 'mirror'; end
    end
    if strcmp(configs(c).name, 'denoise') || strcmp(configs(c).name, 'reref_refchannel') || strcmp(configs(c).name, 'implicitref')
      cfg = fixchannels(cfg, source(s), configs(c).name);
    end
    r = struct('name', configs(c).name, 'source', source(s).name, 'cfg', cfg, 'errml', '', 'errjl', '', 'reldiff', nan, 'mismatch', false, 'timeml', nan, 'timejl', nan);
    [outml, r.errml, r.timeml] = run(cfg, 'matlab', source(s).data);
    [outjl, r.errjl, r.timejl] = run(cfg, 'julia',  source(s).data);
    if isempty(r.errml) && isempty(r.errjl)
      % the phase is compared modulo 2*pi, it can wrap differently near +/- pi
      r.reldiff = compare(outml, outjl, isfield(cfg, 'hilbert') && strcmp(cfg.hilbert, 'angle'));
    end
    r.mismatch = isempty(r.errml)~=isempty(r.errjl) || r.reldiff > tol;
    result(end+1) = r; %#ok<AGROW>
    status = 'ok';
    if ~isempty(r.errml) && ~isempty(r.errjl)
      status = 'both error';
    elseif ~isempty(r.errml)
      status = 'MATLAB error';
    elseif ~isempty(r.errjl)
      status = 'JULIA ERROR';
    end
    fprintf('%-8s %-26s %-12s reldiff %8.1e %s time %6.2f %6.2f s\n', source(s).name, configs(c).name, status, r.reldiff, ...
      repmat('*', 1, r.mismatch), r.timeml, r.timejl);
  end
end

% summary
fprintf('\n%d calls: %d with an error in both, %d with a difference in error status, %d with a relative difference above %g\n', numel(result), ...
  sum(~cellfun(@isempty, {result.errml}) & ~cellfun(@isempty, {result.errjl})), ...
  sum(cellfun(@isempty, {result.errml}) ~= cellfun(@isempty, {result.errjl})), sum([result.reldiff] > tol), tol);
for i=find([result.mismatch] | ~cellfun(@isempty, {result.errml}))
  fprintf('%-8s %-26s reldiff %8.1e\n  matlab: %s\n  julia:  %s\n', result(i).source, result(i).name, result(i).reldiff, result(i).errml, result(i).errjl);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = configurations
% the preprocessing configurations, as name and cfg
c = struct('name', {}, 'cfg', {});
add = @(c, name, varargin) [c, struct('name', name, 'cfg', struct(varargin{:}))];
c = add(c, 'none');
% baseline and polynomials
c = add(c, 'demean',             'demean', 'yes');
c = add(c, 'demean_baseline',    'demean', 'yes', 'baselinewindow', [-0.5 0]);
c = add(c, 'detrend',            'detrend', 'yes');
c = add(c, 'polyremoval',        'polyremoval', 'yes', 'polyorder', 3);
% filters
c = add(c, 'lp_but',             'lpfilter', 'yes', 'lpfreq', 40);
c = add(c, 'lp_but_onepass',     'lpfilter', 'yes', 'lpfreq', 40, 'lpfiltdir', 'onepass');
c = add(c, 'lp_but_order6',      'lpfilter', 'yes', 'lpfreq', 40, 'lpfiltord', 6);
c = add(c, 'lp_firws',           'lpfilter', 'yes', 'lpfreq', 40, 'lpfilttype', 'firws');
c = add(c, 'lp_firws_minphase',  'lpfilter', 'yes', 'lpfreq', 40, 'lpfilttype', 'firws', 'lpfiltdir', 'onepass-minphase');
c = add(c, 'lp_fir',             'lpfilter', 'yes', 'lpfreq', 40, 'lpfilttype', 'fir');
c = add(c, 'lp_firls',           'lpfilter', 'yes', 'lpfreq', 40, 'lpfilttype', 'firls');
c = add(c, 'hp_but',             'hpfilter', 'yes', 'hpfreq', 1);
c = add(c, 'hp_but_reverse',     'hpfilter', 'yes', 'hpfreq', 1, 'hpfiltdir', 'onepass-reverse');
c = add(c, 'hp_firws',           'hpfilter', 'yes', 'hpfreq', 2, 'hpfilttype', 'firws');
c = add(c, 'hp_fir',             'hpfilter', 'yes', 'hpfreq', 2, 'hpfilttype', 'fir');
c = add(c, 'hp_firls',           'hpfilter', 'yes', 'hpfreq', 2, 'hpfilttype', 'firls');
c = add(c, 'bp_but',             'bpfilter', 'yes', 'bpfreq', [1 40]);
c = add(c, 'bp_but_order2',      'bpfilter', 'yes', 'bpfreq', [1 40], 'bpfiltord', 2, 'bpfiltdir', 'twopass-average');
c = add(c, 'bp_firws',           'bpfilter', 'yes', 'bpfreq', [1 40], 'bpfilttype', 'firws');
c = add(c, 'bp_fir',             'bpfilter', 'yes', 'bpfreq', [8 12], 'bpfilttype', 'fir');
c = add(c, 'bp_firls',           'bpfilter', 'yes', 'bpfreq', [8 12], 'bpfilttype', 'firls');
c = add(c, 'bp_fir_fftfilt',     'bpfilter', 'yes', 'bpfreq', [8 12], 'bpfilttype', 'fir', 'usefftfilt', 'yes');
c = add(c, 'bs_but',             'bsfilter', 'yes', 'bsfreq', [48 52]);
c = add(c, 'bs_but_two',         'bsfilter', 'yes', 'bsfreq', [48 52; 98 102]);
c = add(c, 'bs_firws',           'bsfilter', 'yes', 'bsfreq', [45 55], 'bsfilttype', 'firws');
c = add(c, 'bs_fir',             'bsfilter', 'yes', 'bsfreq', [45 55], 'bsfilttype', 'fir');
c = add(c, 'dftfilter',          'dftfilter', 'yes');
c = add(c, 'dftfilter_neighbour','dftfilter', 'yes', 'dftreplace', 'neighbour', 'dftfreq', 50);
c = add(c, 'dftfilter_invert',   'dftfilter', 'yes', 'dftinvert', 'yes');
c = add(c, 'medianfilter',       'medianfilter', 'yes', 'medianfiltord', 9);
% transformations
c = add(c, 'hilbert_abs',        'bpfilter', 'yes', 'bpfreq', [8 12], 'hilbert', 'abs');
c = add(c, 'hilbert_angle',      'bpfilter', 'yes', 'bpfreq', [8 12], 'hilbert', 'angle');
c = add(c, 'hilbert_complex',    'bpfilter', 'yes', 'bpfreq', [8 12], 'hilbert', 'complex');
c = add(c, 'rectify',            'rectify', 'yes');
c = add(c, 'boxcar',             'boxcar', 0.05);
c = add(c, 'derivative',         'derivative', 'yes');
c = add(c, 'absdiff',            'absdiff', 'yes');
c = add(c, 'standardize',        'standardize', 'yes');
c = add(c, 'precision_single',   'precision', 'single', 'bpfilter', 'yes', 'bpfreq', [1 40]);
% rereferencing and denoising, the channels are filled in per source
c = add(c, 'reref_avg',          'reref', 'yes', 'refchannel', 'all', 'refmethod', 'avg');
c = add(c, 'reref_median',       'reref', 'yes', 'refchannel', 'all', 'refmethod', 'median');
c = add(c, 'reref_refchannel',   'reref', 'yes', 'refmethod', 'avg');
c = add(c, 'implicitref',        'reref', 'yes', 'refchannel', 'all', 'refmethod', 'avg');
c = add(c, 'denoise');
% resampling
c = add(c, 'resample',           'resample', 'yes');
c = add(c, 'resample_downsample','resample', 'yes', 'resamplemethod', 'downsample');
c = add(c, 'resample_decimate',  'resample', 'yes', 'resamplemethod', 'decimate');
% pipelines
c = add(c, 'pipeline_erp',       'demean', 'yes', 'baselinewindow', [-0.5 0], 'lpfilter', 'yes', 'lpfreq', 30, 'hpfilter', 'yes', 'hpfreq', 0.5, 'dftfilter', 'yes');
c = add(c, 'pipeline_envelope',  'bpfilter', 'yes', 'bpfreq', [30 45], 'bpfilttype', 'firws', 'hilbert', 'abs', 'boxcar', 0.1);
c = add(c, 'pipeline_reref',     'reref', 'yes', 'refchannel', 'all', 'detrend', 'yes', 'bsfilter', 'yes', 'bsfreq', [48 52], 'lpfilter', 'yes', 'lpfreq', 45);
% padding (for data in memory with the given type, otherwise from the data)
c = add(c, 'pad_mirror_bp',      'padding', 4, 'padtype', 'mirror', 'bpfilter', 'yes', 'bpfreq', [1 40]);
c = add(c, 'pad_zero_hp',        'padding', 4, 'padtype', 'zero', 'hpfilter', 'yes', 'hpfreq', 1);
c = add(c, 'pad_mean_dft',       'padding', 4, 'padtype', 'mean', 'dftfilter', 'yes');
c = add(c, 'pad_localmean_lp',   'padding', 4, 'padtype', 'localmean', 'lpfilter', 'yes', 'lpfreq', 30);
c = add(c, 'pad_edge_detrend',   'padding', 4, 'padtype', 'edge', 'detrend', 'yes');
c = add(c, 'pad_nan_none',       'padding', 4, 'padtype', 'nan');
c = add(c, 'pad_hilbert_complex','padding', 4, 'padtype', 'mirror', 'bpfilter', 'yes', 'bpfreq', [8 12], 'hilbert', 'complex');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function cfg = fixchannels(cfg, source, name)
% the channel-specific options, for the synthetic channels or the real dataset
if isempty(source.data) && isfield(source.cfg, 'channel')
  hdr   = ft_read_header(source.cfg.dataset);
  label = ft_channelselection(source.cfg.channel, hdr.label);
elseif isempty(source.data)
  label = arrayfun(@(i) sprintf('chan%02d', i), (1:16)', 'UniformOutput', false);
else
  label = source.data.label;
end
switch name
  case 'denoise'
    cfg.denoise.channel    = label(1:end-4);
    cfg.denoise.refchannel = label(end-3:end);
  case 'reref_refchannel'
    cfg.refchannel = label(1:2);
  case 'implicitref'
    cfg.implicitref = 'REF';
    cfg.refchannel  = [label; {'REF'}];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [out, err, t] = run(cfg, backend, data)
cfg.backend = backend;
out = [];
err = '';
t0 = tic;
try
  if isempty(data)
    out = ft_preprocessing(cfg);
  else
    out = ft_preprocessing(cfg, data);
  end
catch e
  err = e.message;
end
t = toc(t0);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function d = compare(a, b, isphase)
% the largest difference over the trials relative to the largest absolute value of
% the MATLAB output; inf for a difference in the structure of the output
d = inf;
for f = {'label', 'time', 'fsample', 'sampleinfo'}
  if isfield(a, f{1}) ~= isfield(b, f{1}) || (isfield(a, f{1}) && ~strcmp(f{1}, 'time') && ~isequaln(a.(f{1}), b.(f{1})))
    return
  end
end
if numel(a.trial)~=numel(b.trial) || numel(a.time)~=numel(b.time)
  return
end
% the time axis is recomputed by the resampling, which can differ by rounding
for i=1:numel(a.time)
  if ~isequal(size(a.time{i}), size(b.time{i})) || max(abs(a.time{i} - b.time{i})) > 1e-12*max(1, max(abs(a.time{i})))
    return
  end
end
d = 0;
scale = 0;
for i=1:numel(a.trial)
  x = a.trial{i}; y = b.trial{i};
  if ~isequal(size(x), size(y)) || ~strcmp(class(x), class(y)) || isreal(x)~=isreal(y) || ~isequal(isnan(x), isnan(y))
    d = inf;
    return
  end
  sel = isfinite(x);
  if any(sel(:))
    scale = max(scale, max(abs(double(x(sel)))));
    delta = double(x(sel)) - double(y(sel));
    if isphase
      delta = angle(exp(1i*delta));
    end
    d = max(d, max(abs(delta)));
  end
end
if scale>0
  d = d / scale;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function data = synthetic(nchan, fs, nsamples)
% raw data with oscillations at 10 and 40 Hz, line noise at 50 and 100 Hz, 1/f noise,
% a linear drift and an offset per channel
data.label   = arrayfun(@(i) sprintf('chan%02d', i), (1:nchan)', 'UniformOutput', false);
data.fsample = fs;
offset = 0;
for k=1:numel(nsamples)
  n = nsamples(k);
  t = (0:n-1)/fs - 0.5;
  pink = cumsum(randn(nchan, n), 2);
  pink = pink - mean(pink, 2);
  dat = randn(nchan,1)*sin(2*pi*10*t) + 0.5*randn(nchan,1)*sin(2*pi*40*t + 1) + ...
    2*sin(2*pi*50*t) + 0.3*sin(2*pi*100*t) + 0.05*pink + randn(nchan, n) + ...
    10*randn(nchan,1) + randn(nchan,1)*(t/t(end));
  data.trial{k} = dat;
  data.time{k}  = t;
  data.sampleinfo(k,:) = offset + [1 n];
  offset = offset + n;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function s = mergestruct(a, b)
s = a;
for f = fieldnames(b)'
  s.(f{1}) = b.(f{1});
end
