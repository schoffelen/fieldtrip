function out = specest_cases(fname)

% SPECEST_CASES defines the test cases for the FT_SPECEST_xxx functions that are ported
% to Julia. These are used to generate reference output with the original MATLAB code
% (see SPECEST_MAKE_REFERENCE), and to compare the output of the Julia implementation
% against it (see SPECEST_COMPARE_REFERENCE).
%
% Use as
%   names = specest_cases
% to get the names of all functions for which test cases are defined, or as
%   cases = specest_cases(fname)
% to get the test cases for one function, e.g. 'ft_specest_mtmfft'. The result is a
% structure array with the fields
%   label   string, identifies the case within the function
%   fname   string, name of the function to call
%   args    cell-array with the input arguments: the data, the time axis and the
%           options as key-value pairs
%   nout    maximum number of output arguments to request
%
% All input data is generated with a local random stream with a fixed seed, so that
% the cases are identical on every call and the state of the global random number
% generator is not touched. All cases except one per function use 'verbose' = false.
%
% See also SPECEST_RUNCASE, SPECEST_MAKE_REFERENCE, SPECEST_COMPARE_REFERENCE

names = {
  'ft_specest_hilbert'
  'ft_specest_irasa'
  'ft_specest_mtmconvol'
  'ft_specest_mtmfft'
  'ft_specest_neuvar'
  'ft_specest_wavelet'
  };

if nargin<1
  out = names;
  return
end

switch fname
  case 'ft_specest_mtmfft',    c = mtmfftcases(fname);
  case 'ft_specest_mtmconvol', c = mtmconvolcases(fname);
  case 'ft_specest_wavelet',   c = waveletcases(fname);
  case 'ft_specest_neuvar',    c = neuvarcases(fname);
  case 'ft_specest_hilbert',   c = hilbertcases(fname);
  case 'ft_specest_irasa',     c = irasacases(fname);
  otherwise
    error('no test cases defined for %s', fname);
end
c = [c, edgecases(fname)];
out = [c{:}];

% the labels should be unique within a function
assert(numel(unique({out.label}))==numel(out), 'the case labels of %s are not unique', fname);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% helper functions

function [dat, time] = sig(seed, nchan, nsample, fsample, t0)
% seeded data with oscillations at 10 and 23 Hz in noise, plus an offset and a slow
% drift, independent of the global random state
if nargin<5
  t0 = 0;
end
s    = RandStream('mt19937ar', 'Seed', seed);
time = t0 + (0:nsample-1)/fsample;
ph   = 2*pi*rand(s, nchan, 2);
amp  = 1 + rand(s, nchan, 1);
dat  = amp .* sin(2*pi*10*time + ph(:,1)) + 0.5*sin(2*pi*23*time + ph(:,2)) + ...
  0.8*randn(s, nchan, nsample) + 3 + 0.5*time;

function c = mk(label, fname, args, nout)
c = struct('label', label, 'fname', fname, 'args', {args}, 'nout', nout);

function c = mkq(label, fname, dat, time, nout, varargin)
% a case with 'verbose' = false
c = mk(label, fname, [{dat, time}, varargin, {'verbose', false}], nout);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = mtmfftcases(fname)
n = 8; % spectrum, ntaper, freqoi, se, spec, qispec, slope, quad
[dat, time] = sig(1, 3, 1000, 1000);
[d2, t2]    = sig(2, 3, 1000, 1000, -0.3);   % time axis that does not start at 0
[d3, t3]    = sig(3, 2, 999, 1000);          % odd number of samples
[d4, t4]    = sig(4, 2, 512, 256);           % fsample 256
c = {
  mk('verbose', fname, {dat, time, 'taper', 'hanning'}, n)
  mkq('hanning', fname, dat, time, n, 'taper', 'hanning')
  mkq('hanning_freqoi', fname, dat, time, n, 'taper', 'hanning', 'freqoi', 1:40)
  mkq('hanning_freqoi_offgrid', fname, dat, time, n, 'taper', 'hanning', 'freqoi', [1.3 2.5 10.2 10.4 30])
  mkq('hanning_pad', fname, dat, time, n, 'taper', 'hanning', 'pad', 2)
  mkq('hanning_pad_freqoi', fname, dat, time, n, 'taper', 'hanning', 'pad', 2, 'freqoi', 0.5:0.5:20)
  mkq('hanning_padtype_mean', fname, dat, time, n, 'taper', 'hanning', 'pad', 1.5, 'padtype', 'mean')
  mkq('hanning_padtype_localmean', fname, dat, time, n, 'taper', 'hanning', 'pad', 1.5, 'padtype', 'localmean')
  mkq('hanning_padtype_edge', fname, dat, time, n, 'taper', 'hanning', 'pad', 1.5, 'padtype', 'edge')
  mkq('hanning_padtype_mirror', fname, dat, time, n, 'taper', 'hanning', 'pad', 1.5, 'padtype', 'mirror')
  mkq('hanning_timeoffset', fname, d2, t2, n, 'taper', 'hanning', 'freqoi', 1:40)
  mkq('hanning_polyorder1', fname, dat, time, n, 'taper', 'hanning', 'polyorder', 1)
  mkq('hanning_polyorder_none', fname, dat, time, n, 'taper', 'hanning', 'polyorder', -1)
  mkq('hanning_odd', fname, d3, t3, n, 'taper', 'hanning')
  mkq('hanning_fs256', fname, d4, t4, n, 'taper', 'hanning', 'freqoi', 2:2:60)
  mkq('dpss_mean', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 4)
  mkq('dpss_eig', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 4, 'weightopt', 'eig')
  mkq('dpss_adapt', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 4, 'weightopt', 'adapt')
  mkq('dpss_qiinv', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 4, 'weightopt', 'qiinv')
  mkq('dpss_onetaper', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 1)
  mkq('dpss_freqoi_pad', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 2, 'freqoi', 1:30, 'pad', 2)
  mkq('dpss_timeoffset', fname, d2, t2, n, 'taper', 'dpss', 'tapsmofrq', 4, 'freqoi', 1:40)
  mkq('dpss_odd', fname, d3, t3, n, 'taper', 'dpss', 'tapsmofrq', 3)
  mkq('dpss_fs256', fname, d4, t4, n, 'taper', 'dpss', 'tapsmofrq', 2)
  mkq('dpss_variable', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [5 10 20 40], 'tapsmofrq', [2 4 6 8])
  mkq('dpss_variable_adapt', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [5 10 20 40], 'tapsmofrq', [2 4 6 8], 'weightopt', 'adapt')
  mkq('dpss_variable_chanfreqtap', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [5 10 20 40], 'tapsmofrq', [2 4 6 8], 'dimord', 'chan_freqtap')
  mkq('dpss_variable_timeoffset', fname, d2, t2, n, 'taper', 'dpss', 'freqoi', [5 10 20], 'tapsmofrq', [2 4 6])
  mkq('sine', fname, dat, time, n, 'taper', 'sine', 'tapsmofrq', 4)
  mkq('sine_variable', fname, dat, time, n, 'taper', 'sine', 'freqoi', [5 10 20], 'tapsmofrq', [2 4 6])
  mkq('sine_old', fname, dat, time, n, 'taper', 'sine_old', 'tapsmofrq', 4)
  mkq('alpha', fname, dat, time, n, 'taper', 'alpha', 'freqoi', [5 10 20])
  mkq('window_hamming', fname, dat, time, n, 'taper', 'hamming')
  mkq('window_blackmanharris', fname, dat, time, n, 'taper', 'blackmanharris')
  mkq('window_tukeywin', fname, dat, time, n, 'taper', 'tukeywin', 'taperopt', 0.25)
  mkq('window_kaiser', fname, dat, time, n, 'taper', 'kaiser', 'taperopt', 5)
  mkq('weightopt_nodpss', fname, dat, time, n, 'taper', 'hanning', 'weightopt', 'adapt')
  % cases that give an error
  mkq('err_notaper', fname, dat, time, n)
  mkq('err_dpss_notapsmofrq', fname, dat, time, n, 'taper', 'dpss')
  mkq('err_sine_notapsmofrq', fname, dat, time, n, 'taper', 'sine')
  mkq('err_padshort', fname, dat, time, n, 'taper', 'hanning', 'pad', 0.5)
  mkq('err_dpss_tooshort', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 0.4)
  mkq('err_weightopt', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 4, 'weightopt', 'foo')
  mkq('err_variable_mismatch', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [5 10 20], 'tapsmofrq', [2 4])
  mkq('err_variable_qiinv', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [5 10 20], 'tapsmofrq', [2 4 6], 'weightopt', 'qiinv')
  }';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = mtmconvolcases(fname)
n = 4; % spectrum, ntaper, freqoi, timeoi
[dat, time] = sig(11, 3, 1000, 1000);
[d2, t2]    = sig(12, 3, 1000, 1000, -0.5);  % time axis that does not start at 0
[d3, t3]    = sig(13, 2, 999, 1000);         % odd number of samples
[d4, t4]    = sig(14, 2, 512, 256);          % fsample 256
[d5, t5]    = sig(15, 2, 200, 100);          % short data at a low sampling rate
foi = 4:4:40;
toi = 0.2:0.05:0.8;
win = 0.25*ones(size(foi));
c = {
  mk('verbose', fname, {dat, time, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi}, n)
  mkq('hanning', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi)
  mkq('hanning_varwin', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', 3./foi, 'timeoi', toi)
  mkq('hanning_timeoi_all', fname, dat, time, n, 'taper', 'hanning', 'freqoi', [10 20], 'timwin', [0.2 0.2])
  mkq('hanning_freqoi_all', fname, d5, t5, n, 'taper', 'hanning', 'timwin', 0.5, 'timeoi', 0.5:0.1:1.5)
  mkq('hanning_freqoi0', fname, dat, time, n, 'taper', 'hanning', 'freqoi', [0 10 20], 'timwin', [0.3 0.3 0.3], 'timeoi', toi)
  mkq('hanning_offgrid', fname, dat, time, n, 'taper', 'hanning', 'freqoi', [10.3 20], 'timwin', [0.3 0.3], 'timeoi', [0.2001 0.3 0.3 0.5])
  mkq('hanning_pad', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi, 'pad', 2)
  mkq('hanning_padtype_mirror', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi, 'pad', 1.5, 'padtype', 'mirror')
  mkq('hanning_timeoffset', fname, d2, t2, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', -0.3:0.05:0.3)
  mkq('hanning_polyorder1', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi, 'polyorder', 1)
  mkq('hanning_polyorder_none', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi, 'polyorder', -1)
  mkq('hanning_odd', fname, d3, t3, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi)
  mkq('hanning_fs256', fname, d4, t4, n, 'taper', 'hanning', 'freqoi', 4:4:40, 'timwin', 0.5*ones(1,10), 'timeoi', 0.5:0.1:1.5)
  mkq('hanning_longwavelet', fname, dat, time, n, 'taper', 'hanning', 'freqoi', [1 10], 'timwin', [2 0.3], 'timeoi', toi)
  mkq('dpss', fname, dat, time, n, 'taper', 'dpss', 'freqoi', foi, 'timwin', 0.5*ones(size(foi)), 'tapsmofrq', 0.4*foi, 'timeoi', toi)
  mkq('dpss_onetaper', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [10 20], 'timwin', [0.5 0.5], 'tapsmofrq', [2 4], 'timeoi', toi)
  mkq('dpss_chantimefreqtap', fname, dat, time, n, 'taper', 'dpss', 'freqoi', foi, 'timwin', 0.5*ones(size(foi)), 'tapsmofrq', 0.4*foi, 'timeoi', toi, 'dimord', 'chan_time_freqtap')
  mkq('dpss_timeoffset', fname, d2, t2, n, 'taper', 'dpss', 'freqoi', foi, 'timwin', 0.5*ones(size(foi)), 'tapsmofrq', 0.4*foi, 'timeoi', -0.3:0.05:0.3)
  mkq('dpss_fs256', fname, d4, t4, n, 'taper', 'dpss', 'freqoi', 8:8:40, 'timwin', 0.5*ones(1,5), 'tapsmofrq', 6*ones(1,5), 'timeoi', 0.5:0.1:1.5)
  mkq('sine', fname, dat, time, n, 'taper', 'sine', 'freqoi', foi, 'timwin', 0.5*ones(size(foi)), 'tapsmofrq', 0.4*foi, 'timeoi', toi)
  mkq('sine_old', fname, dat, time, n, 'taper', 'sine_old', 'freqoi', foi, 'timwin', 0.5*ones(size(foi)), 'tapsmofrq', 0.4*foi, 'timeoi', toi)
  mkq('alpha', fname, dat, time, n, 'taper', 'alpha', 'freqoi', foi, 'timwin', win, 'timeoi', toi)
  mkq('window_hamming', fname, dat, time, n, 'taper', 'hamming', 'freqoi', foi, 'timwin', win, 'timeoi', toi)
  mkq('window_tukeywin', fname, dat, time, n, 'taper', 'tukeywin', 'taperopt', 0.25, 'freqoi', foi, 'timwin', win, 'timeoi', toi)
  % cases that give an error
  mkq('err_notimwin', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timeoi', toi)
  mkq('err_dpss_notapsmofrq', fname, dat, time, n, 'taper', 'dpss', 'freqoi', foi, 'timwin', win, 'timeoi', toi)
  mkq('err_timwin_mismatch', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', [0.2 0.3], 'timeoi', toi)
  mkq('err_padshort', fname, dat, time, n, 'taper', 'hanning', 'freqoi', foi, 'timwin', win, 'timeoi', toi, 'pad', 0.5)
  mkq('err_dpss_tooshort', fname, dat, time, n, 'taper', 'dpss', 'freqoi', [10 20], 'timwin', [0.25 0.25], 'tapsmofrq', [1 1], 'timeoi', toi)
  }';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = waveletcases(fname)
n = 3; % spectrum, freqoi, timeoi
[dat, time] = sig(21, 3, 1000, 1000);
[d2, t2]    = sig(22, 3, 1000, 1000, -0.5);  % time axis that does not start at 0
[d3, t3]    = sig(23, 2, 999, 1000);         % odd number of samples
[d4, t4]    = sig(24, 2, 512, 256);          % fsample 256
[d5, t5]    = sig(25, 2, 200, 100);          % short data at a low sampling rate
foi = 4:2:40;
toi = 0.2:0.05:0.8;
c = {
  mk('verbose', fname, {dat, time, 'freqoi', foi, 'timeoi', toi}, n)
  mkq('default', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi)
  mkq('width5', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'width', 5)
  mkq('width_vector', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'width', linspace(3, 10, numel(foi)))
  mkq('gwidth5', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'gwidth', 5)
  mkq('freqoi_all', fname, d5, t5, n, 'timeoi', 0.5:0.1:1.5)
  mkq('freqoi0', fname, dat, time, n, 'freqoi', [0 10 20], 'timeoi', toi)
  mkq('timeoi_all', fname, dat, time, n, 'freqoi', [10 20])
  mkq('offgrid', fname, dat, time, n, 'freqoi', [10.3 20], 'timeoi', [0.2001 0.3 0.3 0.5])
  mkq('pad', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'pad', 2)
  mkq('padtype_mirror', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'pad', 1.5, 'padtype', 'mirror')
  mkq('timeoffset', fname, d2, t2, n, 'freqoi', foi, 'timeoi', -0.3:0.05:0.3)
  mkq('polyorder1', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'polyorder', 1)
  mkq('polyorder_none', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'polyorder', -1)
  mkq('odd', fname, d3, t3, n, 'freqoi', foi, 'timeoi', toi)
  mkq('fs256', fname, d4, t4, n, 'freqoi', 4:4:40, 'timeoi', 0.5:0.1:1.5)
  mkq('longwavelet', fname, dat, time, n, 'freqoi', [1 10], 'timeoi', toi)
  % cases that give an error
  mkq('err_padshort', fname, dat, time, n, 'freqoi', foi, 'timeoi', toi, 'pad', 0.5)
  }';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = neuvarcases(fname)
n = 2; % spectrum, freqoi
[dat, time] = sig(41, 3, 1000, 1000);
[d4, t4]    = sig(44, 2, 512, 256);
c = {
  mk('verbose', fname, {dat, time}, n)
  mkq('default', fname, dat, time, n)
  mkq('order0', fname, dat, time, n, 'order', 0)
  mkq('order2', fname, dat, time, n, 'order', 2)
  mkq('polyorder0', fname, dat, time, n, 'polyorder', 0)
  mkq('polyorder_none', fname, dat, time, n, 'polyorder', -1)
  mkq('pad', fname, dat, time, n, 'pad', 2)
  mkq('padtype_mirror', fname, dat, time, n, 'pad', 1.5, 'padtype', 'mirror')
  mkq('padtype_mean', fname, dat, time, n, 'pad', 1.5, 'padtype', 'mean')
  mkq('fs256', fname, d4, t4, n)
  mkq('err_padshort', fname, dat, time, n, 'pad', 0.5)
  }';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = hilbertcases(fname)
n = 3; % spectrum, freqoi, timeoi
[dat, time] = sig(51, 3, 1000, 1000);
[d2, t2]    = sig(52, 3, 1000, 1000, -0.5);  % time axis that does not start at 0
[d4, t4]    = sig(54, 2, 512, 256);          % fsample 256
foi = [10 20 40];
toi = 0.2:0.05:0.8;
c = {
  mk('verbose', fname, {dat, time, 'freqoi', foi, 'width', 2, 'timeoi', toi}, n)
  mkq('default', fname, dat, time, n)
  mkq('but', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi)
  mkq('but_width_vector', fname, dat, time, n, 'freqoi', foi, 'width', [2 4 8], 'timeoi', toi)
  mkq('but_order2', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'bpfiltord', 2)
  mkq('but_onepass', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'bpfiltdir', 'onepass')
  mkq('but_twopass_average', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'bpfiltdir', 'twopass-average')
  mkq('firws', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'firws')
  mkq('firws_order', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'firws', 'bpfiltord', 200)
  mkq('firws_kaiser', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'firws', 'bpfiltwintype', 'kaiser', 'bpfiltdev', 0.01)
  mkq('firws_df', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'firws', 'bpfiltdf', 4)
  mkq('fir', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'fir', 'bpfiltord', 100)
  mkq('firls', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'firls', 'bpfiltord', 100)
  mkq('edgeartnan_firws', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'timeoi', toi, 'bpfilttype', 'firws', 'bpfiltord', 200, 'edgeartnan', true)
  mkq('edgeartnan_fir_onepass', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'bpfilttype', 'fir', 'bpfiltord', 100, 'bpfiltdir', 'onepass', 'edgeartnan', true)
  mkq('edgeartnan_fir_twopass', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'bpfilttype', 'fir', 'bpfiltord', 100, 'bpfiltdir', 'twopass', 'edgeartnan', true)
  mkq('freqoi_invalid', fname, dat, time, n, 'freqoi', [0 1 10 20], 'width', 2, 'timeoi', toi)
  mkq('timeoi_all', fname, dat, time, n, 'freqoi', [10 20], 'width', 2)
  mkq('offgrid', fname, dat, time, n, 'freqoi', [10 20], 'width', 2, 'timeoi', [0.2001 0.3 0.3 0.5])
  mkq('pad', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'pad', 2)
  mkq('padtype_mirror', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'pad', 1.5, 'padtype', 'mirror')
  mkq('timeoffset', fname, d2, t2, n, 'freqoi', foi, 'width', 2, 'timeoi', -0.3:0.05:0.3)
  mkq('polyorder1', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'polyorder', 1)
  mkq('polyorder_none', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'timeoi', toi, 'polyorder', -1)
  mkq('fs256', fname, d4, t4, n, 'freqoi', foi, 'width', 2, 'timeoi', 0.5:0.1:1.5)
  % cases that give an error
  mkq('err_edgeartnan_but', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'edgeartnan', true)
  mkq('err_edgeartnan_noorder', fname, dat, time, n, 'freqoi', foi, 'width', 4, 'bpfilttype', 'firws', 'edgeartnan', true)
  mkq('err_padshort', fname, dat, time, n, 'freqoi', foi, 'width', 2, 'pad', 0.5)
  }';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = irasacases(fname)
n = 4; % spectrum, ntaper, freqoi, hset
[dat, time] = sig(61, 3, 1000, 250);
[d2, t2]    = sig(62, 2, 600, 200, -0.5);   % time axis that does not start at 0
dpss = {'taper', 'dpss', 'tapsmofrq', 2, 'ntaper', 3};
c = {
  mk('verbose', fname, {dat, time}, n)
  mkq('default', fname, dat, time, n)
  mkq('original', fname, dat, time, n, 'output', 'original')
  mkq('freqoi', fname, dat, time, n, 'freqoi', 1:40)
  mkq('freqoi_offgrid', fname, dat, time, n, 'freqoi', [2.1 10 10.2 33.3])
  mkq('original_freqoi', fname, dat, time, n, 'output', 'original', 'freqoi', 1:40)
  mkq('hset', fname, dat, time, n, 'hset', [1.2 1.5 1.75])
  mkq('hset_single', fname, dat, time, n, 'hset', 1.3)
  mkq('nwindow1', fname, dat, time, n, 'nwindow', 1)
  mkq('nwindow4', fname, dat, time, n, 'nwindow', 4)
  mkq('windowlength_all', fname, dat, time, n, 'windowlength', 'all')
  mkq('windowlength_sec', fname, dat, time, n, 'windowlength', 1.5)
  mkq('original_windowlength_all', fname, dat, time, n, 'output', 'original', 'windowlength', 'all')
  mkq('pad', fname, dat, time, n, 'pad', 10)
  mkq('padtype_mean', fname, dat, time, n, 'pad', 10, 'padtype', 'mean')
  mkq('padtype_mirror', fname, dat, time, n, 'pad', 10, 'padtype', 'mirror')
  mkq('polyorder0', fname, dat, time, n, 'polyorder', 0)
  mkq('polyorder_none', fname, dat, time, n, 'polyorder', -1)
  mkq('mfunc_median_nomean', fname, dat, time, n, 'mfunc', 'median_nomean')
  mkq('mfunc_trimmean', fname, dat, time, n, 'mfunc', 'trimmean')
  mkq('mfunc_none_mean', fname, dat, time, n, 'mfunc', 'none_mean')
  mkq('mfunc_none_individual', fname, dat, time, n, 'mfunc', 'none_individual')
  mkq('mfunc_median_dpss_hanning', fname, dat, time, n, 'mfunc', 'median_dpss')
  mkq('taper_hamming', fname, dat, time, n, 'taper', 'hamming')
  mkq('taper_tukeywin', fname, dat, time, n, 'taper', 'tukeywin', 'taperopt', 0.3)
  mkq('dpss', fname, dat, time, n, dpss{:})
  mkq('dpss_eig', fname, dat, time, n, dpss{:}, 'weightopt', 'eig')
  mkq('dpss_adapt', fname, dat, time, n, dpss{:}, 'weightopt', 'adapt')
  mkq('dpss_median_dpss', fname, dat, time, n, dpss{:}, 'mfunc', 'median_dpss')
  mkq('dpss_original', fname, dat, time, n, 'output', 'original', 'taper', 'dpss', 'tapsmofrq', 2)
  mkq('dpss_original_adapt', fname, dat, time, n, 'output', 'original', 'taper', 'dpss', 'tapsmofrq', 2, 'weightopt', 'adapt')
  mkq('weightopt_nodpss', fname, dat, time, n, 'weightopt', 'eig')
  mkq('timeoffset', fname, d2, t2, n)
  % cases that give an error
  mkq('err_dpss_ntaper', fname, dat, time, n, 'taper', 'dpss', 'tapsmofrq', 2)
  mkq('err_dpss_qiinv', fname, dat, time, n, dpss{:}, 'weightopt', 'qiinv')
  mkq('err_output', fname, dat, time, n, 'output', 'pow')
  mkq('err_taper_sine', fname, dat, time, n, 'taper', 'sine', 'tapsmofrq', 2)
  mkq('err_padshort', fname, dat, time, n, 'pad', 1)
  mkq('err_mfunc', fname, dat, time, n, 'mfunc', 'mean')
  }';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = edgecases(fname)
% edge cases of the data, with a basic set of options per function: single precision,
% integers, NaN, one channel, few samples, and a column vector (which Mex.jl passes as
% a Vector)
[dat, time] = sig(31, 3, 400, 200);
switch fname
  case 'ft_specest_mtmfft'
    n = 8;
    opt = {'taper', 'dpss', 'tapsmofrq', 4};
    short = {'taper', 'hanning'};
  case 'ft_specest_mtmconvol'
    n = 4;
    opt = {'taper', 'hanning', 'freqoi', [10 20 30], 'timwin', [0.3 0.3 0.3], 'timeoi', 0.3:0.1:1.7};
    short = {'taper', 'hanning', 'freqoi', [40 80], 'timwin', [0.05 0.05]};
  case 'ft_specest_wavelet'
    n = 3;
    opt = {'freqoi', [10 20 30], 'timeoi', 0.3:0.1:1.7};
    short = {'freqoi', [40 80]};
  case 'ft_specest_neuvar'
    n = 2;
    opt = {};
    short = {};
  case 'ft_specest_hilbert'
    n = 3;
    opt = {'freqoi', [10 20 30], 'width', 2, 'timeoi', 0.3:0.1:1.7};
    short = {'freqoi', [40 80], 'width', 10, 'bpfilttype', 'firws'};
  case 'ft_specest_irasa'
    n = 4;
    opt = {};
    short = {};
end
dnan = dat;
dnan(2, 50) = nan;
c = {
  mkq('edge_double', fname, dat, time, n, opt{:})
  mkq('edge_single', fname, single(dat), time, n, opt{:})
  mkq('edge_int16', fname, int16(100*dat), time, n, opt{:})
  mkq('edge_nan', fname, dnan, time, n, opt{:})
  mkq('edge_onechan', fname, dat(1,:), time, n, opt{:})
  mkq('edge_column', fname, dat(:,1), time(1), n, opt{:})
  mkq('edge_short', fname, dat(:,1:20), time(1:20), n, short{:})
  }';
