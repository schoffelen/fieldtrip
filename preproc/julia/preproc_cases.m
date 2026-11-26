function out = preproc_cases(fname)

% PREPROC_CASES defines the test cases for the FT_PREPROC_xxx functions. These are
% used to generate reference output with the original MATLAB code (see
% MAKE_REFERENCE), and to compare the output of other implementations against it.
%
% Use as
%   names = preproc_cases
% to get the names of all functions for which test cases are defined, or as
%   cases = preproc_cases(fname)
% to get the test cases for one function, e.g. 'ft_preproc_lowpassfilter'. The
% result is a structure array with the fields
%   label   string, identifies the case within the function
%   fname   string, name of the function to call (empty for a sequence of calls)
%   args    cell-array with the input arguments
%   nout    maximum number of output arguments to request
%   seq     function handle without input arguments that runs a sequence of calls and
%           returns the outputs in a cell-array (for the online functions, which carry
%           state between calls), or empty
%
% All input data is generated with a local random stream with a fixed seed, so that
% the cases are identical on every call and the state of the global random number
% generator is not touched.
%
% The functions ft_preproc_online_filter and ft_preproc_online_downsample are not
% actual functions, but names for the sequences of calls to the corresponding
% _init and _apply functions, as in the tests in fieldtrip/test.
%
% See also MAKE_REFERENCE

names = {
  'ft_preproc_bandpassfilter'
  'ft_preproc_bandstopfilter'
  'ft_preproc_baselinecorrect'
  'ft_preproc_denoise'
  'ft_preproc_derivative'
  'ft_preproc_detrend'
  'ft_preproc_dftfilter'
  'ft_preproc_highpassfilter'
  'ft_preproc_hilbert'
  'ft_preproc_lowpassfilter'
  'ft_preproc_medianfilter'
  'ft_preproc_online_downsample'
  'ft_preproc_online_filter'
  'ft_preproc_padding'
  'ft_preproc_polyremoval'
  'ft_preproc_rectify'
  'ft_preproc_rereference'
  'ft_preproc_resample'
  'ft_preproc_slidingrange'
  'ft_preproc_smooth'
  'ft_preproc_standardize'
  };

if nargin<1
  out = names;
  return
end

switch fname
  case 'ft_preproc_bandpassfilter',     c = filtercases(fname, [1 35]);
  case 'ft_preproc_bandstopfilter',     c = filtercases(fname, [48 52]);
  case 'ft_preproc_highpassfilter',     c = filtercases(fname, 1);
  case 'ft_preproc_lowpassfilter',      c = filtercases(fname, 35);
  case 'ft_preproc_baselinecorrect',    c = rangecases(fname, 2);
  case 'ft_preproc_detrend',            c = rangecases(fname, 3);
  case 'ft_preproc_standardize',        c = standardizecases(fname);
  case 'ft_preproc_polyremoval',        c = polyremovalcases(fname);
  case 'ft_preproc_denoise',            c = denoisecases(fname);
  case 'ft_preproc_derivative',         c = derivativecases(fname);
  case 'ft_preproc_smooth',             c = smoothcases(fname);
  case 'ft_preproc_medianfilter',       c = medianfiltercases(fname);
  case 'ft_preproc_slidingrange',       c = slidingrangecases(fname);
  case 'ft_preproc_hilbert',            c = hilbertcases(fname);
  case 'ft_preproc_padding',            c = paddingcases(fname);
  case 'ft_preproc_rectify',            c = rectifycases(fname);
  case 'ft_preproc_rereference',        c = rereferencecases(fname);
  case 'ft_preproc_resample',           c = resamplecases(fname);
  case 'ft_preproc_dftfilter',          c = dftfiltercases(fname);
  case 'ft_preproc_online_filter',      c = onlinefiltercases;
  case 'ft_preproc_online_downsample',  c = onlinedownsamplecases;
  otherwise
    error('no test cases defined for %s', fname);
end
c = [c, shapecases(fname)];
out = [c{:}];

% the labels should be unique within a function
assert(numel(unique({out.label}))==numel(out), 'the case labels of %s are not unique', fname);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% helper functions

function dat = rnd(seed, nchan, nsample, offset)
% seeded normally distributed data, independent of the global random state
s   = RandStream('mt19937ar', 'Seed', seed);
dat = randn(s, nchan, nsample) + offset;

function w = hannwin(n)
% symmetric Hann window as a row vector, without the need for the signal toolbox
w = 0.5 - 0.5*cos(2*pi*(0:n-1)/(n-1));

function c = mk(label, fname, args, nout)
c = struct('label', label, 'fname', fname, 'args', {args}, 'nout', nout, 'seq', []);

function c = mkseq(label, seq)
c = struct('label', label, 'fname', '', 'args', {{}}, 'nout', 0, 'seq', seq);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = shapecases(fname)
% edge cases in the shape of the data: a row vector, a column vector and a scalar. The
% expected result is that of the MATLAB implementation, so that the Julia backend has to
% treat a vector (which Mex.jl passes as a Vector) and a scalar (a number) like a matrix.
c = {};
shapes = {'shape_row', rnd(11, 1, 50, 0.5); 'shape_col', rnd(12, 4, 1, 0.5); 'shape_scalar', -0.75};
for i=1:size(shapes,1)
  l   = shapes{i,1};
  dat = shapes{i,2};
  n   = size(dat,2);
  switch fname
    case 'ft_preproc_rectify',         c{end+1} = mk(l, fname, {dat}, 1);
    case 'ft_preproc_derivative',      c{end+1} = mk(l, fname, {dat, 1}, 1);
    case 'ft_preproc_detrend',         c{end+1} = mk(l, fname, {dat, 1, n}, 3);
    case 'ft_preproc_baselinecorrect', c{end+1} = mk(l, fname, {dat, 1, n}, 1);
    case 'ft_preproc_polyremoval',     c{end+1} = mk([l '_flag'], fname, {dat, 1, 1, n, true}, 3);
    case 'ft_preproc_standardize',     c{end+1} = mk(l, fname, {dat, 1, n, []}, 3);
    case 'ft_preproc_rereference',     c{end+1} = mk(l, fname, {dat, 1:size(dat,1), 'avg', false}, 1);
    case 'ft_preproc_medianfilter',    c{end+1} = mk(l, fname, {dat, 3}, 1);
    case 'ft_preproc_slidingrange',    c{end+1} = mk(l, fname, {dat, 3, false}, 1);
    case 'ft_preproc_smooth',          c{end+1} = mk(l, fname, {dat, 3}, 1);
    case 'ft_preproc_padding',         c{end+1} = mk(l, fname, {dat, 'mean', 2}, 1);
    case 'ft_preproc_hilbert',         c{end+1} = mk(l, fname, {dat, 'abs', [], []}, 1);
  end
  filters = {'ft_preproc_lowpassfilter', 35; 'ft_preproc_highpassfilter', 1; 'ft_preproc_bandpassfilter', [1 35]; 'ft_preproc_bandstopfilter', [48 52]};
  k = find(strcmp(fname, filters(:,1)));
  if strcmp(l, 'shape_row') && ~isempty(k)
    c{end+1} = mk(l, fname, {dat, 1000, filters{k,2}, 2, 'but', 'twopass', [], [], [], [], [], []}, 3);
  end
  % for these functions a single sample makes no sense, only the row vector is tested
  if strcmp(l, 'shape_row')
    switch fname
      case 'ft_preproc_denoise',   c{end+1} = mk(l, fname, {dat, rnd(13, 1, 50, 0), false}, 2);
      case 'ft_preproc_dftfilter', c{end+1} = mk(l, fname, {dat, 1000, 50}, 1);
      case 'ft_preproc_resample',  c{end+1} = mk(l, fname, {dat, 1000, 250, 'resample'}, 3);
    end
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function c = filtercases(fname, F)
% same grid as in the tests test_ft_preproc_<xx>passfilter, with fewer channels
dat = rnd(1, 3, 1000, 1);
Fs  = 1000;
filttypes  = {'brickwall', 'firws', 'fir', 'firls', 'but'};
filtdirs   = {'onepass' 'onepass-reverse' 'twopass' 'twopass-reverse' 'twopass-average' 'onepass-zerophase' 'onepass-reverse-zerophase' 'onepass-minphase'};
filtorders = {[] 1 2 4 8};
c = {};
for i1=1:numel(filttypes)
  if isequal(filttypes{i1}, 'brickwall')
    c{end+1} = mk('brickwall', fname, {dat, Fs, F, [], 'brickwall', [], [], [], [], [], [], []}, 3);
    continue
  elseif isequal(filttypes{i1}, 'but')
    sel2 = 1:5;
    sel3 = 2:4;
  elseif isequal(filttypes{i1}, 'firws')
    sel2 = find(~contains(filtdirs, 'twopass'));
    sel3 = 1;
  else
    sel2 = 1:numel(filtdirs);
    sel3 = 1;
  end
  for i2=sel2
    for i3=sel3
      if isempty(filtorders{i3})
        tmp = 'defaultorder';
      else
        tmp = sprintf('order%d', filtorders{i3});
      end
      label = sprintf('%s_%s_%s', filttypes{i1}, filtdirs{i2}, tmp);
      c{end+1} = mk(label, fname, {dat, Fs, F, filtorders{i3}, filttypes{i1}, filtdirs{i2}, [], [], [], [], [], []}, 3);
    end
  end
end
% some additional options of the windowed sinc filter
c{end+1} = mk('firws_zerophase_df1.5',      fname, {dat, Fs, F, [], 'firws', 'onepass-zerophase', [], 1.5, [],        [],   [], []},      3);
c{end+1} = mk('firws_zerophase_blackman',   fname, {dat, Fs, F, [], 'firws', 'onepass-zerophase', [], [], 'blackman', [],   [], []},      3);
c{end+1} = mk('firws_zerophase_kaiser',     fname, {dat, Fs, F, [], 'firws', 'onepass-zerophase', [], [], 'kaiser',   0.01, [], []},      3);
c{end+1} = mk('firws_zerophase_usefftfilt', fname, {dat, Fs, F, [], 'firws', 'onepass-zerophase', [], [], [],         [],   [], 'yes'},   3);
% single precision input
c{end+1} = mk('but_twopass_single', fname, {single(dat), Fs, F, 2, 'but', 'twopass', [], [], [], [], [], []}, 3);
% the order or transition width of the windowed sinc filter given, with warnings
c{end+1} = mk('firws_zerophase_order500',      fname, {dat, Fs, F, 500, 'firws', 'onepass-zerophase', [], [],  [], [], [], []}, 3);
c{end+1} = mk('firws_zerophase_order20_low',   fname, {dat, Fs, F, 20,  'firws', 'onepass-zerophase', [], [],  [], [], [], []}, 3);
c{end+1} = mk('firws_zerophase_order500_df1',  fname, {dat, Fs, F, 500, 'firws', 'onepass-zerophase', [], 1,   [], [], [], []}, 3);
% an odd order of the FIR filter, which is incremented for highpass and bandstop filters
c{end+1} = mk('fir_twopass_order31',           fname, {dat, Fs, F, 31,  'fir',   'twopass',           [], [],  [], [], [], []}, 3);
% an unstable Butterworth filter, with and without the instabilityfix
datlong = rnd(2, 2, 5000, 1);
for fix = {'no', 'reduce', 'split'}
  c{end+1} = mk(['but_order10_unstable_' fix{1}], fname, {datlong, Fs, Flow(F), 10, 'but', 'twopass', fix{1}, [], [], [], [], []}, 3);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function F = Flow(F)
% cutoff frequencies close to zero, which make a Butterworth filter of high order unstable
F = F/50;

function c = rangecases(fname, nout)
% baselinecorrect and detrend: ft_preproc_xx(dat, begsample, endsample)
dat = rnd(1, 4, 1000, 1);
c = {};
for beg=[1 101]
  for fin=[1000 900]
    c{end+1} = mk(sprintf('beg%d_end%d', beg, fin), fname, {dat, beg, fin}, nout);
  end
end
c{end+1} = mk('single', fname, {single(dat), 1, 1000}, nout);

function c = standardizecases(fname)
dat = rnd(1, 4, 1000, 1);
c = {};
for beg=[1 101]
  for fin=[1000 900]
    c{end+1} = mk(sprintf('beg%d_end%d', beg, fin), fname, {dat, beg, fin, []}, 2);
  end
end

function c = polyremovalcases(fname)
% The optional flag (zscoring of the time axis before the basis functions are made) is
% true by default. The cases with the flag set to true, or using its default, have the
% suffix _flag; the cases with the flag set to false come first.
dat = rnd(1, 4, 1000, 1);
c = {};
for flag=[false true]
  for fin=[1000 900]
    for beg=[1 101]
      for order=1:4
        label = sprintf('order%d_beg%d_end%d', order, beg, fin);
        if flag
          label = [label '_flag'];
        end
        c{end+1} = mk(label, fname, {dat, order, beg, fin, flag}, 3);
      end
    end
  end
end
% the default of the flag is true: omitted, or empty
c{end+1} = mk('order2_default_flag',    fname, {dat, 2, 1, 1000}, 3);
c{end+1} = mk('order3_emptyargs_flag',  fname, {dat, 3, [], [], []}, 3);
c{end+1} = mk('order4_beg101_default_flag', fname, {dat, 4, 101, 900}, 3);

function c = denoisecases(fname)
dat    = rnd(1, 8, 1000, 1);
refdat = rnd(2, 4, 1000, 1);
c = {};
for hilbertflag=[false true]
  for k=1:4
    c{end+1} = mk(sprintf('ref%d_hilbert%d', k, hilbertflag), fname, {dat, refdat(k,:), hilbertflag}, 2);
  end
  c{end+1} = mk(sprintf('ref1to4_hilbert%d', hilbertflag), fname, {dat, refdat, hilbertflag}, 2);
end
c{end+1} = mk('ref1to4_default', fname, {dat, refdat}, 2);

function c = derivativecases(fname)
dat = rnd(1, 4, 1000, 1);
c = {};
for order=[1 2 4 8]
  c{end+1} = mk(sprintf('order%d', order), fname, {dat, order}, 1);
end
c{end+1} = mk('order2_deltat0.001', fname, {dat, 2, 0.001}, 1);

function c = smoothcases(fname)
dat = rnd(1, 4, 1000, 1);
c = {};
for n=[1 2 4 8]
  c{end+1} = mk(sprintf('n%d', n), fname, {dat, n}, 1);
end
c{end+1} = mk('n4_tol1e-3', fname, {dat, 4, 1e-3}, 1);

function c = medianfiltercases(fname)
dat = rnd(1, 4, 1000, 1);
datnan = dat;
datnan(2, 100:110) = nan;
c = {};
for order=[1 2 10 100]
  c{end+1} = mk(sprintf('order%d', order), fname, {dat, order}, 1);
end
c{end+1} = mk('order10_nan', fname, {datnan, 10}, 1);

function c = slidingrangecases(fname)
dat = rnd(1, 4, 1000, 1);
datnan = dat;
datnan(2, 100:110) = nan;
c = {};
for normalize=[false true]
  for width=[1 11 31 71]
    if normalize && width==1
      continue
    end
    c{end+1} = mk(sprintf('width%d_normalize%d', width, normalize), fname, {dat, width, normalize}, 1);
  end
end
c{end+1} = mk('width11_nan', fname, {datnan, 11, false}, 1);

function c = hilbertcases(fname)
dat = rnd(1, 4, 1000, 1);
datnan = dat;
datnan(2, 300:320) = nan;
c = {};
opts = {'abs' 'complex' 'real' 'imag' 'absreal' 'absimag' 'angle' 'unwrap_angle' 'yes' 'no'};
for i=1:numel(opts)
  c{end+1} = mk(opts{i}, fname, {dat, opts{i}, [], []}, 1);
end
% undocumented options, here only to record the current behaviour
c{end+1} = mk('abs_nan',                fname, {datnan, 'abs',     [],   []}, 1);
c{end+1} = mk('abs_nan_handlenan',      fname, {datnan, 'abs',     true, []}, 1);
c{end+1} = mk('complex_nan_handlenan',  fname, {datnan, 'complex', true, 5},  1);
c{end+1} = mk('abs_nan_handlenan_pad4', fname, {datnan, 'abs',     true, 4},  1);
c{end+1} = mk('default',                fname, {dat}, 1);
c{end+1} = mk('abs_single',             fname, {single(dat), 'abs', [], []}, 1);
c{end+1} = mk('abs_oddlength',          fname, {dat(:,1:999), 'abs', [], []}, 1);

function c = paddingcases(fname)
dat = rnd(1, 4, 1000, 1);
types = {'zero' 'mean' 'localmean' 'edge' 'mirror' 'nan' 'remove'};
c = {};
for i=1:numel(types)
  c{end+1} = mk([types{i} '_pre10'],      fname, {dat, types{i}, 10},     1);
  c{end+1} = mk([types{i} '_pre20'],      fname, {dat, types{i}, 20},     1);
  c{end+1} = mk([types{i} '_pre10_post20'], fname, {dat, types{i}, 10, 20}, 1);
end

function c = rectifycases(fname)
dat = rnd(1, 4, 1000, 0);
c = {};
c{end+1} = mk('default', fname, {dat}, 1);
c{end+1} = mk('single',  fname, {single(dat)}, 1);

function c = rereferencecases(fname)
dat       = rnd(1, 8, 1000, 1);
leadfield = rnd(2, 8, 1000, 0);
datnan    = dat;
datnan(2, 10:20) = nan;
c = {};
refs = {1 1:4 1:8};
for i=1:numel(refs)
  c{end+1} = mk(sprintf('avg_ref%d', numel(refs{i})), fname, {dat, refs{i}, 'avg', false}, 2);
end
for i=2:3
  c{end+1} = mk(sprintf('median_ref%d', numel(refs{i})), fname, {dat, refs{i}, 'median', false}, 2);
end
for i=1:numel(refs)
  c{end+1} = mk(sprintf('rest_ref%d', numel(refs{i})), fname, {dat, refs{i}, 'rest', false, leadfield}, 2);
end
c{end+1} = mk('avg_ref4_nan',            fname, {datnan, 1:4, 'avg', false}, 2);
c{end+1} = mk('avg_ref4_nan_handlenan',  fname, {datnan, 1:4, 'avg', true},  2);

function c = resamplecases(fname)
dat = rnd(1, 4, 1000, 1);
methods = {'resample' 'decimate' 'downsample' 'fft'};
c = {};
datnan = dat;
datnan(2, 100:110) = nan;
for i=1:numel(methods)
  for Fnew=[100 250 300 500]
    c{end+1} = mk(sprintf('%s_%d', methods{i}, Fnew), fname, {dat, 1000, Fnew, methods{i}}, 3);
  end
  c{end+1} = mk(sprintf('%s_250_nan', methods{i}),    fname, {datnan, 1000, 250, methods{i}}, 3);
  c{end+1} = mk(sprintf('%s_250_single', methods{i}), fname, {single(dat), 1000, 250, methods{i}}, 3);
  c{end+1} = mk(sprintf('%s_999_oddlength', methods{i}), fname, {dat(:,1:999), 1000, 500, methods{i}}, 3);
end
% upsampling, and no resampling at all
c{end+1} = mk('resample_up1500', fname, {dat, 1000, 1500, 'resample'}, 3);
c{end+1} = mk('fft_up1500',      fname, {dat, 1000, 1500, 'fft'},      3);
c{end+1} = mk('fft_up2000_odd',  fname, {dat(:,1:999), 1000, 2000, 'fft'}, 3);
c{end+1} = mk('resample_same',   fname, {dat, 1000, 1000, 'resample'}, 3);

function c = dftfiltercases(fname)
% data with line noise in a (slowly) varying amplitude, as in the tests
n1  = 2000;
t1  = (0:n1-1)/1000;
d1  = rnd(1, 1, n1, 0) + (1+hannwin(n1)).*sin(2*pi*t1*50);
n2  = 2001;
t2  = (0:n2-1)/1000;
d2  = rnd(2, 1, n2, 0) + (1+hannwin(n2)).*sin(2*pi*t2*50);
d3  = rnd(3, 3, n2, 0) + [(1+hannwin(n2)).*sin(2*pi*t2*53); (1+hannwin(n2)).*sin(2*pi*t2*79-0.025); (1+hannwin(n2)).*sin(2*pi*t2*127+0.1)];
n4  = 5001;
Fs4 = 678.253;
t4  = (0:n4-1)/Fs4;
krn = (1+hannwin(5000))./2;
d4  = rnd(4, 1, n4, 0) + [krn(1:2500) ones(1,2501)].*sin(2*pi*t4*50);
c = {};
c{end+1} = mk('default',                  fname, {d1, 1000, 50},                                          1);
c{end+1} = mk('zero',                     fname, {d1, 1000, 50, 'dftreplace', 'zero'},                    1);
c{end+1} = mk('neighbour',                fname, {d1, 1000, 50, 'dftreplace', 'neighbour'},               1);
c{end+1} = mk('neighbour_fft',            fname, {d1, 1000, 50, 'dftreplace', 'neighbour_fft'},           1);
c{end+1} = mk('zero_leakage',             fname, {d2, 1000, 50, 'dftreplace', 'zero'},                    1);
c{end+1} = mk('neighbour_leakage',        fname, {d2, 1000, 50, 'dftreplace', 'neighbour'},               1);
c{end+1} = mk('neighbour_3freq',          fname, {d3, 1000, [53 79 127], 'dftreplace', 'neighbour', 'dftneighbourwidth', [1 1 1]}, 1);
c{end+1} = mk('neighbour_odd_fsample',    fname, {d4, Fs4, 50, 'dftreplace', 'neighbour', 'dftneighbourwidth', 2, 'dftbandwidth', 2}, 1);
% several frequencies: simultaneously (zero, same number of samples) or one by one
d5 = d1 + 0.5*sin(2*pi*t1*100+0.3) + 0.25*sin(2*pi*t1*150+0.7);
c{end+1} = mk('zero_3freq',               fname, {d5, 1000, [50 100 150]},                               1);
c{end+1} = mk('zero_2freq_sequential',    fname, {d2, 1000, [50 60]},                                    1);
c{end+1} = mk('neighbour_3freq_default',  fname, {d5, 1000, [50 100 150], 'dftreplace', 'neighbour'},    1);
c{end+1} = mk('neighbour_fft_3freq',      fname, {d5, 1000, [50 100 150], 'dftreplace', 'neighbour_fft'}, 1);
c{end+1} = mk('neighbour_fft_leakage',    fname, {d2, 1000, 50, 'dftreplace', 'neighbour_fft'},           1);
c{end+1} = mk('default_emptyfreq',        fname, {d1, 1000, []},                                          1);
c{end+1} = mk('zero_single',              fname, {single(d1), 1000, 50},                                  1);

function c = onlinefiltercases
X = cat(3, rnd(1, 2, 100, 10), rnd(2, 2, 100, 10), rnd(3, 2, 100, 10), rnd(4, 2, 100, 10), rnd(5, 2, 100, 10));
c = {};
c{end+1} = mkseq('but6_high0.05',    @() runonlinefilter('high', 0.05,        X));
c{end+1} = mkseq('but6_low0.20',     @() runonlinefilter('low',  0.20,        X));
c{end+1} = mkseq('but6_band',        @() runonlinefilter('band', [0.05 0.20], X));

function out = runonlinefilter(type, W, X)
% runs a sequence of calls, the last element of the output is the final state
switch type
  case 'high'
    [B, A] = butter(6, W, 'high');
  case 'low'
    [B, A] = butter(6, W, 'low');
  case 'band'
    [B, A] = butter(6, W);
end
nchan = size(X, 1);
state = ft_preproc_online_filter_init(B, A, zeros(nchan, 1));
out   = cell(1, size(X, 3)+1);
for k=1:size(X, 3)
  [state, out{k}] = ft_preproc_online_filter_apply(state, X(:,:,k));
end
out{end} = state;

function c = onlinedownsamplecases
dat = rnd(1, 4, 1000, 1);
c = {};
c{end+1} = mkseq('factor1_1call', @() runonlinedownsample(1, dat, 1));
c{end+1} = mkseq('factor2_1call', @() runonlinedownsample(2, dat, 1));
c{end+1} = mkseq('factor3_3call', @() runonlinedownsample(3, dat, 3));

function out = runonlinedownsample(factor, dat, ncall)
% runs a sequence of calls on the same data, the last element of the output is the final state
state = ft_preproc_online_downsample_init(factor);
out   = cell(1, ncall+1);
for k=1:ncall
  [state, out{k}] = ft_preproc_online_downsample_apply(state, dat);
end
out{end} = state;
