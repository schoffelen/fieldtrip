function tests = test_ft_specest_wavelet

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_specest_wavelet
% DATA no

if nargout
  % assume that this is called by RUNTESTS
  tests = functiontests(localfunctions);
else
  % assume that this is called from the command line
  fn = localfunctions;
  for i=1:numel(fn)
    feval(fn{i});
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testEverything(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fsample = 1000;
nchan   = 8;
nsample = 1000;

dat     = randn(nchan, nsample) + 1 + linspace(0,1,nsample);
time    = (0:(nsample-1))/fsample;
verbose = false;
freqoi  = 1:500;

result = {};

% try out various widths
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 1, 'gwidth', 2);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 5, 'gwidth', 2);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 7, 'gwidth', 2);

% try out various gwidths
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 3);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 4);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 5);

% try out various time-of-interest
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time(2:2:end), 'freqoi', freqoi, 'width', 3, 'gwidth', 2);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time(3:3:end), 'freqoi', freqoi, 'width', 3, 'gwidth', 2);

% try out various frequency-of-interest
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi(2:2:end), 'width', 3, 'gwidth', 2);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi(3:3:end), 'width', 3, 'gwidth', 2);

% try out various types of padding
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', -1, 'pad', 2, 'padtype', 'zero');
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', -1, 'pad', 2, 'padtype', 'mean');
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', -1, 'pad', 2, 'padtype', 'localmean');
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', -1, 'pad', 2, 'padtype', 'edge');
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', -1, 'pad', 2, 'padtype', 'mirror');

% the default polyorder 0 is already covered earlier
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', 1);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', 2);
result{end+1} = ft_specest_wavelet(dat, time, 'verbose', verbose, 'timeoi', time, 'freqoi', freqoi, 'width', 3, 'gwidth', 2, 'polyorder', 3);

% all iterations were done with (slightly) different options, hence the results should not be equal
for i=1:numel(result)
  for j=(i+1):numel(result)
    assert(~isequaln(result{i}, result{j}), 'the results %d and %d should not be equal', i, j);
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testReference(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% numerical comparison with the reference output, see specest/julia/README.md; the
% reference is made with the Signal Processing Toolbox (dpss)
if nargin<1
  testCase = [];
end
hastoolbox = license('test', 'signal_toolbox') && ~contains(which('dpss'), fullfile('external', 'signal'));
if ~isempty(testCase)
  assumeTrue(testCase, hastoolbox, 'the Signal Processing Toolbox is not available');
elseif ~hastoolbox
  return
end
p = fullfile(fileparts(which('ft_specest_wavelet')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
specest_compare_reference(testCase, 'ft_specest_wavelet');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testReferenceJulia(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% the Julia implementation (FieldTrip.Specest) against the reference output of the
% MATLAB function, see specest/julia/README.md
if nargin<1
  testCase = [];
end
hasjulia = any(exist('jl') == [2 3 8]);
hastoolbox = license('test', 'signal_toolbox') && ~contains(which('dpss'), fullfile('external', 'signal'));
if ~isempty(testCase)
  assumeTrue(testCase, hasjulia, 'Mex.jl is not installed');
  assumeTrue(testCase, hastoolbox, 'the Signal Processing Toolbox is not available');
elseif ~hasjulia || ~hastoolbox
  return
end
p = fullfile(fileparts(which('ft_specest_wavelet')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
% the Julia implementation applies the wavelets by convolution, fft(wavelet,[],1).', as
% ft_specest_mtmconvol does; ft_specest_wavelet used the conjugate transpose, a
% cross-correlation, which for an even number of samples moves the output by one sample
% (see specest/julia/README.md). The comparison needs a reference made with the fixed
% MATLAB code; after the fix, delete specest/julia/reference/matlab/ft_specest_wavelet.mat
% so that the reference is made again.
fixed = contains(fileread(which('ft_specest_wavelet')), "fft(wavelet,[],1).'");
if ~isempty(testCase)
  assumeTrue(testCase, fixed, 'ft_specest_wavelet still uses a cross-correlation, the Julia implementation a convolution');
elseif ~fixed
  return
end
specest_compare_reference(testCase, 'ft_specest_wavelet', 'backend', 'julia', 'labels', '^(?!edge_single)', 'abstol', 1e-12, 'reltol', 1e-12);
specest_compare_reference(testCase, 'ft_specest_wavelet', 'backend', 'julia', 'labels', '^edge_single', 'abstol', 1e-5);
