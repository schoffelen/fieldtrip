function tests = test_ft_specest_hilbert

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_specest_hilbert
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
freqoi  = (10:10:100)';
width   = 5;

result = {};

% first explore the different filter types and orders
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but',   'bpfiltord', 2,   'bpfiltdir', 'twopass', 'timeoi', time);
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but',   'bpfiltord', 2,   'bpfiltdir', 'twopass', 'timeoi', time(1:2:end));
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but',   'bpfiltord', 3,   'bpfiltdir', 'twopass', 'timeoi', time(1:2:end));

% bpfiltdir=twopass is the default, use a different filter order for the following ones
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 1, 'bpfiltdir', 'onepass');
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 1, 'bpfiltdir', 'onepass-reverse');
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 1, 'bpfiltdir', 'twopass');
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 1, 'bpfiltdir', 'twopass-reverse');
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 1, 'bpfiltdir', 'twopass-average');

% padtype=zero is the default, use a different filter order for the following ones
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 2, 'bpfiltdir', 'twopass', 'pad', 2, 'padtype', 'zero'      );
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 2, 'bpfiltdir', 'twopass', 'pad', 2, 'padtype', 'mean'      );
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 2, 'bpfiltdir', 'twopass', 'pad', 2, 'padtype', 'localmean' );
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 2, 'bpfiltdir', 'twopass', 'pad', 2, 'padtype', 'edge'      );
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 2, 'bpfiltdir', 'twopass', 'pad', 2, 'padtype', 'mirror'    );

% polyorder=0 is the default, use a different filter order for the following ones
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 3, 'bpfiltdir', 'twopass', 'polyorder', 0);
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 3, 'bpfiltdir', 'twopass', 'polyorder', 1);
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 3, 'bpfiltdir', 'twopass', 'polyorder', 2);
result{end+1} = ft_specest_hilbert(dat, time, 'verbose', verbose, 'freqoi', freqoi, 'width', width, 'bpfilttype', 'but', 'bpfiltord', 3, 'bpfiltdir', 'twopass', 'polyorder', 3);

% all iterations were done with (slightly) different options, hence the results should not be equal
for i=1:numel(result)
  for j=(i+1):numel(result)
    assert(~isequal(result{i}, result{j}), 'the results %d and %d should not be equal', i, j);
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
p = fullfile(fileparts(which('ft_specest_hilbert')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
specest_compare_reference(testCase, 'ft_specest_hilbert');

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
p = fullfile(fileparts(which('ft_specest_hilbert')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
% the FIR filters agree to rounding; edgeartnan_firws (with a selection of timeoi) is left
% out, because MATLAB indexes the spectrum there with the sample numbers instead of the
% positions in timeoi (to be fixed in MATLAB; the Julia code is correct, see
% specest/julia/README.md)
specest_compare_reference(testCase, 'ft_specest_hilbert', 'backend', 'julia', 'labels', '^(firws|fir|firls|edgeartnan_fir_|edge_short|err_)', 'abstol', 1e-12, 'reltol', 1e-12);
% the Butterworth filters (the default, order 4) are ill-conditioned in the transfer-function
% form for a low cutoff relative to the sampling rate, see preproc/julia/README.md
specest_compare_reference(testCase, 'ft_specest_hilbert', 'backend', 'julia', 'labels', '^but_order2', 'abstol', 1e-8);
specest_compare_reference(testCase, 'ft_specest_hilbert', 'backend', 'julia', 'labels', '^(?!(firws|fir|firls|edgeartnan|edge_|err_|but_order2))', 'abstol', 1e-2);
specest_compare_reference(testCase, 'ft_specest_hilbert', 'backend', 'julia', 'labels', '^edge_(?!short)', 'abstol', 1e-5);
