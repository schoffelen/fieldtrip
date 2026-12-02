function tests = test_ft_preproc_resample

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_resample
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

nchan   = 8;
nsample = 1000;
dat     = randn(nchan, nsample) + 1;

result = {};
result{end+1} = ft_preproc_resample(dat, 1000, 100, 'resample');
result{end+1} = ft_preproc_resample(dat, 1000, 250, 'resample');
result{end+1} = ft_preproc_resample(dat, 1000, 500, 'resample');
result{end+1} = ft_preproc_resample(dat, 1000, 100, 'decimate');
result{end+1} = ft_preproc_resample(dat, 1000, 250, 'decimate');
result{end+1} = ft_preproc_resample(dat, 1000, 500, 'decimate');
result{end+1} = ft_preproc_resample(dat, 1000, 100, 'downsample');
result{end+1} = ft_preproc_resample(dat, 1000, 250, 'downsample');
result{end+1} = ft_preproc_resample(dat, 1000, 500, 'downsample');
result{end+1} = ft_preproc_resample(dat, 1000, 100, 'fft');
result{end+1} = ft_preproc_resample(dat, 1000, 250, 'fft');
result{end+1} = ft_preproc_resample(dat, 1000, 500, 'fft');

% all iterations were done with (slightly) different options, hence the results should not be equal
for i=1:numel(result)
  for j=(i+1):numel(result)
    assert(~isequal(result{i}, result{j}), 'the results %d and %d should not be equal', i, j);
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testReference(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% numerical comparison with the reference output, see preproc/julia/README.md
if nargin<1
  testCase = [];
end
p = fullfile(fileparts(which('ft_preproc_smooth')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
compare_with_reference(testCase, 'ft_preproc_resample');

function testReferenceJulia(testCase)

if nargin<1
  testCase = [];
end
hasjulia = any(exist('jl') == [2 3 8]);
if ~isempty(testCase)
  assumeTrue(testCase, hasjulia, 'Mex.jl is not installed');
elseif ~hasjulia
  return
end
p = fullfile(fileparts(which('ft_preproc_smooth')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
% the Julia implementation reproduces the Signal Processing Toolbox or the replacements
% in fieldtrip/external/signal, whichever is on the path. The Chebyshev filter of
% decimate is ill-conditioned for large factors.
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^(?!(edge_|decimate))', 'abstol', 1e-12, 'reltol', 1e-13);
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^decimate_(?!100)', 'abstol', 1e-10, 'reltol', 1e-10);
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^decimate_100', 'abstol', 1e-6, 'reltol', 1e-6);
% the edge cases; complex data, and the documented differences in the error status (integer
% and empty data), are excluded
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^edge_(?!(complex|nochan|nosample|large|single))', 'abstol', 1e-8);
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^edge_large', 'abstol', 1e-1);
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^edge_single', 'abstol', 1e-11);
% complex data is not supported by the Julia implementation; it gives a clear error
compare_with_reference(testCase, 'ft_preproc_resample', 'backend', 'julia', 'labels', '^edge_complex', 'expecterror', 'complex-valued data is not supported');
