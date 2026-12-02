function tests = test_ft_preproc_detrend

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_detrend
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

result = [];
result{end+1} = ft_preproc_detrend(dat, 1, 1000);
result{end+1} = ft_preproc_detrend(dat, 1, 900);
result{end+1} = ft_preproc_detrend(dat, 101, 1000);
result{end+1} = ft_preproc_detrend(dat, 101, 900);

% all iterations were done with (slightly) different options, hence the results should not be equal
for i=1:numel(result)
  for j=(i+1):numel(result)
    assert(~isequal(result{i}, result{j}), 'the results %d and %d should not be equal', i, j);
  end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testOutputs(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% the optional outputs are the weights and the basis functions, where the second basis
% function is the standardised time axis (see FT_PREPROC_POLYREMOVAL)
nchan   = 4;
nsample = 300;
s       = RandStream('mt19937ar', 'Seed', 1);
dat     = randn(s, nchan, nsample) + 1;

[d, beta, x] = ft_preproc_detrend(dat);
assert(isequal(size(beta), [nchan 2]) && isequal(size(x), [2 nsample]));
assert(all(x(1,:)==1));
assert(abs(mean(x(2,:)))<1e-10 && abs(std(x(2,:))-1)<1e-10);
assert(max(abs(dat(:)-d(:)-reshape(beta*x, [], 1)))<1e-10);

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
compare_with_reference(testCase, 'ft_preproc_detrend');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testReferenceJulia(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% numerical comparison of the Julia backend with the reference output, this is
% skipped if Mex.jl is not installed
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
% double precision: the difference is up to 2e-13, single precision up to 2e-6
% (MATLAB computes in single precision, Julia in double precision)
compare_with_reference(testCase, 'ft_preproc_detrend', 'backend', 'julia', 'abstol', 1e-12, 'labels', '^(?!(edge_|single))');
compare_with_reference(testCase, 'ft_preproc_detrend', 'backend', 'julia', 'abstol', 1e-5, 'labels', '^single');
% the edge cases; complex data, and the documented differences in the error status (integer
% and empty data), are excluded
compare_with_reference(testCase, 'ft_preproc_detrend', 'backend', 'julia', 'labels', '^edge_(?!(complex|inf$|large|single))', 'abstol', 1e-12);
compare_with_reference(testCase, 'ft_preproc_detrend', 'backend', 'julia', 'labels', '^edge_large', 'abstol', 1e-2);
compare_with_reference(testCase, 'ft_preproc_detrend', 'backend', 'julia', 'labels', '^edge_single', 'abstol', 1e-5);
% complex data is not supported by the Julia implementation; it gives a clear error
compare_with_reference(testCase, 'ft_preproc_detrend', 'backend', 'julia', 'labels', '^edge_complex', 'expecterror', 'complex-valued data is not supported');
