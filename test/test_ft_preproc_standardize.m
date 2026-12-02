function tests = test_ft_preproc_standardize

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_standardize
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

state = [];

result = [];
result{end+1} = ft_preproc_standardize(dat, 1, 1000, state);
result{end+1} = ft_preproc_standardize(dat, 1, 900, state);
result{end+1} = ft_preproc_standardize(dat, 101, 1000, state);
result{end+1} = ft_preproc_standardize(dat, 101, 900, state);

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
compare_with_reference(testCase, 'ft_preproc_standardize');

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
% identical to the reference on the system where this was measured; a small tolerance
% allows for a different order of summation on other processors
compare_with_reference(testCase, 'ft_preproc_standardize', 'backend', 'julia', 'abstol', 1e-12, 'labels', '^(?!edge_)');
% the edge cases; complex data, and the documented differences in the error status (integer
% and empty data), are excluded
compare_with_reference(testCase, 'ft_preproc_standardize', 'backend', 'julia', 'labels', '^edge_(?!(complex|int16|int32|large|single))', 'abstol', 1e-9);
compare_with_reference(testCase, 'ft_preproc_standardize', 'backend', 'julia', 'labels', '^edge_large', 'abstol', 0);
compare_with_reference(testCase, 'ft_preproc_standardize', 'backend', 'julia', 'labels', '^edge_single', 'abstol', 0);
% complex data is not supported by the Julia implementation; it gives a clear error
compare_with_reference(testCase, 'ft_preproc_standardize', 'backend', 'julia', 'labels', '^edge_complex', 'expecterror', 'complex-valued data is not supported');
