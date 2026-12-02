function tests = test_ft_preproc_padding

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_padding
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
result{end+1} = ft_preproc_padding(dat, 'zero',      10);
result{end+1} = ft_preproc_padding(dat, 'mean',      10);
result{end+1} = ft_preproc_padding(dat, 'localmean', 10);
result{end+1} = ft_preproc_padding(dat, 'edge',      10);
result{end+1} = ft_preproc_padding(dat, 'mirror',    10);
result{end+1} = ft_preproc_padding(dat, 'nan',       10);
result{end+1} = ft_preproc_padding(dat, 'remove',    10);
result{end+1} = ft_preproc_padding(dat, 'zero',      20);
result{end+1} = ft_preproc_padding(dat, 'mean',      20);
result{end+1} = ft_preproc_padding(dat, 'localmean', 20);
result{end+1} = ft_preproc_padding(dat, 'edge',      20);
result{end+1} = ft_preproc_padding(dat, 'mirror',    20);
result{end+1} = ft_preproc_padding(dat, 'nan',       20);
result{end+1} = ft_preproc_padding(dat, 'remove',    20);
result{end+1} = ft_preproc_padding(dat, 'zero',      10, 20);
result{end+1} = ft_preproc_padding(dat, 'mean',      10, 20);
result{end+1} = ft_preproc_padding(dat, 'localmean', 10, 20);
result{end+1} = ft_preproc_padding(dat, 'edge',      10, 20);
result{end+1} = ft_preproc_padding(dat, 'mirror',    10, 20);
result{end+1} = ft_preproc_padding(dat, 'nan',       10, 20);
result{end+1} = ft_preproc_padding(dat, 'remove',    10, 20);

for i=1:numel(result)
  % the number of samples should be larger, or smaller upon 'remove'
  assert(size(result{i},2)~=nsample);
end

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
compare_with_reference(testCase, 'ft_preproc_padding');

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
% zero, edge, mirror, nan and remove only move or fill samples, so they are identical; the
% mean and localmean pads were identical on the system where this was measured, a small
% tolerance allows for a different order of summation on other processors
compare_with_reference(testCase, 'ft_preproc_padding', 'backend', 'julia', 'abstol', 0, 'labels', '^(zero|edge|mirror|nan|remove)_pre');
compare_with_reference(testCase, 'ft_preproc_padding', 'backend', 'julia', 'abstol', 1e-14, 'labels', '^(mean|localmean)_pre');
% the edge cases; complex data, and the documented differences in the error status (integer
% and empty data), are excluded
compare_with_reference(testCase, 'ft_preproc_padding', 'backend', 'julia', 'labels', '^edge_(?!(complex))', 'abstol', 0);
% complex data is not supported by the Julia implementation; it gives a clear error
compare_with_reference(testCase, 'ft_preproc_padding', 'backend', 'julia', 'labels', '^edge_complex', 'expecterror', 'complex-valued data is not supported');
