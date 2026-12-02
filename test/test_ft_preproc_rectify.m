function tests = test_ft_preproc_rectify

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_rectify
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
function testPositive(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nchan   = 8;
nsample = 1000;
dat     = randn(nchan, nsample);

result = ft_preproc_rectify(dat);

assert(all(result(:)>=0));
assert(isequal(size(dat), size(result)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testReference(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% numerical comparison with the reference output, see preproc/julia/README.md
if nargin<1
  testCase = [];
end
p = fullfile(fileparts(which('ft_preproc_rectify')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
compare_with_reference(testCase, 'ft_preproc_rectify');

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
p = fullfile(fileparts(which('ft_preproc_rectify')), 'julia');
addpath(p);
cleanup = onCleanup(@() rmpath(p));
compare_with_reference(testCase, 'ft_preproc_rectify', 'backend', 'julia', 'labels', '^(?!edge_)');
% the edge cases, including complex data, which the Julia implementation of rectify
% supports (abs of a complex number differs from MATLAB in the last bit)
compare_with_reference(testCase, 'ft_preproc_rectify', 'backend', 'julia', 'labels', '^edge_(?!complex)', 'abstol', 0);
compare_with_reference(testCase, 'ft_preproc_rectify', 'backend', 'julia', 'labels', '^edge_complex', 'abstol', 1e-14);
