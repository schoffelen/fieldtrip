function tests = test_ft_preproc_polyremoval

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_polyremoval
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

flag = false;

result = [];
result{end+1} = ft_preproc_polyremoval(dat, 1, 1, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 2, 1, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 3, 1, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 4, 1, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 1, 101, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 2, 101, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 3, 101, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 4, 101, 1000, flag);
result{end+1} = ft_preproc_polyremoval(dat, 1, 1, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 2, 1, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 3, 1, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 4, 1, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 1, 101, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 2, 101, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 3, 101, 900, flag);
result{end+1} = ft_preproc_polyremoval(dat, 4, 101, 900, flag);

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
compare_with_reference(testCase, 'ft_preproc_polyremoval');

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
% Without the flag the difference grows with the order of the polynomial (up to 1.8e-8),
% because the matrix to be inverted becomes ill-conditioned. With the flag (standardised
% time axis) it is much better conditioned, and the difference is up to 1.2e-13.
compare_with_reference(testCase, 'ft_preproc_polyremoval', 'backend', 'julia', 'abstol', 1e-7, 'labels', '^(?!(edge_|.*_flag$))');
compare_with_reference(testCase, 'ft_preproc_polyremoval', 'backend', 'julia', 'abstol', 1e-12, 'labels', '_flag$');
% the edge cases; complex data, and the documented differences in the error status (integer
% and empty data), are excluded
compare_with_reference(testCase, 'ft_preproc_polyremoval', 'backend', 'julia', 'labels', '^edge_(?!(complex|large|single))', 'abstol', 1e-8);
compare_with_reference(testCase, 'ft_preproc_polyremoval', 'backend', 'julia', 'labels', '^edge_large', 'abstol', 1e-1);
compare_with_reference(testCase, 'ft_preproc_polyremoval', 'backend', 'julia', 'labels', '^edge_single', 'abstol', 1e-4);
% complex data is not supported by the Julia implementation; it gives a clear error
compare_with_reference(testCase, 'ft_preproc_polyremoval', 'backend', 'julia', 'labels', '^edge_complex', 'expecterror', 'complex-valued data is not supported');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testFlag(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% with the flag the time axis is standardised before the polynomial basis is made
nchan   = 4;
nsample = 500;
s       = RandStream('mt19937ar', 'Seed', 1);
dat     = randn(s, nchan, nsample) + 1;

for order=1:4
  [d0, b0, x0] = ft_preproc_polyremoval(dat, order, 1, nsample, false);
  [d1, b1, x1] = ft_preproc_polyremoval(dat, order, 1, nsample, true);
  assert(all(x1(1,:)==1), 'the first basis function should be the constant');
  assert(abs(mean(x1(2,:)))<1e-10 && abs(std(x1(2,:))-1)<1e-10, 'the time axis should be standardised');
  assert(max(abs(x1(order+1,:)-x1(2,:).^order))<1e-10, 'the basis functions should be powers of the time axis');
  assert(max(abs(dat(:)-d1(:)-reshape(b1*x1, [], 1)))<1e-10, 'beta and x should reproduce what is removed');
  % the same polynomial is removed, only the parametrisation differs. Without the flag this
  % only holds for low orders: for higher orders the raw time axis makes the estimate so
  % ill-conditioned that pinv discards singular values that are needed
  if order<=2
    assert(max(abs(d0(:)-d1(:)))<1e-6, 'the data with the polynomial removed should not depend on the flag');
  end
  assert(~isequal(x0, x1));
  % the flag is true by default, also if the optional arguments are empty
  [d2, b2, x2] = ft_preproc_polyremoval(dat, order, 1, nsample);
  assert(isequal(d1, d2) && isequal(b1, b2) && isequal(x1, x2), 'the flag should be true by default');
  [d3, b3, x3] = ft_preproc_polyremoval(dat, order, [], [], []);
  assert(isequal(d1, d3) && isequal(b1, b3) && isequal(x1, x3), 'the flag should be true by default');
end

% for a single sample the standard deviation of the time axis is zero, which should not give NaNs
[d, b, x] = ft_preproc_polyremoval(ones(2,1), 1);
assert(~any(isnan(d(:))) && ~any(isnan(b(:))) && ~any(isnan(x(:))), 'a single sample should not give NaNs');

% the order has to be specified
try
  ft_preproc_polyremoval(dat, []);
  error('this should have failed');
catch err
  assert(~isempty(strfind(err.message, 'order')), 'the error should be about the order');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function testFlagJulia(testCase)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% direct comparison of the two backends with the flag, this is skipped if Mex.jl is
% not installed
hasjulia = any(exist('jl') == [2 3 8]);
if nargin>0
  assumeTrue(testCase, hasjulia, 'Mex.jl is not installed');
elseif ~hasjulia
  return
end

s   = RandStream('mt19937ar', 'Seed', 2);
dat = randn(s, 4, 500) + 1;
for order=1:4
  [dm, bm, xm] = ft_preproc_polyremoval(dat, order, 'begsample', 11, 'endsample', 450, 'flag', true, 'backend', 'matlab');
  [dj, bj, xj] = ft_preproc_polyremoval(dat, order, 'begsample', 11, 'endsample', 450, 'flag', true, 'backend', 'julia');
  assert(max(abs(dm(:)-dj(:)))<1e-10, 'order %d: the data differs between the backends', order);
  assert(max(abs(bm(:)-bj(:)))<1e-10, 'order %d: beta differs between the backends', order);
  assert(max(abs(xm(:)-xj(:)))<1e-10, 'order %d: the basis differs between the backends', order);

  % the same with the default of the flag, which is true
  [dm, bm, xm] = ft_preproc_polyremoval(dat, order, 'begsample', 11, 'endsample', 450, 'flag', [], 'backend', 'matlab');
  [dj, bj, xj] = ft_preproc_polyremoval(dat, order, 'begsample', 11, 'endsample', 450, 'flag', [], 'backend', 'julia');
  assert(max(abs(dm(:)-dj(:)))<1e-10, 'order %d, default flag: the data differs between the backends', order);
  assert(max(abs(bm(:)-bj(:)))<1e-10, 'order %d, default flag: beta differs between the backends', order);
  assert(max(abs(xm(:)-xj(:)))<1e-10, 'order %d, default flag: the basis differs between the backends', order);
end
