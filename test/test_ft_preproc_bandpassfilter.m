function tests = test_ft_preproc_bandpassfilter

% MEM 1gb
% WALLTIME 00:10:00
% DEPENDENCY ft_preproc_bandpassfilter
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

dat = randn(nchan, nsample) + 1;
Fs  = 1000;
Fbp = [1 35];

instabilityfix  = [];
df              = []; 
wintype         = []; 
dev             = []; 
plotfiltresp    = [];
usefftfilt      = [];

filttypes = {'brickwall', 'firws' 'fir' 'firls' 'but'};
filtdirs  = {'onepass' 'onepass-reverse' 'twopass' 'twopass-reverse' 'twopass-average' 'onepass-zerophase' 'onepass-reverse-zerophase' 'onepass-minphase'};
filtorders = {[] 1 2 4 8};

result = {};
opts   = {};
for i1 = 1:numel(filttypes)
  if isequal(filttypes{i1}, 'brickwall')
    opts{end+1}   =[filttypes{i1}]; 
    result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, [], filttypes{i1}, [], instabilityfix, df, wintype, dev, plotfiltresp, usefftfilt);
    continue;
  elseif isequal(filttypes{i1}, 'but')
    sel2 = 1:5;
    sel3 = 2:4; % order 8 may become unstable, and thus requires an instabilityfix
  elseif isequal(filttypes{i1}, 'firws')
    sel2 = find(~contains(filtdirs, 'twopass')); % this leads to a filter that is not stable
    sel3 = 1; % the low number orders do not make sense at all for the finite impulse filters.
  else
    sel2 = 1:numel(filtdirs);
    sel3 = 1;
  end
  for i2 = sel2
    for i3 = sel3
      tmp = filtorders{i3};
      if isempty(tmp)
        tmp = 'defaultorder';
      elseif isnumeric(tmp)
        tmp = sprintf('order %d', tmp);
      end
      opts{end+1}   = sprintf('%s_%s_%s', filttypes{i1}, filtdirs{i2}, tmp); 
      result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, filtorders{i3}, filttypes{i1}, filtdirs{i2}, instabilityfix, df, wintype, dev, plotfiltresp, usefftfilt);
    end
  end
end

% result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, 8, 'but'      , 'onepass'                  , 'split', [], [], [], [], []); % this one is instable
% result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, 8, 'but'      , 'onepass-reverse'          , 'split', [], [], [], [], []);
% result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, 8, 'but'      , 'twopass'                  , 'split', [], [], [], [], []);
% result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, 8, 'but'      , 'twopass-reverse'          , 'split', [], [], [], [], []);
% result{end+1} = ft_preproc_bandpassfilter(dat, Fs, Fbp, 8, 'but'      , 'twopass-average'          , 'split', [], [], [], [], []);

% all iterations were done with (slightly) different options, hence the results should not be equal
for i=1:numel(result)
  for j=(i+1):numel(result)
    assert(~isequal(result{i}, result{j}), 'the results %d and %d should not be equal', i, j);
  end
end

for i=1:size(result{1},1)
  for k=1:numel(result)
    for m=(k+1):numel(result)
      b(k,m) = result{k}(i,:)/result{m}(i,:);
      b(m,k) = result{m}(i,:)/result{k}(i,:);
    end
    B(:,:,i) = b;
  end
end
n = numel(result);
figure;imagesc((mean(B,3)+mean(B,3)')/2);
set(gca, 'xtick', 1:n, 'ytick', 1:n, 'xticklabel', opts', 'yticklabel', opts', 'ticklabelinterpreter', 'none');
set(gcf, 'position', [230 47 993 750]);
colorbar
axis equal;axis tight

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
compare_with_reference(testCase, 'ft_preproc_bandpassfilter');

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
fname = 'ft_preproc_bandpassfilter';
% Butterworth filters of a higher order are ill-conditioned in transfer-function form: the
% output is sensitive to rounding in the coefficients, which differ in the last bits from
% MATLAB. The reduced or split filters of the instabilityfix are close to unstable and their
% output is numerically meaningless in all implementations, so only the path (error
% status, number, size and class of the outputs) is compared for them.
compare_with_reference(testCase, fname, 'backend', 'julia', 'labels', '^(?!(edge_|(but_.*order4$|but_twopass_single|but_order10_unstable)))', 'abstol', 1e-9);
compare_with_reference(testCase, fname, 'backend', 'julia', 'labels', '^but_twopass_single', 'abstol', 1e-6);
compare_with_reference(testCase, fname, 'backend', 'julia', 'labels', '^but_.*order4$', 'abstol', 1e-2);
compare_with_reference(testCase, fname, 'backend', 'julia', 'labels', '^but_order10_unstable', 'abstol', 100);
% the edge cases; complex data, and the documented differences in the error status (integer
% and empty data), are excluded
compare_with_reference(testCase, 'ft_preproc_bandpassfilter', 'backend', 'julia', 'labels', '^edge_(?!(complex|nochan|nosample|large|single))', 'abstol', 1e-6);
compare_with_reference(testCase, 'ft_preproc_bandpassfilter', 'backend', 'julia', 'labels', '^edge_large', 'abstol', 1e4);
compare_with_reference(testCase, 'ft_preproc_bandpassfilter', 'backend', 'julia', 'labels', '^edge_single', 'abstol', 1e-6);
% complex data is not supported by the Julia implementation; it gives a clear error
compare_with_reference(testCase, 'ft_preproc_bandpassfilter', 'backend', 'julia', 'labels', '^edge_complex', 'expecterror', 'complex-valued data is not supported');
