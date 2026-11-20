function check_perturbation

% CHECK_PERTURBATION verifies that COMPARE_WITH_REFERENCE can actually fail. It
% shadows FT_PREPROC_SMOOTH with a version that adds a tiny offset (1e-12) to the
% output, and checks that the comparison (1) fails with zero tolerance, (2) fails with
% a tolerance that is too small, and (3) passes with a sufficient tolerance.
%
% See also COMPARE_WITH_REFERENCE

fname = 'ft_preproc_smooth';
orig  = str2func(fname);           % handle bound to the original function
setappdata(0, 'preproc_perturbation_orig', orig);

tmp = tempname;
mkdir(tmp);
cleanup = onCleanup(@() cleanupfun(tmp));
fid = fopen(fullfile(tmp, [fname '.m']), 'w');
fprintf(fid, 'function varargout = %s(varargin)\n', fname);
fprintf(fid, 'orig = getappdata(0, ''preproc_perturbation_orig'');\n');
fprintf(fid, '[varargout{1:max(nargout,1)}] = orig(varargin{:});\n');
fprintf(fid, 'varargout{1} = varargout{1} + 1e-12;\n');
addpath(tmp);
fclose(fid);
rehash;
assert(strcmp(which(fname), fullfile(tmp, [fname '.m'])), 'the perturbed function does not shadow the original');

failed = @(varargin) ~passes(varargin{:});

r1 = failed(fname);                       % exact comparison
r2 = failed(fname, 'abstol', 1e-14);      % tolerance below the perturbation
r3 = passes(fname, 'abstol', 1e-10);      % tolerance above the perturbation

fprintf('exact comparison fails (expected):          %d\n', r1);
fprintf('too small tolerance fails (expected):       %d\n', r2);
fprintf('sufficient tolerance passes (expected):     %d\n', r3);
if r1 && r2 && r3
  fprintf('perturbation check OK\n');
else
  error('perturbation check FAILED');
end

function ok = passes(fname, varargin)
try
  compare_with_reference([], fname, varargin{:});
  ok = true;
catch
  ok = false;
end

function cleanupfun(tmp)
rmpath(tmp);
rmdir(tmp, 's');
rmappdata(0, 'preproc_perturbation_orig');
