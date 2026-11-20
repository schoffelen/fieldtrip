function result = check_toolchain

% CHECK_TOOLCHAIN does a MATLAB to Julia round trip through Mex.jl, to verify
% that the toolchain for the Julia backend of the preproc module works.
%
% Use as
%   result = check_toolchain
% It prints a short report and returns the results in a structure.

result = struct();
result.matlab_version = version;
result.matlab_arch    = computer('arch');
fprintf('MATLAB version : %s\n', result.matlab_version);
fprintf('MATLAB arch    : %s\n', result.matlab_arch);

% mexjulia (installed by Mex.jl) must be on the MATLAB path
result.jl_on_path = ~isempty(which('jl.eval')) || ~isempty(which('jl'));
fprintf('jl on path     : %d\n', result.jl_on_path);
if ~result.jl_on_path
  error('the Mex.jl function ''jl'' is not on the MATLAB path; see the Mex.jl README');
end

% the version of the Julia that is embedded in MATLAB
result.julia_version = jl.eval('string(VERSION)');
fprintf('Julia version  : %s\n', result.julia_version);

% round trip: send a matrix to Julia, compute, return the result
A = magic(4);
s = jl.call('sum', A);
result.roundtrip_sum_ok = isequal(double(s), sum(A(:)));
fprintf('round trip sum : %d (Julia %g, MATLAB %g)\n', result.roundtrip_sum_ok, double(s), sum(A(:)));

% a matrix comes back as a matrix of the same size and values. Note that
% functions returning a lazy wrapper (e.g. Julia's transpose, which returns a
% Transpose) arrive in MATLAB as a struct, so permutedims is used here. The
% Julia code for the preproc module should always return plain Arrays.
B = jl.call('permutedims', A);
result.roundtrip_matrix_ok = isequal(B, A');
fprintf('round trip mat : %d\n', result.roundtrip_matrix_ok);

% a Julia function with a keyword argument (cumsum on a matrix needs dims)
try
  C = jl.callkw('cumsum', 1, A, 'dims', int64(1));
  result.roundtrip_kwarg_ok = isequal(C, cumsum(A, 1));
catch err
  result.roundtrip_kwarg_ok = false;
  fprintf('keyword call   : FAILED (%s)\n', strtok(err.message, newline));
end
fprintf('round trip kw  : %d\n', result.roundtrip_kwarg_ok);

% packages needed later
pkgs = {'FFTW', 'DSP'};
for i=1:numel(pkgs)
  try
    jl.eval(sprintf('using %s', pkgs{i}));
    result.(pkgs{i}) = true;
  catch err
    result.(pkgs{i}) = false;
    fprintf('using %-4s     : FAILED (%s)\n', pkgs{i}, strtok(err.message, newline));
  end
  if result.(pkgs{i})
    fprintf('using %-4s     : OK\n', pkgs{i});
  end
end
