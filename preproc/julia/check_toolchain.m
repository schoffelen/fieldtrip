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

% a matrix comes back as a matrix of the same size and values
B = jl.call('transpose', A);
result.roundtrip_matrix_ok = isequal(B, A');
fprintf('round trip mat : %d\n', result.roundtrip_matrix_ok);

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
