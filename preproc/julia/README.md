# preproc/julia

Work in progress: a Julia backend for the `preproc` module, behind gateway
functions that keep the MATLAB toolbox working unchanged. See the porting plan
for the full description of the phases.

## Toolchain

| Component   | Version / state |
| ----------- | --------------- |
| MATLAB      | R2025b Update 5 (25.2.0.3177638), maci64 (Intel Mac) |
| Julia       | 1.13.4 (x86_64), used throughout |
| Mex.jl      | 0.1.1 (requires MATLAB.jl 0.8.x) |
| MATLAB.jl   | 0.8.4 |
| FFTW.jl     | 1.10.0 |
| DSP.jl      | 0.8.7 |

Verified with the check scripts: Julia is embedded in MATLAB through Mex.jl
(`jl.eval`, `jl.call`), a `sum` and a `permutedims` round trip return the correct
results, and FFTW and DSP load.

Notes:

- Functions that return a lazy wrapper (e.g. `transpose`, which returns a
  `Transpose`) arrive in MATLAB as a `struct`. Julia code called from MATLAB must
  return plain `Array`s.
- Mex.jl 0.1.1 pins MATLAB.jl to 0.8.x, so MATLAB.jl stays at 0.8.4 for now.

## Check scripts

- `check_toolchain.jl`: run from a terminal with `julia check_toolchain.jl`.
  Reports the Julia version and architecture, and which of MATLAB.jl, Mex.jl,
  FFTW.jl and DSP.jl can be loaded.
- `check_toolchain.m`: run from MATLAB (`check_toolchain`). Reports the MATLAB
  version and architecture, and does a MATLAB to Julia round trip through
  Mex.jl (`jl.eval`, `jl.call`).

## Reference data

Numerical reference outputs of the original MATLAB code (Phase 0) are stored in
`reference/`.

## Calls leaving preproc

To be filled in: inventory of the functions outside `preproc` that the MATLAB
code calls (see the plan, section "Dependencies outside preproc").
