# preproc/julia

Work in progress: a Julia backend for the `preproc` module, behind gateway
functions that keep the MATLAB toolbox working unchanged. See the porting plan
for the full description of the phases.

## Toolchain (to be filled in after running the check scripts)

| Component   | Version / state |
| ----------- | --------------- |
| MATLAB      | R2025b (Intel Mac) |
| Julia       | 1.13.4 (x64), used throughout |
| Mex.jl      | _fill in_ |
| MATLAB.jl   | _fill in_ |
| FFTW.jl     | _fill in_ |
| DSP.jl      | _not yet installed_ |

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
