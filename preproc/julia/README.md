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

The Julia code is compared numerically against the output of the original MATLAB
code. This reference data is **not stored in the repository** (about 11 MB per set,
and it depends on the MATLAB version and on which signal processing functions are
used). Everyone generates it on their own setup:

    cd <fieldtrip>/preproc/julia
    make_reference('signal', 'compat')   % uses the drop-in functions in external/signal
    make_reference('signal', 'matlab')   % uses the Signal Processing Toolbox, if licensed

This writes `reference/<signal>/ft_preproc_<name>.mat`, in a folder that is ignored by
git. Run it again with `'mode', 'verify'` to check that the data is reproducible on
your setup. The `compat` set is the default at the Donders; the two sets differ
slightly because the signal processing functions are different implementations
(up to about 1e-2 for the FIR filters and 1e-3 for the `'resample'` method).

- `preproc_cases.m` defines the test cases (inputs, with fixed random seeds) for all
  `ft_preproc_*` functions. The online functions are defined as sequences of calls.
- `make_reference.m` runs the cases and writes the reference files.
- Each reference file contains `labels`, `output` (per case the cell-array of output
  arguments), `errors` (per case the error message, empty if there was none) and
  `meta` (MATLAB version, date, FieldTrip commit, which implementation of the signal
  processing functions was used).

## Calls leaving preproc

To be filled in: inventory of the functions outside `preproc` that the MATLAB
code calls (see the plan, section "Dependencies outside preproc").

## Known issues in the original code

- `ft_preproc_polyremoval` with `flag=true` calls a function `standardise` that does
  not exist in FieldTrip, so this option errors. It is therefore not part of the test
  cases.
