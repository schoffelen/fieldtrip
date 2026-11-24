# preproc/julia

Work in progress: a Julia backend for the `preproc` module, behind gateway
functions that keep the MATLAB toolbox working unchanged. See the porting plan
for the full description of the phases.

## Layout

    preproc/ft_preproc_<name>.m      gateways (generated, do not edit)
    preproc/matlab/                  the original MATLAB implementations
    preproc/matlab/private/          their private helpers (moved down with them)
    preproc/private/                 helper of the gateways (ft_preproc_dispatch)
    preproc/julia/                   Julia package, test cases, reference tools

The gateways have the same signature as the originals with a `varargin` appended
(`ft_preproc_dftfilter` and `ft_preproc_slidingrange` already had one). They select
the implementation with an optional trailing key-value pair:

    dat = ft_preproc_smooth(dat, n, [], 'backend', 'matlab')   % default
    dat = ft_preproc_smooth(dat, n, [], 'backend', 'julia')    % only for the ported functions

All preceding positional arguments have to be given (`[]` for the defaults). The
gateways are generated from the originals with `python3 preproc/julia/make_gateways.py`;
re-run it after changing the signature or the help of an original. `preproc/matlab/`
is deliberately not on the MATLAB path (it contains functions with the same names as
the gateways); the originals are reached through `private/ft_preproc_dispatch.m`.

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

## Julia package and bridge

The Julia code is the package `FieldTripPreproc` in `preproc/julia/FieldTripPreproc/`.
Install its dependencies once per Julia version (`setup.jl` adds them to `Project.toml` and writes a `Manifest.toml`,
which is ignored by git):

    julia preproc/julia/setup.jl
    julia --project=preproc/julia/FieldTripPreproc preproc/julia/FieldTripPreproc/test/runtests.jl   # Julia unit tests

`preproc/private/ft_julia_call.m` starts the Julia that is embedded in MATLAB (Mex.jl)
at the first call, activates the package environment, loads the package, and keeps the
session alive. The functions are called through `FieldTripPreproc.mexcall`, which catches
Julia errors and returns them as a message; `ft_julia_call` re-raises them as MATLAB errors
(identifier `FieldTrip:preproc:julia`). A Julia exception must never reach Mex.jl itself:
its conversion into a MATLAB MException leaves Julia-owned wrappers around mxArrays that
MATLAB frees at the end of the MEX call, and Julia's garbage collector frees them again at
a later, unrelated call, which crashes MATLAB (bus error in `mxDestroyArray` from
`run_finalizer`). Any new Julia code that is called from MATLAB should go through
`mexcall`, or catch its own errors (as the start-up code does). If Julia or the package is not available, the `'julia'`
backend warns (same identifier) and falls back to the `'matlab'` backend.
`ft_preproc_dispatch.m` lists the ported functions (`juliaported`); the others give a
'not implemented yet' error for `'backend', 'julia'`. Ported so far: `rectify`
(smoke test of the bridge), `derivative`, `detrend`, `polyremoval`, `baselinecorrect`,
`standardize`, `rereference`, `padding`, `medianfilter`, `slidingrange`, `smooth`
(not its `'regsmooth'` option), `hilbert`, `denoise`, `dftfilter` and `resample`. For
`resample` the Julia code reproduces either the Signal Processing Toolbox or the
replacements in `external/signal`, whichever the original would use (the dispatch passes
`'matlab'` or `'compat'`); these differ in the normalisation of the anti-aliasing filter. The options (defaults,
`[]`) are handled on the MATLAB side (`juliaargs` in the dispatch); a Julia function with
several outputs returns a `Vector{Any}`.

Compare the Julia backend with the reference data, e.g. from MATLAB in `preproc/julia`:

    compare_with_reference([], 'ft_preproc_rectify', 'backend', 'julia')
    compare_with_reference([], 'ft_preproc_detrend', 'backend', 'julia', 'report', true)

The `report` option prints the maximum difference with the reference for every case and
output instead of checking, which is how the tolerances are chosen.

Conventions for the Julia functions: channels by samples matrices as in MATLAB, same
element type out as in, NaNs propagate, and plain `Array`s as output (see the notes
above).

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

Number of calls in `preproc/matlab/*.m` and `preproc/matlab/private/*.m` (grep):

| Function | Calls | Where it lives |
| -------- | ----- | -------------- |
| `ft_error`, `ft_warning`, `ft_info`, `ft_notification`, `ft_notice`, `ft_debug` | 65, 62, 19, 16, 3, 3 | copies in `preproc/matlab/private/`, originals in `utilities/` |
| `nearest`, `istrue`, `keyval`, `fixname`, `ft_platform_supports`, `ft_version` | 14, 10, 3, 2, 7, 1 | copies in `preproc/matlab/private/`, originals in `utilities/` |
| `ft_getopt` | 9 | `utilities/` only (`ft_preproc_dftfilter`, private `isalmostequal`) |
| `ft_hastoolbox`, `ft_defaults` | 2, 3 | `utilities/ft_hastoolbox.m`, root `ft_defaults.m` |

Signal Processing Toolbox functions called: `butter`, `filtfilt`, `fir1`, `firls`,
`hilbert`, `resample`, `downsample` (drop-ins in `external/signal/`), `medfilt1` and
`fftfilt` (no drop-in). The counts differ slightly from the plan because they now also
include the calls between the `ft_preproc_*` functions themselves, which go through
the gateways (default backend `'matlab'`).

## Known issues in the original code

- `ft_preproc_polyremoval` with `flag=true` calls a function `standardise` that does
  not exist in FieldTrip, so this option errors. It is therefore not part of the test
  cases.

## Polynomial removal: the default of the flag

`ft_preproc_polyremoval` (and with it `ft_preproc_detrend`) standardises the time axis,
from which the polynomial basis functions are made, by default (`flag` = true). Without
it the estimate is so ill-conditioned for high orders and many samples that the polynomial
is not removed properly, in the MATLAB original as well as in the Julia code. The data with
the polynomial removed is the same for both settings (except for numerical precision), but
the weights `beta` and the basis functions `x` differ. The default used to be false. Because
`ft_preproc_detrend` calls `ft_preproc_polyremoval`, its reference data has to be regenerated
after this change.
