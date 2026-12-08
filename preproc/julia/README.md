# preproc/julia

Work in progress: a Julia backend for the `preproc` module, behind gateway
functions that keep the MATLAB toolbox working unchanged. See the porting plan
for the full description of the phases.

## Layout

    preproc/ft_preproc_<name>.m      gateways (generated, do not edit)
    preproc/matlab/                  the original MATLAB implementations
    preproc/matlab/private/          their private helpers (moved down with them)
    preproc/private/                 helpers of the gateways (ft_preproc_dispatch, fixvarargin)
    preproc/julia/                   test cases, reference and comparison tools
    julia/FieldTrip/src/Preproc/     the Julia code (FieldTrip.Preproc), see julia/README.md

The changed originals take their required input arguments positionally, and their optional
input arguments as key-value pairs, read with `ft_getopt`. The gateways have the same
required input arguments, followed by a `varargin`. For backward compatibility they
also accept the optional input arguments positionally (legacy style, `[]` to skip
an argument if default is requested), and convert them into key-value pairs with `private/fixvarargin.m`.
The implementation is selected with the optional key-value pair `'backend'`, which can
only be combined in a function call with key-value pairs, not with positional arguments:

    dat = ft_preproc_bandpassfilter(dat, Fs, Fbp, [], 'firws')                          % legacy, always 'matlab'
    dat = ft_preproc_bandpassfilter(dat, Fs, Fbp, 'type', 'firws')                      % default 'matlab'
    dat = ft_preproc_bandpassfilter(dat, Fs, Fbp, 'type', 'firws', 'backend', 'julia')  % only for the ported functions

In FieldTrip, the backend is selected with `cfg.backend = 'matlab'` (default) or
`'julia'` in the functions that call `private/preproc.m` or the `ft_preproc_*`
functions directly (e.g. `ft_preprocessing`, `ft_timelockanalysis`,
`ft_resampledata`); `preproc.m` passes it on to every `ft_preproc_*` call. The copies of
`ft_preproc_*` functions in the private folders of other modules (e.g. `specest`) are the
MATLAB originals, without a backend switch.

The gateways are generated from the originals with `python3 preproc/julia/make_gateways.py`;
re-run it after changing the signature, the options or the help of an original. The
names of the options, and their order as positional arguments, are taken from the
`ft_getopt(varargin, ...)` calls in the original, in the order in which they appear.
`preproc/matlab/` is deliberately not on the MATLAB path (it contains functions with
the same names as the gateways); the originals are reached through
`private/ft_preproc_dispatch.m`.

## Toolchain

| Component   | Version / state |
| ----------- | --------------- |
| MATLAB      | R2025b Update 5 (25.2.0.3177638), maci64 (Intel Mac) |
| Julia       | 1.13.4 (x86_64), used throughout |
| Mex.jl      | fork 0.2.0-DEV (github.com/schoffelen/Mex.jl, branch `fieldtrip`), MEX function built for the interleaved complex API |
| MATLAB.jl   | fork 0.10.1-DEV (github.com/schoffelen/MATLAB.jl, branch `fieldtrip`) |
| FFTW.jl     | 1.10.0 |
| DSP.jl      | 0.8.7 |

Verified with the check scripts: Julia is embedded in MATLAB through Mex.jl
(`jl.eval`, `jl.call`), a `sum` and a `permutedims` round trip return the correct
results, and FFTW and DSP load.

Notes:

- Functions that return a lazy wrapper (e.g. `transpose`, which returns a
  `Transpose`) arrive in MATLAB as a `struct`. Julia code called from MATLAB must
  return plain `Array`s.
- Mex.jl and MATLAB.jl are used from the `fieldtrip` branches of the forks
  schoffelen/Mex.jl and schoffelen/MATLAB.jl (since 5-6 Dec 2026), see `julia/README.md`:
  MATLAB.jl 0.10 (the registered Mex.jl 0.1.1 pins 0.8.x and is not maintained), Julia
  1.12 and later, and MATLAB's interleaved complex API (complex arrays from Julia to MATLAB
  at ~5 GB/s instead of ~0.25 GB/s). The registered pair (Mex.jl 0.1.1 + MATLAB.jl 0.8.4)
  still works.

## Julia package and bridge

The Julia code is the submodule `FieldTrip.Preproc` of the Julia package `FieldTrip` in
`julia/FieldTrip/` (until 4 Dec 2026 the standalone package `Preproc` in
`preproc/julia/preproc/`). Install its dependencies once per Julia version (`setup.jl` adds
them to `Project.toml` and writes a `Manifest.toml`, which is ignored by git):

    julia julia/setup.jl
    julia --project=julia/FieldTrip julia/FieldTrip/test/runtests.jl   # Julia unit tests

`preproc/private/ft_julia_call.m` starts the Julia that is embedded in MATLAB (Mex.jl)
at the first call, activates the package environment, loads the package, and keeps the
session alive. The functions are called through `FieldTrip.mexcall`, which catches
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
(not its `'regsmooth'` option), `hilbert`, `denoise`, `dftfilter`, `resample`, and the
filters `lowpassfilter`, `highpassfilter`, `bandpassfilter` and `bandstopfilter` (all filter
types and directions, `instabilityfix` and `usefftfilt`; not `plotfiltresp`). Where the
Signal Processing Toolbox and its replacements in `external/signal` differ (`resample`,
`fir1`, `butter`, `filtfilt`, `firls`), the Julia code reproduces whichever the original
would use: the dispatch passes the option `variants` with `'matlab'` or `'compat'` per
function.

The options are handled in Julia. The Julia functions take the required input arguments
of the original positionally, and its optional input arguments as keyword arguments with
the same names and defaults, e.g. `bandpassfilter(dat, Fs, Fbp; type="firws")`.
`ft_julia_call` passes the required arguments and the key-value pairs from the gateway as
two cell-arrays to `mexcall`, which calls the function with the key-value pairs as keyword
arguments. As with `ft_getopt`, an empty value (`[]`) means the default, and an option
that the function does not have gives an error. Boolean options can also be `'yes'` or
`'no'`, as with `istrue`. The Julia functions give their warnings (e.g. "data contains NaN
values", `firws:filterOrderLow`) with `_warn`; `mexcall` returns them to `ft_julia_call`,
which gives them with `ft_warning`, also when the function then errors. The `ft_info`
messages of `firws` are not given. A Julia function with several outputs returns a
`Vector{Any}`; a named tuple arrives in MATLAB as a structure (the state of
`standardize`), and a structure arrives in Julia as a `Dict`. Errors that are raised in
Julia lose their MATLAB identifier and have `FieldTrip:preproc:julia`.

Threads: in MATLAB, Julia runs with one thread (and no interactive thread), also if
`JULIA_NUM_THREADS` is set. Mex.jl starts Julia without its signal handlers, and Julia's
garbage collector needs those to stop the other threads (a safepoint is a memory page that
is made unreadable), so with more threads MATLAB crashes (bus error) when the garbage
collector runs while Julia code runs in parallel; an idle interactive thread crashes MATLAB
at exit in the same way. Before every call `ft_julia_call` passes `maxNumCompThreads` to
`FieldTrip.setthreads`, which sets the number of BLAS threads (OpenBLAS has its own threads),
so that BLAS uses as many threads as MATLAB. Outside MATLAB, the filters, `smooth` and
`resample` (and in `FieldTrip.Specest` the tapers of `mtmfft` and the frequencies and
tapers of `mtmconvol`, `wavelet` and `hilbert`) split their loops over the Julia threads,
all of them unless `FieldTrip.setthreads` sets fewer
(`_parallel_ranges` in `julia/FieldTrip/src/Shared/threads.jl`), with a result that is identical to that with one
thread; threaded BLAS (e.g. `detrend`, `dftfilter`) may differ in the last bit. The Julia
unit tests can be run with threads with `julia -t 4 --project=...`.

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

- The old `ft_preproc_polyremoval` with `flag=true` calls a function `standardise` that does
  not exist in FieldTrip, so this option should error (but was never caught). Therefore, some
  changes were made to the m-file as well.

## Polynomial removal: the default of the flag

`ft_preproc_polyremoval` (and with it `ft_preproc_detrend`) now standardises the time axis,
from which the polynomial basis functions are made, by default (`flag` = true). Without
it (as it was default before) the estimate is so ill-conditioned for higher orders and long time axes,
so that the polynomial is not removed properly, in the MATLAB original as well as in the Julia code.
The data with the polynomial removed is the same for both settings (except for numerical precision), but
the weights `beta` and the basis functions `x` differ. The default used to be false. Because
`ft_preproc_detrend` calls `ft_preproc_polyremoval`, its reference data has to be regenerated
after this change.
