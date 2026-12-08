# julia

Work in progress: the Julia package `FieldTrip`, with Julia implementations of functions
of the MATLAB toolbox, one submodule per FieldTrip module.

    julia/FieldTrip/src/FieldTrip.jl     the package (module FieldTrip), and mexcall.jl, the entry point for MATLAB
    julia/FieldTrip/src/Shared/          helpers shared by the submodules (FieldTrip.Shared)
    julia/FieldTrip/src/Preproc/         the preproc module (FieldTrip.Preproc), see preproc/julia/README.md
    julia/FieldTrip/src/Specest/         specest: mtmfft, mtmconvol, wavelet, neuvar, hilbert, irasa (FieldTrip.Specest), see specest/julia/README.md
    julia/FieldTrip/test/                the Julia unit tests

Install the dependencies once per Julia version (`setup.jl` adds them to `Project.toml`
and writes a `Manifest.toml`, which is ignored by git), and run the tests:

    julia julia/setup.jl
    julia --project=julia/FieldTrip julia/FieldTrip/test/runtests.jl

In Julia the functions are used as, e.g.,

    using FieldTrip
    dat = FieldTrip.Preproc.bandpassfilter(randn(4, 1000), 1000, [1 40]; type="firws")

From MATLAB they are called through `FieldTrip.mexcall(modname, fname, args, options)` by
`preproc/private/ft_julia_call.m`, see `preproc/julia/README.md`.

## The bridge from MATLAB (Mex.jl and MATLAB.jl)

MATLAB starts Julia in its own process with [Mex.jl](https://github.com/byuflowlab/Mex.jl),
which converts the data with [MATLAB.jl](https://github.com/JuliaInterop/MATLAB.jl). They
are installed in the Julia environment that Julia uses when it is started from MATLAB (the
default environment, e.g. `~/.julia/environments/v1.13`, or the one in `JULIA_PROJECT`),
not in `julia/FieldTrip`, and they have to be installed as a matching pair. Two pairs are
supported:

- the registered packages, Mex.jl 0.1.1 and MATLAB.jl 0.8.4 (`Pkg.add("Mex")`). Mex.jl 0.1.1
  does not build with Julia 1.12 and later without a change in `mexjulia.cpp`, and complex
  arrays are copied from Julia to MATLAB at only about 0.25 GB/s (real arrays 5 GB/s);
- the `fieldtrip` branches of the forks
  [schoffelen/Mex.jl](https://github.com/schoffelen/Mex.jl) and
  [schoffelen/MATLAB.jl](https://github.com/schoffelen/MATLAB.jl) (since 6 Dec 2026):
  MATLAB.jl 0.10, Julia 1.12 and later, and MATLAB's interleaved complex API, with which
  complex arrays are copied as fast as real arrays. Install them with

      using Pkg
      Pkg.add(url = "https://github.com/schoffelen/MATLAB.jl", rev = "fieldtrip")
      Pkg.add(url = "https://github.com/schoffelen/Mex.jl", rev = "fieldtrip")

  On macOS with Xcode 26 MATLAB's `mex` cannot link the MEX function; build it then with
  `deps/build_manual.sh` of Mex.jl (see its README), and copy `mexjulia/jldict.mat` from a
  build by `deps/build.jl`.

In both cases the `mexjulia` folder of Mex.jl has to be on the MATLAB path. The MEX
function of the forks reports the complex API it was built for, `jl.m` puts MATLAB.jl in
the matching mode, and Mex.jl stops with an error if the pair does not match;
`ft_julia_call` then falls back to the MATLAB backend with a warning.
