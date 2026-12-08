"""
    FieldTrip

Julia implementations of functions of the MATLAB toolbox FieldTrip, with a submodule per
FieldTrip module:

- `FieldTrip.Preproc`: the functions of the `preproc` module (`ft_preproc_*`);
- `FieldTrip.Specest`: functions of the `specest` module (`ft_specest_*`), so far
  `mtmfft`, `mtmconvol`, `wavelet`, `neuvar` and `hilbert`;
- `FieldTrip.Shared`: helpers that the submodules share (options, warnings, threads),
  the counterpart of `fieldtrip/utilities`.

The functions are called from MATLAB through [`mexcall`](@ref) (see
`preproc/private/ft_julia_call.m`), and can be used directly in Julia, e.g.
`FieldTrip.Preproc.bandpassfilter(dat, 1000, [1 40]; type="firws")`.
"""
module FieldTrip

include("Shared/Shared.jl")
include("Preproc/Preproc.jl")
include("Specest/Specest.jl")

using .Shared: setthreads, _WARNINGS, _COLLECT

include("mexcall.jl")

end # module
