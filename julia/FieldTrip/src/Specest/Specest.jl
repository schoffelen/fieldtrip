"""
    FieldTrip.Specest

Julia implementations of functions of the FieldTrip `specest` module: `mtmfft`,
`mtmconvol`, `wavelet`, `neuvar` and `hilbert` (ports of the `ft_specest_*` functions
with these names; `hilbert` is not exported, because `FieldTrip.Preproc.hilbert` is).
`tfr` (convolution in the time domain, the slow equivalent of `mtmconvol`) is not
ported, and neither is `fitparametric` (yet). They take the data (channels by samples) and the time axis
positionally, and the options as keyword arguments with the names and defaults of the
MATLAB functions, and return all outputs that the MATLAB function defines for these
options in a `Vector{Any}`. They are not called by `specest` itself, only by the test
tools in `specest/julia` (through `FieldTrip.mexcall`), to compare them with the MATLAB
originals; the reference is the Signal Processing Toolbox (`dpss`, `window`).

The polynomial removal and the padding use `FieldTrip.Preproc`; the polynomial is
fitted on a standardized time axis (the default of `Preproc.polyremoval`), whereas the
MATLAB functions use an older copy of `ft_preproc_polyremoval` with the unscaled time
axis. The removed polynomial is the same up to rounding.
"""
module Specest

using FFTW
using LinearAlgebra
using Statistics: var, median
using ..Shared
using ..Preproc: polyremoval, padding, derivative, _round, _fft_real, _polyphase_setup, _polyphase!, _rat
import ..Preproc

export mtmfft, mtmconvol, wavelet, neuvar, irasa

include("tapers.jl")
include("adaptspec.jl")
include("common.jl")
include("wavelet.jl")
include("mtmconvol.jl")
include("mtmfft.jl")
include("neuvar.jl")
include("hilbert.jl")
include("irasa.jl")

end # module
