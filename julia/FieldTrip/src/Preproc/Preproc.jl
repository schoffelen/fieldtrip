"""
    FieldTrip.Preproc

Julia implementations of the functions in the FieldTrip `preproc` module. They are
called from MATLAB through the gateway functions `ft_preproc_*` (see
`preproc/private/ft_julia_call.m` and `FieldTrip.mexcall`). They take the required input arguments of the
MATLAB original as positional arguments, and its optional input arguments as keyword
arguments with the same names and defaults; an empty value (`[]` from MATLAB) means the
default, as with `ft_getopt`.

Conventions for functions that are called from MATLAB:

- the data is a matrix with channels in rows and samples in columns, as in MATLAB;
- the element type of the output is the same as that of the input (`single` stays
  `single`), unless stated otherwise;
- NaNs are propagated (or ignored, where the MATLAB original does so);
- a function with several outputs returns them in a `Vector{Any}` (a cell-array in
  MATLAB), a function with one output returns the array itself;
- the result is always a plain `Array`, never a lazy wrapper such as `Transpose`,
  a view or a range, because those arrive in MATLAB as a `struct`;
- errors are thrown as Julia exceptions; `ft_julia_call` turns them into MATLAB errors;
- warnings are given with `_warn`, and with `ft_warning` in MATLAB.
"""
module Preproc

using DSP
using FFTW
using LinearAlgebra
using Statistics
using ..Shared

export rectify, derivative, polyremoval, detrend, baselinecorrect, standardize, rereference,
       padding, medfilt1, medianfilter, slidingrange, smooth,
       hilbert, denoise, dftfilter, resample,
       lowpassfilter, highpassfilter, bandpassfilter, bandstopfilter

include("rectify.jl")
include("derivative.jl")
include("polyremoval.jl")
include("standardize.jl")
include("rereference.jl")
include("padding.jl")
include("medianfilter.jl")
include("slidingrange.jl")
include("smooth.jl")
include("signal.jl")
include("hilbert.jl")
include("denoise.jl")
include("dftfilter.jl")
include("resample.jl")
include("filters.jl")

# Complex-valued data is not supported (except by rectify): a method per function for
# complex data that throws a clear error, instead of a MethodError. This only depends
# on the type of the data, so there is no cost for real data. Remove the function from
# this list when complex support is added to it.
# padding is not in this list: it accepts complex data (ft_preprocessing removes the padding
# after the Hilbert transform)
const _ComplexIn = Union{Complex,AbstractVecOrMat{<:Complex}}
for f in (:derivative, :polyremoval, :detrend, :baselinecorrect, :standardize, :rereference,
          :medfilt1, :medianfilter, :slidingrange, :smooth, :hilbert, :denoise,
          :dftfilter, :resample, :lowpassfilter, :highpassfilter, :bandpassfilter, :bandstopfilter)
    @eval $f(dat::_ComplexIn, args...; kwargs...) = _nocomplex($(string(f)))
end
# the reference signal of denoise
denoise(dat::DataIn, refdat::_ComplexIn; kwargs...) = _nocomplex("denoise")

end # module
