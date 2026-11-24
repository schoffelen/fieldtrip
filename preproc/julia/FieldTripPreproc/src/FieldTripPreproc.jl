"""
    FieldTripPreproc

Julia implementations of the functions in the FieldTrip `preproc` module. They are
called from MATLAB through the gateway functions `ft_preproc_*` (see
`preproc/private/ft_julia_call.m`), which parse the options on the MATLAB side and
pass plain, explicit arguments.

Conventions for functions that are called from MATLAB:

- the data is a matrix with channels in rows and samples in columns, as in MATLAB;
- the element type of the output is the same as that of the input (`single` stays
  `single`), unless stated otherwise;
- NaNs are propagated (or ignored, where the MATLAB original does so);
- a function with several outputs returns them in a `Vector{Any}` (a cell-array in
  MATLAB), a function with one output returns the array itself;
- the result is always a plain `Array`, never a lazy wrapper such as `Transpose`,
  a view or a range, because those arrive in MATLAB as a `struct`;
- errors are thrown as Julia exceptions; `ft_julia_call` turns them into MATLAB errors.
"""
module FieldTripPreproc

using DSP
using FFTW
using LinearAlgebra
using Statistics

export rectify, derivative, polyremoval, detrend, baselinecorrect, standardize, rereference,
       padding, medfilt1, medianfilter, slidingrange, smooth

include("util.jl")
include("rectify.jl")
include("derivative.jl")
include("polyremoval.jl")
include("standardize.jl")
include("rereference.jl")
include("padding.jl")
include("medianfilter.jl")
include("slidingrange.jl")
include("smooth.jl")

end # module
