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
       padding, medfilt1, medianfilter, slidingrange, smooth,
       hilbert, denoise, dftfilter, resample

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
include("signal.jl")
include("hilbert.jl")
include("denoise.jl")
include("dftfilter.jl")
include("resample.jl")

"""
    mexcall(fname, args...)

Calls `FieldTripPreproc.<fname>(args...)` on behalf of `ft_julia_call` in MATLAB, and
returns `Any[true, result]`, or `Any[false, message]` if the function throws an error.

Errors must not cross the Mex.jl boundary: Mex.jl converts a Julia exception into a
MATLAB MException using temporary mxArrays that are wrapped as owned by Julia. MATLAB
frees those at the end of the MEX call, and Julia frees them again when its garbage
collector runs the finalizers, at a later and unrelated call, which crashes MATLAB.
"""
function mexcall(fname::AbstractString, args...)
    try
        f = getfield(FieldTripPreproc, Symbol(fname))
        return Any[true, f(args...)]
    catch err
        return Any[false, sprint(showerror, err)]
    end
end

end # module
