"""
    Preproc

Julia implementations of the functions in the FieldTrip `preproc` module. They are
called from MATLAB through the gateway functions `ft_preproc_*` (see
`preproc/private/ft_julia_call.m`). They take the required input arguments of the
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

export rectify, derivative, polyremoval, detrend, baselinecorrect, standardize, rereference,
       padding, medfilt1, medianfilter, slidingrange, smooth,
       hilbert, denoise, dftfilter, resample,
       lowpassfilter, highpassfilter, bandpassfilter, bandstopfilter

include("util.jl")
include("threads.jl")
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

"""
    mexcall(fname, args, options=Any[])

Calls `preproc.<fname>(args...; options...)` on behalf of `ft_julia_call` in
MATLAB. `args` are the required input arguments and `options` the optional input
arguments as key-value pairs, both as a cell-array in MATLAB. As with `ft_getopt` in
MATLAB, an option with an empty value (`[]` or `''`) is not passed, so that the default
is used. Returns `Any[true, result, warnings]`, or `Any[false, message, warnings]` if the
function throws an error, where `warnings` are the warnings that the function gave, as
identifier and message pairs, for `ft_warning` in MATLAB.

Errors must not cross the Mex.jl boundary: Mex.jl converts a Julia exception into a
MATLAB MException using temporary mxArrays that are wrapped as owned by Julia. MATLAB
frees those at the end of the MEX call, and Julia frees them again when its garbage
collector runs the finalizers, at a later and unrelated call, which crashes MATLAB.
"""
function mexcall(fname::AbstractString, args, options=Any[])
    t0 = time_ns()
    empty!(_WARNINGS)
    _COLLECT[] = true
    try
        f  = getfield(Preproc, Symbol(fname))
        kw = _keywords(options)
        _checkkeywords(f, fname, kw)
        a  = _arglist(args)
        t1 = time_ns()
        out = f(a...; kw...)
        _TIMING[1] = (time_ns() - t1) / 1e9
        return Any[true, out, _warninglist()]
    catch err
        _TIMING[1] = NaN
        return Any[false, sprint(showerror, err), _warninglist()]
    finally
        _COLLECT[] = false
        _TIMING[2] = (time_ns() - t0) / 1e9
    end
end

# the time (in s) of the last call to mexcall: of the function itself, and of the whole
# mexcall (including the conversion of the options); for the benchmarks
const _TIMING = [0.0, 0.0]

# A cell-array arrives as a Vector or Matrix of Any, and a single argument that is not
# in a cell-array as itself.
_arglist(args::AbstractArray{Any}) = vec(args)
_arglist(args) = Any[args]

# key-value pairs to keyword arguments, without the ones with an empty value
function _keywords(options)
    o = options isa AbstractArray{Any} ? vec(options) : Any[options]
    isodd(length(o)) && throw(ArgumentError("the options should be key-value pairs"))
    kw = Pair{Symbol,Any}[]
    for i in 1:2:length(o)
        o[i] isa AbstractString || throw(ArgumentError("the option names should be strings"))
        _isempty(o[i+1]) || push!(kw, Symbol(o[i]) => o[i+1])
    end
    return kw
end

# an informative error for an option that the function does not have
function _checkkeywords(f, fname, kw)
    known = Symbol[]
    for m in methods(f)
        append!(known, Base.kwarg_decl(m))
    end
    bad = [String(k) for (k, _) in kw if !(k in known)]
    isempty(bad) || throw(ArgumentError("unsupported option$(length(bad) > 1 ? "s" : "") for $fname: $(join(bad, ", "))"))
    return nothing
end

_warninglist() = Any[Any[id, msg] for (id, msg) in _WARNINGS]

end # module
