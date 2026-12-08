# The entry point for MATLAB

# the submodules whose functions can be called from MATLAB
const _MODULES = (:Preproc, :Specest)

"""
    mexcall(modname, fname, args, options=Any[])

Calls `FieldTrip.<modname>.<fname>(args...; options...)` on behalf of `ft_julia_call`
in MATLAB, e.g. `mexcall("Preproc", "rectify", Any[dat])`. `args` are the required input
arguments and `options` the optional input arguments as key-value pairs, both as a
cell-array in MATLAB. As with `ft_getopt` in MATLAB, an option with an empty value (`[]`
or `''`) is not passed, so that the default is used. Returns `Any[true, result,
warnings]`, or `Any[false, message, warnings]` if the function throws an error, where
`warnings` are the warnings that the function gave, as identifier and message pairs, for
`ft_warning` in MATLAB.

Errors must not cross the Mex.jl boundary: Mex.jl converts a Julia exception into a
MATLAB MException using temporary mxArrays that are wrapped as owned by Julia. MATLAB
frees those at the end of the MEX call, and Julia frees them again when its garbage
collector runs the finalizers, at a later and unrelated call, which crashes MATLAB.
"""
function mexcall(modname::AbstractString, fname::AbstractString, args, options=Any[])
    t0 = time_ns()
    empty!(_WARNINGS)
    _COLLECT[] = true
    try
        m  = Symbol(modname)
        m in _MODULES || throw(ArgumentError("unknown FieldTrip module $modname"))
        f  = getfield(getfield(FieldTrip, m), Symbol(fname))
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
        Shared._isempty(o[i+1]) || push!(kw, Symbol(o[i]) => o[i+1])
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
