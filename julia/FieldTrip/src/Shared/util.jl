# Small helpers shared by the submodules of FieldTrip.

# Arguments arrive from MATLAB as doubles, also if they are integer-valued.
function _int(x::Real, name::AbstractString)
    isinteger(x) || throw(ArgumentError("$name should be an integer, not $x"))
    return Int(x)
end

# Computations are done in the floating-point type of the data; other types
# (integers) are computed in Float64.
_floattype(::AbstractArray{T}) where {T<:AbstractFloat} = T
_floattype(::AbstractArray) = Float64

# Convert a Float64 result back to the element type of the input (like the
# cast() at the end of the MATLAB functions).
_restore(::Type{T}, x::AbstractArray{Float64}) where {T<:AbstractFloat} = Array{T}(x)
# logical data: as MATLAB's logical() or the assignment into a logical array, nonzero
# is true, and NaN cannot be converted
function _restore(::Type{Bool}, x::AbstractArray{Float64})
    any(isnan, x) && throw(ArgumentError("NaN's cannot be converted to logicals."))
    return x .!= 0
end
function _restore(::Type{T}, x::AbstractArray{Float64}) where {T<:Integer}
    lo, hi = Float64(typemin(T)), Float64(typemax(T))
    return map(v -> isnan(v) ? zero(T) : round(T, clamp(v, lo, hi), RoundNearestTiesAway), x)
end

# Pseudo-inverse with the same tolerance as the MATLAB function pinv:
# max(size(A)) * eps(norm(A)), where norm(A) is the largest singular value.
function _pinv(A::AbstractMatrix{Float64})
    # MATLAB's svd gives NaN singular values for NaN or Inf, and pinv then gives NaN
    all(isfinite, A) || return fill(NaN, size(A, 2), size(A, 1))
    F = svd(A)
    isempty(F.S) && return zeros(size(A, 2), size(A, 1))
    tol  = maximum(size(A)) * eps(maximum(F.S))
    keep = F.S .> tol
    return (F.V[:, keep] * Diagonal(1 ./ F.S[keep])) * F.U[:, keep]'
end

# Mex.jl passes a MATLAB matrix as a Matrix, also a row vector (1 by N), but a column
# vector (N by 1) as a Vector and a scalar as a number. The data of the preproc functions
# is a matrix of channels by samples, so a Vector is N channels with one sample and a
# number is one channel with one sample.
const DataIn = Union{Real,AbstractVecOrMat{<:Real}}
_nocomplex(fname::AbstractString) =
    throw(ArgumentError("complex-valued data is not supported by the Julia implementation of $fname"))

_mat(x::Real) = fill(x, 1, 1)
_mat(x::Complex) = fill(x, 1, 1)
_mat(x::AbstractVector) = reshape(x, :, 1)
_mat(x::AbstractMatrix) = x

# ---------------------------------------------------------------------------------
# Options and warnings, for the functions that are called from MATLAB

# Warnings are given with _warn. When the function is called through mexcall, they are
# collected and returned to MATLAB, where they are given with ft_warning; otherwise they
# are given as Julia warnings.
const _WARNINGS = Tuple{String,String}[]
const _COLLECT  = Ref(false)
const _WARNLOCK = ReentrantLock()   # _warn can be called from tasks on several threads
function _warn(id::AbstractString, msg::AbstractString)
    if _COLLECT[]
        lock(_WARNLOCK) do
            push!(_WARNINGS, (String(id), String(msg)))
        end
    else
        @warn msg id
    end
    return nothing
end

# the warning of the MATLAB originals for data with NaNs
function _nanwarning(x...)
    any(a -> any(isnan, a), x) && _warn("FieldTrip:dataContainsNaN", "data contains NaN values")
    return nothing
end

# An option with an empty value is not specified, as with ft_getopt in MATLAB, where []
# (or '') means that the default is used.
_isempty(x) = x === nothing || ((x isa AbstractArray || x isa AbstractString) && isempty(x))
_default(x, default) = _isempty(x) ? default : x

# istrue in MATLAB: a boolean option can also be a number or a string such as 'yes'
_istrue(x::Bool) = x
_istrue(x::Real) = x != 0
_istrue(x::AbstractArray) = all(_istrue, x)
function _istrue(x::AbstractString)
    s = lowercase(x)
    s in ("yes", "true", "on", "y") && return true
    s in ("no", "false", "off", "n") && return false
    throw(ArgumentError("cannot determine whether \"$x\" is true or false"))
end

# a scalar option, which arrives from MATLAB as a number, or as a 1x1 array in a cell
_scalar(x::Real) = x
_scalar(x::AbstractArray{<:Real}) = length(x) == 1 ? x[1] : throw(ArgumentError("a scalar is expected"))

# a vector option, which arrives from MATLAB as a number, a Vector or a 1xN Matrix
_vector(x::Real) = [Float64(x)]
_vector(x::AbstractArray{<:Real}) = Float64.(vec(x))

# the transpose of a matrix as a new matrix, copied in blocks of 64 x 64 elements, which
# is several times faster than permutedims for large matrices (an exact copy)
function _transpose(x::AbstractMatrix{T}) where {T}
    m, n = size(x)
    y = Matrix{T}(undef, n, m)
    b = 64
    @inbounds for jj in 1:b:n, ii in 1:b:m
        for j in jj:min(jj + b - 1, n), i in ii:min(ii + b - 1, m)
            y[j, i] = x[i, j]
        end
    end
    return y
end
