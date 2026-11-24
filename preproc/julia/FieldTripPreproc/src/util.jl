# Small helpers shared by the functions in this package.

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
function _restore(::Type{T}, x::AbstractArray{Float64}) where {T<:Integer}
    lo, hi = Float64(typemin(T)), Float64(typemax(T))
    return map(v -> isnan(v) ? zero(T) : round(T, clamp(v, lo, hi), RoundNearestTiesAway), x)
end

# Pseudo-inverse with the same tolerance as the MATLAB function pinv:
# max(size(A)) * eps(norm(A)), where norm(A) is the largest singular value.
function _pinv(A::AbstractMatrix{Float64})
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
_mat(x::Real) = fill(x, 1, 1)
_mat(x::AbstractVector) = reshape(x, :, 1)
_mat(x::AbstractMatrix) = x
