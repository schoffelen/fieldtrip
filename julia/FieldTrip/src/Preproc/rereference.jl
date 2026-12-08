"""
    rereference(dat; refchan="all", method="avg", handlenan=false, leadfield=nothing)

Rereference the data (channels by samples) to the channels `refchan` (indices, or
`"all"`), with `method` `"avg"`, `"median"` or `"rest"` (which needs the `leadfield`,
channels by sources). With `handlenan=true`, NaNs in the reference channels are ignored
for `"avg"` and `"median"`. Returns `Any[dat, ref]`, with `ref` the reference signal (1
by samples), but only `Any[dat]` for `"rest"`, as in the MATLAB original, where that
output is not assigned. With `"rest"` the output has only the rows of `refchan`. Port of
`ft_preproc_rereference`.
"""
function rereference(dat::DataIn; refchan="all", method="avg", handlenan=false, leadfield=nothing)
    dat = _mat(dat)
    T   = _floattype(dat)
    d   = Matrix{T}(dat)
    refchan = _default(refchan, "all")
    method  = String(_default(method, "avg"))
    handlenan = _istrue(_default(handlenan, false))
    idx = refchan isa AbstractString && refchan == "all" ? collect(1:size(d, 1)) : _chanidx(refchan)
    if method == "rest" && _isempty(leadfield)
        throw(ArgumentError("Leadfield is required to re-refer to REST"))
    end
    ref = d[idx, :]

    if any(isnan, ref) && handlenan
        if method == "avg"
            r = _nanmean1(ref)
        elseif method == "median"
            r = _nanmedian1(ref)
        elseif method == "rest"
            throw(ArgumentError("handling of NaNs is not supported for the REST method"))
        else
            throw(ArgumentError("unsupported method"))
        end
    else
        _nanwarning(d)
        if method == "avg"
            r = mean(ref, dims=1)
        elseif method == "median"
            r = median(ref, dims=1)
        elseif method == "rest"
            return Any[_rest_refer(ref, Matrix{T}(_mat(leadfield))[idx, :])]
        else
            throw(ArgumentError("unsupported method"))
        end
    end
    # logical data stays logical in MATLAB (assignment into the input array)
    eltype(dat) == Bool && return Any[_restore(Bool, Matrix{Float64}(d .- r)), r]
    # integer data: the median of integers is an integer in MATLAB (the mean of the two
    # middle values rounded, ties away from zero), and so is the difference (saturated);
    # the mean of integer data gives an error in MATLAB, that is not reproduced
    if eltype(dat) <: Integer && method == "median"
        Ti = eltype(dat)
        ri = _restore(Ti, Matrix{Float64}(r))
        return Any[_restore(Ti, Matrix{Float64}(d) .- Float64.(ri)), ri]
    end
    return Any[d .- r, r]
end

_chanidx(x::Real) = [_int(x, "refchan")]
_chanidx(x::AbstractArray{<:Real}) = [_int(v, "refchan") for v in vec(x)]

# mean over the first dimension, except for a row vector, where MATLAB's mean(x)
# averages over its elements; the result can be broadcast against x
_mean1(A::AbstractMatrix) = size(A, 1) == 1 ? mean(A, dims=2) : mean(A, dims=1)

# mean and median over the first dimension, ignoring NaNs
function _nanmean1(A::AbstractMatrix{T}) where {T}
    m = isnan.(A)
    B = copy(A)
    B[m] .= zero(T)
    return sum(B, dims=1) ./ sum(.!m, dims=1)
end
function _nanmedian1(A::AbstractMatrix{T}) where {T}
    return reshape(T[(v = filter(!isnan, A[:, j]); isempty(v) ? T(NaN) : median(v)) for j in 1:size(A, 2)], 1, :)
end

# pseudo-inverse that keeps the singular values larger than tol, like pinv(A, tol)
function _pinv_tol(A::AbstractMatrix{<:AbstractFloat}, tol::Real)
    F    = svd(A)
    keep = F.S .> tol
    return (F.V[:, keep] * Diagonal(1 ./ F.S[keep])) * F.U[:, keep]'
end

# re-referencing to REST (Yao 2001), as in the subfunction of ft_preproc_rereference
function _rest_refer(data::AbstractMatrix{T}, G::AbstractMatrix{T}) where {T}
    size(data, 1) == size(G, 1) || throw(ArgumentError("the number of channels of the leadfield and the data differ"))
    data   = data .- _mean1(data)
    Gar    = G .- _mean1(G)
    data_z = (G * _pinv_tol(Gar, 0.05)) * data
    return data .+ _mean1(data_z)
end
