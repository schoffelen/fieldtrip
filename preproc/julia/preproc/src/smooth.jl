"""
    smooth(dat, n; tol=1e-9)

Boxcar smoothing of the data (channels by samples) with a kernel of length `n`, or with
the kernel `n` if that is a vector (normalised to unit sum). The edges are handled by
padding with the local mean over half the kernel. Port of `ft_preproc_smooth`, without
the `'regsmooth'` option, for which `tol` is the tolerance; it is accepted but not used.
"""
function smooth(dat::DataIn, n::Real; tol=1e-9)
    dat = _mat(dat)
    _nanwarning(dat)
    k = _int(n, "n")
    # n = 0 is an empty kernel, which gives zeros as convn in MATLAB
    k >= 0 || throw(ArgumentError("the kernel length should not be negative"))
    return _smooth(dat, fill(1 / k, k))
end
function smooth(dat::DataIn, krn::AbstractArray{<:Real}; tol=1e-9)
    dat = _mat(dat)
    _nanwarning(dat)
    kv = Float64.(vec(krn))
    return _smooth(dat, kv ./ sum(kv))
end

function smooth(dat::DataIn, n::AbstractString; tol=1e-9)
    n == "regsmooth" && throw(ArgumentError("the 'regsmooth' option of ft_preproc_smooth is not implemented in Julia"))
    throw(ArgumentError("unsupported kernel \"$n\""))
end

function _smooth(dat, krn::Vector{Float64})
    n   = length(krn)
    T   = _floattype(dat)
    pad = ceil(Int, n / 2)
    d   = Matrix{T}(padding(dat, "localmean", pad))
    k   = T.(krn)
    nchan, N = size(d)
    off = n ÷ 2                       # convn(x, krn, 'same') starts at index floor(n/2)+1
    out = zeros(T, nchan, N)
    for c in 1:nchan, i in 1:N
        acc = zero(T)
        for j in 1:n
            m = i + off - j + 1       # index in x of the sample that is multiplied by krn[j]
            (m < 1 || m > N) && continue
            acc += k[j] * d[c, m]
        end
        out[c, i] = acc
    end
    return padding(out, "remove", pad)
end
