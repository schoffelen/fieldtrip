"""
    smooth(dat, n)

Boxcar smoothing of the data (channels by samples) with a kernel of length `n`, or with
the kernel `n` if that is a vector (normalised to unit sum). The edges are handled by
padding with the local mean over half the kernel. Port of `ft_preproc_smooth`, without
the undocumented `'regsmooth'` option.
"""
function smooth(dat::DataIn, n::Real)
    dat = _mat(dat)
    k = _int(n, "n")
    k >= 1 || throw(ArgumentError("the kernel length should be at least 1"))
    return _smooth(dat, fill(1 / k, k))
end
function smooth(dat::DataIn, krn::AbstractArray{<:Real})
    dat = _mat(dat)
    kv = Float64.(vec(krn))
    return _smooth(dat, kv ./ sum(kv))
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
