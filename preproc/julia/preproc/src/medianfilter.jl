"""
    medfilt1(dat, n)

One-dimensional median filter of order `n` along the second dimension of the data
(channels by samples), as the function `medfilt1` of the MATLAB Signal Processing
Toolbox with its defaults: the data is zero padded at the ends, for even `n` the window
for sample `k` is `k-n/2:k+n/2-1`, and a window that contains a NaN gives NaN.
"""
function medfilt1(dat::DataIn, n::Real)
    dat = _mat(dat)
    nn = _int(n, "n")
    nn >= 0 || throw(ArgumentError("the order of the median filter should not be negative"))
    T  = _floattype(dat)
    d  = Matrix{T}(dat)
    # the toolbox medfilt1 gives NaN for order 0 (the median of an empty window)
    nn == 0 && return fill(T(NaN), size(d))
    nchan, N = size(d)
    lo  = nn ÷ 2
    hi  = isodd(nn) ? nn ÷ 2 : nn ÷ 2 - 1
    out = similar(d)
    buf = Vector{T}(undef, nn)
    for c in 1:nchan, k in 1:N
        m = 0
        for j in (k - lo):(k + hi)
            m += 1
            buf[m] = (j < 1 || j > N) ? zero(T) : d[c, j]
        end
        out[c, k] = median!(buf)
    end
    return out
end

"""
    medianfilter(dat, order)

Median filter of the data with a kernel of length `order`; the edges are handled by
padding with the local mean over half of the kernel. Port of `ft_preproc_medianfilter`.
"""
function medianfilter(dat::DataIn, order)
    dat = _mat(dat)
    _isempty(order) && throw(ArgumentError("the order of the median filter is not specified"))
    _nanwarning(dat)
    order = _scalar(order)
    pad = ceil(Int, _int(order, "order") / 2)
    d   = padding(dat, "localmean", pad)
    d   = medfilt1(d, order)
    return padding(d, "remove", pad)
end
