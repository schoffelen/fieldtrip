"""
    slidingrange(dat, width; normalize=false)

Range (maximum minus minimum, ignoring NaNs) of the data (channels by samples) in a
sliding window of `width` samples (odd) that is centered on each sample and truncated at
the edges. If `normalize`, the range is divided by `sqrt(width)`. The output is always
`Float64`, like the MATLAB original, which assigns into arrays of doubles. Port of
`ft_preproc_slidingrange`.
"""
function slidingrange(dat::DataIn, width::Real; normalize=false)
    dat = _mat(dat)
    _nanwarning(dat)
    normalize = _istrue(_default(normalize, false))
    w = _int(width, "width")
    iseven(w) && throw(ArgumentError("width should be an odd number"))
    w >= 1 || throw(ArgumentError("width should be positive"))
    h = (w - 1) ÷ 2
    d = Matrix{_floattype(dat)}(dat)
    nchan, n = size(d)
    y = zeros(Float64, nchan, n)
    for c in 1:nchan, i in 1:n
        mn = Inf
        mx = -Inf
        for j in max(1, i - h):min(n, i + h)
            v = d[c, j]
            isnan(v) && continue
            v < mn && (mn = v)
            v > mx && (mx = v)
        end
        y[c, i] = mn == Inf ? NaN : Float64(mx) - Float64(mn)   # all NaN: no range
    end
    return normalize ? y ./ sqrt(w) : y
end
