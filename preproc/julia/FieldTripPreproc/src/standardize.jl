"""
    standardize(dat, begsample=1, endsample=size(dat,2), s0=[], ss0=[], n0=[])

Z-transform each channel of the data (channels by samples) with the mean and standard
deviation estimated over `begsample:endsample`; non-finite samples are ignored in the
estimate but retained in the output. `s0`, `ss0` and `n0` are the sum, sum of squares and
number of samples of previous calls (empty for none), which are added to those of this
call. Returns `Any[dat, s, ss, n]`, where the last three are column vectors: the
MATLAB gateway assembles them into the `state` structure. Port of
`ft_preproc_standardize`.
"""
function standardize(dat::DataIn, begsample::Real=1, endsample::Real=size(dat, 2),
                     s0::AbstractArray{<:Real}=zeros(0, 0), ss0::AbstractArray{<:Real}=zeros(0, 0),
                     n0::AbstractArray{<:Real}=zeros(0, 0))
    dat = _mat(dat)
    T = _floattype(dat)
    d = Matrix{T}(dat)
    b = _int(begsample, "begsample")
    e = _int(endsample, "endsample")

    y   = d[:, b:e]
    fin = isfinite.(y)
    n   = Float64.(vec(sum(fin, dims=2)))
    y[.!fin] .= zero(T)

    s  = vec(sum(y, dims=2))
    ss = vec(sum(y .^ 2, dims=2))

    if !isempty(s0)
        s  = s  .+ T.(vec(s0))
        ss = ss .+ T.(vec(ss0))
        n  = n  .+ Float64.(vec(n0))
    end

    nT = T.(n)
    my = s ./ nT
    sy = sqrt.((ss .- (s .^ 2) ./ nT) ./ (nT .- 1))

    return Any[(d .- my) ./ sy, s, ss, n]
end
