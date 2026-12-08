"""
    padding(dat::Union{DataIn,Complex,AbstractVecOrMat{<:Complex}}, padtype::AbstractString, prepadlength::Real; postpadlength=prepadlength)

Add or remove samples at the start and end of the data (channels by samples). `padtype` is
`"zero"`, `"mean"`, `"localmean"`, `"edge"`, `"mirror"`, `"nan"` or `"remove"`. Port of
`ft_preproc_padding`; the local mean uses at most half of the data for each edge.

Unlike the other functions, `padding` also accepts complex data, since `ft_preprocessing`
removes the padding after the Hilbert transform, which can return complex data.
"""
function padding(dat::Union{DataIn,Complex,AbstractVecOrMat{<:Complex}}, padtype::AbstractString, prepadlength::Real; postpadlength=prepadlength)
    dat = _mat(dat)
    pre  = _int(prepadlength, "prepadlength")
    post = _int(_scalar(_default(postpadlength, prepadlength)), "postpadlength")
    Tin  = eltype(dat)
    T    = Tin <: Complex ? Complex{_floattype(real(dat))} : _floattype(dat)
    d    = Matrix{T}(dat)
    (pre == 0 && post == 0) && return Matrix(dat)
    (pre < 0 || post < 0) && throw(ArgumentError("the padding length should not be negative"))
    nchans, n = size(d)

    if padtype == "remove"
        res = d[:, pre+1:end-post]
    elseif padtype == "mirror"
        n > 0 || throw(ArgumentError("cannot mirror empty data"))
        idx = collect((1:(pre + n + post)) .- pre)
        while any(i -> i < 1 || i > n, idx)
            lo = idx .< 1
            idx[lo] .= .-idx[lo] .+ 1
            hi = idx .> n
            idx[hi] .= 2n .- idx[hi] .+ 1
        end
        res = d[:, idx]
    elseif padtype == "edge"
        res = hcat(repeat(d[:, 1:1], 1, pre), d, repeat(d[:, end:end], 1, post))
    elseif padtype == "mean"
        mu  = sum(d, dims=2) ./ n
        res = hcat(repeat(mu, 1, pre), d, repeat(mu, 1, post))
    elseif padtype == "localmean"
        prepad    = min(pre, n ÷ 2)
        postpad   = min(post, n ÷ 2)
        edgeleft  = sum(d[:, 1:prepad], dims=2) ./ prepad
        edgeright = sum(d[:, n-postpad+1:n], dims=2) ./ postpad
        res = hcat(repeat(edgeleft, 1, pre), d, repeat(edgeright, 1, post))
    elseif padtype == "zero"
        res = hcat(zeros(T, nchans, pre), d, zeros(T, nchans, post))
    elseif padtype == "nan"
        res = hcat(fill(T(NaN), nchans, pre), d, fill(T(NaN), nchans, post))
    else
        throw(ArgumentError("unknown padding option"))
    end
    # logical data: the concatenation with doubles gives double in MATLAB, except for
    # "remove" and "mirror", which only index the data
    Tin == Bool && padtype in ("remove", "mirror") && return Matrix{Bool}(res .!= 0)
    Tin == Bool && return Matrix{Float64}(res)
    Tin <: Complex && return res
    return Tin <: AbstractFloat ? res : _restore(Tin, Matrix{Float64}(res))
end
