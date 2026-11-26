"""
    standardize(dat; begsample=1, endsample=size(dat,2), state=nothing)

Z-transform each channel of the data (channels by samples) with the mean and standard
deviation estimated over `begsample:endsample`; non-finite samples are ignored in the
estimate but retained in the output. `state` contains the sum `s`, the sum of squares
`ss` and the number of samples `n` of previous calls, which are added to those of this
call; it is the second output of a previous call, or a `Dict` with these fields (as a
MATLAB structure arrives). Returns `Any[dat, state]`, with `state` a named tuple with the
fields `s`, `ss` and `n` (column vectors), which arrives in MATLAB as a structure. Port of
`ft_preproc_standardize`.
"""
function standardize(dat::DataIn; begsample=1, endsample=nothing, state=nothing)
    dat = _mat(dat)
    _nanwarning(dat)
    T = _floattype(dat)
    d = Matrix{T}(dat)
    b = _int(_scalar(_default(begsample, 1)), "begsample")
    e = _int(_scalar(_default(endsample, size(d, 2))), "endsample")

    y   = d[:, b:e]
    fin = isfinite.(y)
    n   = Float64.(vec(sum(fin, dims=2)))
    y[.!fin] .= zero(T)

    s  = vec(sum(y, dims=2))
    ss = vec(sum(y .^ 2, dims=2))

    if !_isempty(state)
        s  = s  .+ T.(_statefield(state, :s))
        ss = ss .+ T.(_statefield(state, :ss))
        n  = n  .+ Float64.(_statefield(state, :n))
    end

    nT = T.(n)
    my = s ./ nT
    sy = sqrt.((ss .- (s .^ 2) ./ nT) ./ (nT .- 1))

    return Any[(d .- my) ./ sy, (s = s, ss = ss, n = n)]
end

# a field of the state, which is a named tuple, or a Dict with string keys
_statefield(state::NamedTuple, f::Symbol) = vec(collect(getfield(state, f)))
_statefield(state::AbstractDict, f::Symbol) = vec(collect(state[String(f)]))
