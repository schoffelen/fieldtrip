"""
    polyremoval(dat, order; begsample=1, endsample=size(dat,2), flag=true)

Remove a polynomial of order `order` from the data (channels by samples), estimated
by least squares on the samples `begsample:endsample`. Returns `Any[dat, beta, x]`,
i.e. the data with the polynomial removed, the weights of the basis functions
(channels by order+1) and the basis functions (order+1 by samples). Port of
`ft_preproc_polyremoval`, including the handling of NaNs: samples that are NaN in all
channels are not used for the estimate; NaNs that are scattered over channels and
samples are handled per channel.

The basis functions are the powers `0` to `order` of a time axis. If `flag` is `true`
(the default) that time axis is first standardised: the mean is subtracted and it is
divided by its standard deviation, computed over all samples of the data, not only those
in `begsample:endsample` (the scaling is skipped for a single sample, where the standard
deviation is zero). This avoids the numerical problems of the estimate when the order or
the number of samples is large; without it a polynomial of a high order may not be
removed properly, because `pinv` then discards singular values that are needed. If `flag`
is `false` the time axis is the sample index, starting at 0.

The data with the polynomial removed is the same for both settings, up to numerical
precision, but `beta` and `x` are not: with the flag the weight of the constant basis
function is the fitted value in the centre of the time axis, and the second basis
function is the standardised time axis.
"""
function polyremoval(dat::DataIn, order; begsample=1, endsample=nothing, flag=true)
    dat = _mat(dat)
    _isempty(order) && throw(ArgumentError("the order of the polynomial should be specified"))
    _nanwarning(dat)
    order     = _int(_scalar(order), "order")
    begsample = _int(_scalar(_default(begsample, 1)), "begsample")
    endsample = _int(_scalar(_default(endsample, size(dat, 2))), "endsample")
    flag      = _istrue(_default(flag, true))
    order >= 0 || throw(ArgumentError("order should not be negative"))

    Tin = eltype(dat)
    d   = Matrix{Float64}(dat)
    nchan, nsamples = size(d)

    usesamples = falses(nsamples)
    usesamples[begsample:endsample] .= true

    perchannel = false
    use2       = nothing
    if any(isnan, d)
        datnans = isnan.(d)
        nnan1   = vec(sum(datnans, dims=1))   # per sample, over channels
        nnan2   = vec(sum(datnans, dims=2))   # per channel, over samples
        check1  = all(s -> s == 0 || s == nchan, nnan1)
        check2  = all(s -> s == 0 || s == nsamples, nnan2)
        if !(check1 || check2)
            use2       = repeat(reshape(usesamples, 1, :), nchan, 1) .& .!datnans
            perchannel = true
        elseif check1
            usesamples[nnan1 .== nchan] .= false
        end
    end

    # the basis functions, with a "time" axis that starts at zero
    basis = Float64.(0:nsamples-1)
    if flag
        basis = basis .- mean(basis)
        sd    = std(basis)
        sd > 0 && (basis = basis ./ sd)   # the standard deviation is zero (or NaN) for one sample
    end
    x = zeros(Float64, order + 1, nsamples)
    for i in 0:order
        x[i+1, :] = basis .^ Float64(i)
    end

    if perchannel
        beta = zeros(Float64, nchan, order + 1)
        for k in 1:nchan
            xk = x[:, use2[k, :]]
            beta[k:k, :] = (d[k:k, use2[k, :]] * xk') * inv(xk * xk')
        end
    else
        xu = x[:, usesamples]
        beta = (d[:, usesamples] * xu') * _pinv(xu * xu')
    end

    res = d - beta * x
    # beta has the type of the data, except in the per-channel computation, where MATLAB
    # fills a zeros() array, which is double
    Tbeta = (Tin <: AbstractFloat && !perchannel) ? Tin : Float64
    return Any[_restore(Tin, res), Array{Tbeta}(beta), x]
end

"""
    detrend(dat; begsample=1, endsample=size(dat,2))

Remove the mean and the linear trend, i.e. `polyremoval` of order 1 (with its default
`flag=true`, so the second basis function in `x` is the standardised time axis). Returns
`Any[dat, beta, x]`. Port of `ft_preproc_detrend`.
"""
function detrend(dat::DataIn; begsample=1, endsample=nothing)
    return polyremoval(dat, 1; begsample=begsample, endsample=endsample)
end

"""
    baselinecorrect(dat; begsample=1, endsample=size(dat,2))

Subtract the baseline (the mean over `begsample:endsample`) from each channel. Returns
`Any[dat, baseline]`. Port of `ft_preproc_baselinecorrect`, which is `polyremoval` of
order 0; the baseline is therefore the weight of the constant basis function.
"""
function baselinecorrect(dat::DataIn; begsample=1, endsample=nothing)
    r = polyremoval(dat, 0; begsample=begsample, endsample=endsample)
    return Any[r[1], r[2]]
end
