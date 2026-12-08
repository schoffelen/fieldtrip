"""
    irasa(dat, time; freqoi="all", output="fractal", pad=[], padtype="zero", polyorder=1,
          hset=1.1:0.05:1.9, nwindow=10, windowlength="auto", taper="hanning",
          mfunc="median", taperopt=[], tapsmofrq=[], weightopt="mean", ntaper=[])

Port of `ft_specest_irasa`: Irregular-Resampling Auto-Spectral Analysis (Wen and Liu,
2016). The data is cut into `nwindow` overlapping windows (pwelch-like) of
`windowlength` ("auto": the largest power of 2 that is at most 0.9 of the data, "all":
the whole data in one window, or a length in seconds). With `output` "fractal" every
window is resampled with the factors `h` in `hset` and `1/h` (`resample` of the Signal
Processing Toolbox), and the power spectra of the stretched and compressed data are
averaged over the windows and combined with their geometric mean; `mfunc` combines these
over `hset`: "median" (the default; frequencies above the Nyquist frequency after
resampling are left out), "median_nomean" (the median of the individual spectra),
"median_dpss" (the median per taper, then the mean over the tapers), "trimmean" (with
0.1 percent), "none_mean" (the geometric means) or "none_individual" (the individual
spectra). With `output` "original" the result is the power spectrum, averaged over the
windows. `taper` is "hanning", "dpss" (with `tapsmofrq`, and `ntaper` and `weightopt`
"mean", "eig" or "adapt") or a window of `window`. Returns `Any[spectrum, ntaper,
freqoi, hset]`: `spectrum` is 1 by channels by frequencies (power, not Fourier
coefficients), or hset by channels by frequencies for `mfunc` "none_mean" and
"none_individual", for which `hset` is then followed by `1 ./ hset`.

As in MATLAB, with `taper` "dpss" and `output` "fractal" the tapers for the stretched
data use the smoothing relative to the length of the whole data, those for the
compressed data relative to the window; without `ntaper` this gives an error if the
compressed data has fewer tapers, as in MATLAB. The options `feedback` and `verbose`
are accepted and have no effect.
"""
function irasa(dat::DataIn, time; freqoi = "all", output = "fractal", pad = nothing, padtype = "zero",
               polyorder = 1, verbose = true, feedback = nothing, hset = nothing, nwindow = 10,
               windowlength = "auto", taper = "hanning", mfunc = "median", taperopt = nothing,
               tapsmofrq = nothing, weightopt = "mean", ntaper = nothing)
    freqoi       = _default(freqoi, "all")
    output       = String(_default(output, "fractal"))
    padtype      = String(_default(padtype, "zero"))
    polyorder    = _default(polyorder, 1)
    nwindow      = Int(_scalar(_default(nwindow, 10)))
    windowlength = _default(windowlength, "auto")
    taper        = String(_default(taper, "hanning"))
    mfunc        = String(_default(mfunc, "median"))
    weightopt    = String(_default(weightopt, "mean"))

    adaptflag = 0
    if taper == "dpss"
        if weightopt == "mean"
            adaptflag = 0
        elseif weightopt == "eig"
            adaptflag = 1
        elseif weightopt == "adapt"
            adaptflag = 2
        elseif weightopt == "qiinv"
            throw(ArgumentError("weightopt 'qiinv' specified for dpss-tapering is currently not supported"))
        else
            throw(ArgumentError("unknown weightopt specified for dpss-tapering"))
        end
    elseif weightopt != "mean"
        _warn("", "no dpss tapers are specified, so the value $weightopt of weightopt does not have an effect")
    end
    output in ("fractal", "original") ||
        throw(ArgumentError("The current version ft_specest_irasa outputs 'fractal' or 'original' power only. For more information about the update, see https://www.fieldtriptoolbox.org/example/irasa/"))
    if output == "fractal" && !(mfunc in ("median", "median_nomean", "median_dpss", "trimmean", "none_mean", "none_individual"))
        # in MATLAB the spectrum is then undefined, which gives an error at the end
        throw(ArgumentError("unknown mfunc '$mfunc'"))
    end
    if taper in ("sine", "sine_old", "alpha")
        throw(ArgumentError("taper = $taper is not implemented in ft_specest_irasa"))
    end
    if taper == "dpss" && _isempty(tapsmofrq)
        throw(ArgumentError("you need to specify tapsmofrq when using dpss tapers"))
    end

    nsmp    = size(_mat(dat), 2)
    t, fsample = _timeaxis(time)

    # the windows of the pwelch-like estimate
    if windowlength isa AbstractString
        if windowlength == "auto"
            wn = 2.0^floor(log2(nsmp * 0.9))
        elseif windowlength == "all"
            wn = Float64(nsmp)
            nwindow = 1
        else
            throw(ArgumentError("windowlength should be 'auto', 'all' or a number"))
        end
    else
        wn = _round(fsample * Float64(_scalar(windowlength)))
    end
    nwindow >= 1 || throw(ArgumentError("nwindow should be at least 1"))
    (wn >= 1 && wn <= nsmp) ||
        throw(ArgumentError("the window of $wn samples does not fit in the data of $nsmp samples"))
    W = Int(wn)
    subset_dist = nwindow == 1 ? 0 : floor(Int, (nsmp - W) / (nwindow - 1))
    starts = [subset_dist * k + 1 for k in 0:nwindow-1]

    h = _isempty(hset) ? _colon(1.1, 0.05, 1.9) : _vector(hset)
    hsetout = _isempty(hset) ? reshape(h, 1, :) : (hset isa AbstractArray ? Float64.(hset) : fill(Float64(hset), 1, 1))
    nhset = length(h)

    # the data in double precision, without the polynomial
    x = _specest_data(dat, polyorder; todouble = true)
    nchan = size(x, 1)

    # the padding
    padsec = (pad === nothing || _isempty(pad)) ? 2 * W / fsample : Float64(_scalar(pad))
    _round(padsec * fsample) < W && throw(ArgumentError("the padding that you specified is shorter than the data"))
    endnsample = Int(_round(padsec * fsample))
    endtime    = padsec

    fin, freqboi, foi = _freqoi(freqoi, fsample, endnsample, endtime)
    nfreqboi = length(freqboi)
    _freqwarnings(fin, foi, endtime, eps() * 1e6)

    # the tapers (tapers by samples) and their concentrations
    nt = _isempty(ntaper) ? nothing : Int(_scalar(ntaper))
    smo = taper == "dpss" ? Float64(_scalar(tapsmofrq)) : 0.0
    # as in MATLAB: the number of dpss tapers is set by the first call, and limited to
    # those available for the stretched data, but not for the compressed data (where
    # MATLAB gives an index error)
    function tapers(n::Int, nw::Float64; down::Bool = false)
        if taper == "dpss"
            E, V = _dpss(n, nw)
            k = size(E, 2) - 1
            if nt === nothing
                nt = k
            elseif !down
                nt = min(nt, k)
            elseif nt > k
                throw(ArgumentError("the number of tapers ($nt) is larger than the number of Slepian tapers for the compressed data of $n samples ($k)"))
            end
            nt >= 1 || throw(ArgumentError("datalength to short for specified smoothing"))
            return permutedims(E[:, 1:nt]), V[1:nt]
        end
        return _tapers(taper, n, nothing, 0.0, fsample, taperopt), [1.0]
    end
    # the stacked windows: window k is in the rows k*nchan+1:(k+1)*nchan
    S = reduce(vcat, [x[:, s:s+W-1] for s in starts])

    L = endnsample
    m = L ÷ 2 + 1
    halfbin(b) = b <= m ? b : L - b + 2
    allbins = taper == "dpss" && adaptflag == 2
    need = allbins ? collect(1:m) : sort(unique(halfbin.(freqboi)))
    rowof = Dict(need .=> eachindex(need))
    binrows = [rowof[halfbin(b)] for b in freqboi]
    mult = nothing
    if allbins
        mult = fill(2.0, m)
        mult[1] = 1
        iseven(L) && (mult[m] = 1)
    end

    if output == "original"
        tap, lambda = tapers(W, W * (smo / fsample))
        ntap = size(tap, 1)
        Y = _irasa_spectra!(_IrasaWork(L, size(S, 1)), S, tap, padtype, need)
        pow = _irasa_average(Y, nwindow, nchan, lambda, adaptflag, ntap > 1, binrows, mult, L)
        spectrum = pow ./ nwindow
        return Any[reshape(spectrum, 1, nchan, nfreqboi), ones(1, nfreqboi), reshape(foi, 1, :), hsetout]
    end

    # fractal: the tapers for the stretched (up) and compressed (down) data, in the order
    # of MATLAB, where the number of dpss tapers is set by the first
    ratios = [_rat(hh) for hh in h]
    tapup = Vector{Matrix{Float64}}(undef, nhset); lamup = Vector{Vector{Float64}}(undef, nhset)
    tapdn = Vector{Matrix{Float64}}(undef, nhset); lamdn = Vector{Vector{Float64}}(undef, nhset)
    for ih in 1:nhset
        n, d = ratios[ih]
        tapup[ih], lamup[ih] = tapers(_resampled_length(W, n, d), nsmp * (smo / fsample))
        tapdn[ih], lamdn[ih] = tapers(_resampled_length(W, d, n), W * (smo / fsample); down = true)
    end
    ntap = size(tapup[1], 1)
    pertaper = mfunc == "median_dpss" && ntap > 1
    combine  = ntap > 1 && mfunc != "median_dpss"
    nt3 = pertaper ? ntap : 1
    keepall = mfunc in ("none_individual", "median_nomean")
    pow = zeros(nchan, nfreqboi, nt3, keepall ? 2nhset : nhset)

    _irasa_fractal!(pow, S, ratios, tapup, lamup, tapdn, lamdn, padtype, L, need, nwindow, nchan,
                    adaptflag, combine, binrows, mult, keepall)

    hfac = mfunc == "median_nomean" ? vcat(h, 1 ./ h) : h
    if mfunc in ("median", "median_nomean", "median_dpss")
        # discard the frequencies that are beyond the Nyquist frequency after upsampling
        for j in eachindex(hfac), f in 1:nfreqboi
            if foi[f] * hfac[j] > fsample / 2
                pow[:, f, :, j] .= NaN
            end
        end
        med = _nanreduce(_nanmedian, pow, 4)                      # nchan, nfreq, nt3
        spectrum = nt3 == 1 ? med[:, :, 1] : dropdims(sum(med, dims = 3), dims = 3) ./ nt3
    elseif mfunc == "trimmean"
        spectrum = _nanreduce(v -> _trimmean(v, 0.1), pow, 4)[:, :, 1]
    else # none_mean, none_individual
        spectrum = permutedims(pow[:, :, 1, :], (3, 1, 2))
        hsetout = hcat(reshape(hsetout, 1, :), 1 ./ reshape(hsetout, 1, :))
        return Any[spectrum, fill(Float64(size(spectrum, 1)), 1, nfreqboi), reshape(foi, 1, :), hsetout]
    end
    return Any[reshape(spectrum, 1, nchan, nfreqboi), ones(1, nfreqboi), reshape(foi, 1, :), hsetout]
end

# the stretched and compressed spectra for each factor in hset, split over the Julia
# threads; each writes pow[:, :, :, ih] (and ih + nhset)
function _irasa_fractal!(pow, S, ratios, tapup, lamup, tapdn, lamdn, padtype, L, need, nwindow, nchan,
                         adaptflag, combine, binrows, mult, keepall)
    nhset = length(ratios)
    _parallel_ranges(nhset, 40 * length(S) * nhset * size(pow, 3)) do r
        work = _IrasaWork(L, size(S, 1))     # one buffer and FFTW plan per task
        for ih in r
            n, d = ratios[ih]
            Yu = _irasa_spectra!(work, _irasa_resample!(work, S, n, d), tapup[ih], padtype, need)
            Yd = _irasa_spectra!(work, _irasa_resample!(work, S, d, n), tapdn[ih], padtype, need)
            upow = _irasa_average(Yu, nwindow, nchan, lamup[ih], adaptflag, combine, binrows, mult, L) ./ nwindow
            dpow = _irasa_average(Yd, nwindow, nchan, lamdn[ih], adaptflag, combine, binrows, mult, L) ./ nwindow
            if keepall
                pow[:, :, :, ih]         = upow
                pow[:, :, :, ih + nhset] = dpow
            else
                pow[:, :, :, ih] = sqrt.(upow .* dpow)
            end
        end
    end
    return pow
end

# the number of samples of resample(x, p, q) for x of n samples (the toolbox reduces p/q)
function _resampled_length(n::Int, p::Int, q::Int)
    p, q = _rat(p / q, 1e-12)
    return ceil(Int, n * p / q)
end

# a buffer for the tapered and padded data, transposed (samples by rows), and the plan of
# its real FFT along the columns, reused for all factors in hset and both directions (the
# padded length L is the same for all)
struct _IrasaWork{P}
    buf::Matrix{Float64}            # L by rows
    F::Matrix{ComplexF64}           # its half spectrum, L/2+1 by rows
    plan::P
    res::Matrix{Float64}            # rows by L: the resampled data (its first columns)
end
function _IrasaWork(L::Int, nrow::Int)
    buf = zeros(L, nrow)
    plan = plan_rfft(buf, 1)
    return _IrasaWork(buf, Matrix{ComplexF64}(undef, L ÷ 2 + 1, nrow), plan, Matrix{Float64}(undef, nrow, L))
end

# the rows of S resampled by n/d (resample of the toolbox) into the buffer w.res, as a
# contiguous view; an error if they are longer than the padded length
function _irasa_resample!(w::_IrasaWork, S::Matrix{Float64}, n::Int, d::Int)
    st = _polyphase_setup(size(S, 2), n, d, "matlab")
    Ly = st === nothing ? size(S, 2) : st.Ly
    Ly > size(w.res, 2) && throw(ArgumentError("the requested amount of zero-padding is < 0, this is not possible"))
    y = view(w.res, :, 1:Ly)
    st === nothing ? copyto!(y, S) : _polyphase!(y, S, st)
    return y
end

# the needed bins of the half spectra of the rows of y, tapered with each taper and padded
# to the length of the buffer: bins by rows by tapers. With zero padding the taper, the
# transpose and the padding are one pass over the data (in blocks, for the cache); the
# values are the same as those of padding(y .* tap[k, :]', "zero", 0; postpadlength)
function _irasa_spectra!(w::_IrasaWork, y::AbstractMatrix{Float64}, tap::Matrix{Float64}, padtype::String, need)
    L, nrow = size(w.buf)
    n = size(y, 2)
    L < n && throw(ArgumentError("the requested amount of zero-padding is < 0, this is not possible"))
    Y = Array{ComplexF64}(undef, length(need), nrow, size(tap, 1))
    for k in axes(tap, 1)
        if padtype == "zero"
            _taper_transpose!(w.buf, y, view(tap, k, :))
            fill!(view(w.buf, n+1:L, :), 0.0)
        else
            p = padding(y .* transpose(tap[k, :]), padtype, 0; postpadlength = L - n)
            _taper_transpose!(w.buf, p, nothing)
        end
        mul!(w.F, w.plan, w.buf)
        Y[:, :, k] = view(w.F, need, :)
    end
    return Y
end

# buf[s, r] = y[r, s] * t[s] (or y[r, s] if t is nothing) for the samples s of y, in
# blocks of 32 by 32
function _taper_transpose!(buf::Matrix{Float64}, y::AbstractMatrix{Float64}, t)
    nrow, n = size(y)
    B = 32
    @inbounds for s0 in 1:B:n, r0 in 1:B:nrow
        for r in r0:min(r0 + B - 1, nrow)
            for s in s0:min(s0 + B - 1, n)
                buf[s, r] = t === nothing ? y[r, s] : y[r, s] * t[s]
            end
        end
    end
    return buf
end

# the sum over the windows (window k in the rows k*nchan+1:(k+1)*nchan of Y, added in
# their order, as in MATLAB) of the power: channels by frequencies (by tapers, if combine
# is false and there is more than one taper)
function _irasa_average(Y, nwindow, nchan, lambda, adaptflag, combine, binrows, mult, L)
    nb = length(binrows)
    if combine
        acc = zeros(nchan, nb, 1)
        for k in 0:nwindow-1
            Yk = Y[:, (k * nchan + 1):((k + 1) * nchan), :]
            spec = _adaptspec_bins(Yk, lambda, adaptflag, L; mult = adaptflag == 2 ? mult : nothing)[1]
            sc = 2 / L
            @inbounds for f in 1:nb, c in 1:nchan
                acc[c, f, 1] += spec[binrows[f], c] * sc
            end
        end
        return acc
    end
    ntap = size(Y, 3)
    acc = zeros(nchan, nb, ntap)
    sc = sqrt(2 / L)
    @inbounds for k in 0:nwindow-1, t in 1:ntap, f in 1:nb
        b = binrows[f]
        for c in 1:nchan
            acc[c, f, t] += abs2(Y[b, k * nchan + c, t] * sc)
        end
    end
    return acc
end

# f applied to the values along dimension dim of x that are not NaN
function _nanreduce(f, x::AbstractArray, dim::Int)
    return mapslices(f, x; dims = dim)
end

function _nanmedian(v)
    y = filter(!isnan, vec(v))
    return isempty(y) ? NaN : median(y)
end

# trimmean(x, percent) of the Statistics Toolbox ('round'), which ignores NaNs: the mean
# without the k = round(n*percent/200) smallest and largest values
function _trimmean(v, percent)
    y = sort(filter(!isnan, vec(v)))
    n = length(y)
    n == 0 && return NaN
    k  = n * percent / 200
    k0 = Int(_round(k - eps(k)))
    k0 < n / 2 || return NaN
    return sum(y[k0+1:n-k0]) / (n - 2k0)
end
