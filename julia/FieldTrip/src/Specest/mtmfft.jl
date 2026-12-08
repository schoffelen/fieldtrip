"""
    mtmfft(dat, time; taper, tapsmofrq=[], freqoi="all", pad=[], padtype="zero",
           dimord="tap_chan_freq", polyorder=0, taperopt=[], weightopt="mean")

Port of `ft_specest_mtmfft`: the Fourier transform of the (multi)tapered data. Returns
`Any[spectrum, ntaper, freqoi]`, followed by the outputs that the MATLAB function
defines for these options: `se` (all except `dimord` "chan_freqtap"), `spec` (dpss
tapers) and `qispec, slope, quad` (dpss tapers with `weightopt` "qiinv"). `spectrum` is
tapers by channels by frequencies, or channels by frequency-tapers for `dimord`
"chan_freqtap" with a variable number of tapers (`tapsmofrq` per frequency).

Unlike MATLAB, a variable number of tapers with the default `dimord` gives a clear error
if the number of tapers differs between frequencies (MATLAB then errors on the sizes of
the arrays, or pads the tapers with zeros if the first frequency has the most). The
options `feedback`, `verbose`, `output` and `ntaper` are accepted and have no effect.
"""
function mtmfft(dat::DataIn, time; taper = nothing, pad = nothing, padtype = "zero", freqoi = "all",
                tapsmofrq = nothing, dimord = "tap_chan_freq", feedback = nothing, verbose = true,
                polyorder = 0, taperopt = nothing, weightopt = "mean", output = nothing, ntaper = nothing)
    _isempty(taper) && throw(ArgumentError("You must specify a taper"))
    taper = String(taper)
    if _isempty(tapsmofrq) && taper in ("dpss", "sine")
        throw(ArgumentError("you need to specify tapsmofrq when using dpss or sine tapers"))
    end
    adaptflag = 0
    if taper == "dpss"
        adaptflag = weightopt == "mean" ? 0 : weightopt == "eig" ? 1 : weightopt == "adapt" ? 2 :
                    weightopt == "qiinv" ? 3 : throw(ArgumentError("unknown weightopt specified for dpss-tapering"))
    elseif weightopt != "mean"
        _warn("", "no dpss tapers are specified, so the value $weightopt of weightopt does not have an effect")
    end

    x = _specest_data(dat, polyorder; todouble = true)
    nchan, ndatsample = size(x)
    t, fsample = _timeaxis(time)
    padsec     = _checkpad(pad, fsample, ndatsample)
    endnsample = Int(_round(padsec * fsample))
    postpad    = endnsample - ndatsample
    endtime    = padsec

    fin, freqboi, foi = _freqoi(freqoi, fsample, endnsample, endtime)
    nfreqoi = length(foi)
    smo = _isempty(tapsmofrq) ? Float64[] : _vector(tapsmofrq)
    variable = taper in ("dpss", "sine") && length(smo) > 1
    if taper in ("dpss", "sine") && length(smo) != 1 && length(smo) != nfreqoi
        throw(ArgumentError("tapsmofrq needs to contain a smoothing parameter for every frequency when requesting variable number of slepian tapers"))
    end
    _freqwarnings(fin, foi, endtime, eps() * 1e9)

    # the tapers: a matrix (tapers by samples), or one per frequency
    N = ndatsample
    w = Float64[]
    tap = nothing
    taps = nothing
    if taper == "dpss" && !variable
        E, V = _dpss(N, N * (smo[1] / fsample))
        tap = permutedims(E[:, 1:end-1])
        w   = V[1:end-1]
        isempty(tap) && throw(ArgumentError("datalength to short for specified smoothing\ndatalength: $(N/fsample) s, smoothing: $(smo[1]) Hz, minimum smoothing: $(fsample/N) Hz"))
        size(tap, 1) == 1 && _warn("", "using only the first Slepian taper for the requested smoothing")
    elseif taper == "sine" && !variable
        tap = permutedims(_sine_taper(N, N * (smo[1] / fsample)))[1:end-1, :]
        isempty(tap) && throw(ArgumentError("datalength to short for specified smoothing"))
        size(tap, 1) == 1 && _warn("", "using only one taper for specified smoothing")
    elseif variable
        taps = Vector{Matrix{Float64}}(undef, nfreqoi)
        for f in 1:nfreqoi
            ctap = taper == "dpss" ? permutedims(_dpss(N, N * (smo[f] / fsample))[1]) :
                                     permutedims(_sine_taper(N, N * (smo[f] / fsample)))
            ctap = ctap[1:end-1, :]
            isempty(ctap) && throw(ArgumentError("$(foi[f]) Hz: datalength to short for specified smoothing"))
            size(ctap, 1) == 1 && _warn("", "$(foi[f]) Hz: WARNING: using only one taper for specified smoothing")
            taps[f] = ctap
        end
    elseif taper == "sine_old"
        tap = permutedims(_sine_taper(N, N * (smo[1] / fsample); scaled = true))[1:end-1, :]
    elseif taper == "alpha"
        taps = Vector{Matrix{Float64}}(undef, nfreqoi)
        for f in 1:nfreqoi
            a = permutedims(_alpha_taper(N, foi[f] / fsample))
            taps[f] = a ./ _fro(a)
        end
    else
        tap = _tapers(taper, N, nothing, 0.0, fsample, taperopt)
    end

    ntap = let taps = taps, tap = tap
        variable ? [Float64(size(taps[f], 1)) for f in 1:nfreqoi] :
                   fill(Float64(taps === nothing ? size(tap, 1) : 1), nfreqoi)
    end

    # the phase shift, so that the angle is 0 at t = 0 for all frequencies
    timedelay = t[1]
    angletransform = zeros(nfreqoi)
    if timedelay != 0
        missed = _round(timedelay * fsample)
        for f in 1:nfreqoi
            a = missed * ((2 * pi / fsample) * foi[f])
            angletransform[f] = atan(sin(a), cos(a))
        end
    end
    phase = exp.(-im .* angletransform)   # 1 per frequency, the same for all channels

    tapered(tp) = _fft_real(padding(x .* transpose(tp), padtype, 0; postpadlength = postpad), 2)

    # the half spectrum of the tapered and padded data (rfft along the columns of the
    # transposed data): bins 1 to m by channels; bin b > m of the full spectrum is the
    # complex conjugate of bin L - b + 2
    L = ndatsample + postpad
    m = L ÷ 2 + 1
    halfspectrum(tp) = rfft(_transpose(padding(x .* transpose(tp), padtype, 0; postpadlength = postpad)), 1)
    halfbin(b) = b <= m ? b : L - b + 2

    if taps === nothing && !(taper == "dpss" && adaptflag == 3)
        # one set of tapers for all frequencies; only the bins that are needed: all of the
        # half spectrum for the adaptive weights, otherwise the requested ones
        nt   = Int(ntap[1])
        need = (taper == "dpss" && adaptflag == 2) ? collect(1:m) : sort(unique(halfbin.(freqboi)))
        Y = Array{ComplexF64}(undef, length(need), nchan, nt)
        _halfspectra!(Y, x, tap, padtype, postpad, need)
        rowof = Dict(need .=> eachindex(need))
        rows  = [rowof[halfbin(b)] for b in freqboi]
        mirr  = freqboi .> m
        if taper == "dpss"
            mult = nothing
            if adaptflag == 2
                mult = fill(2.0, m)
                mult[1] = 1
                iseven(L) && (mult[m] = 1)
            end
            spec, se, wt = _adaptspec_bins(Y, w, adaptflag, L; mult = mult)
            spec = permutedims(spec[rows, :]) .* (2 / endnsample)
            se   = permutedims(se[rows, :])
            if all(se .== se[1])
                se = se[1:1, :]
            end
            wt = permutedims(wt[rows, :, :], (2, 1, 3))
            outs = (se, spec)
        else
            wt = ones(1, 1, 1)
            outs = (2.0,)
        end
        dum = permutedims(Y[rows, :, :], (2, 1, 3))
        dum[:, mirr, :] .= conj.(dum[:, mirr, :])
        dum = dum .* (wt ./ sqrt.(_sum3(wt .^ 2) ./ size(wt, 3)))
        if timedelay != 0
            dum = dum .* reshape(phase, 1, :, 1)
        end
        dum = dum .* sqrt(2 / endnsample)
        spectrum = permutedims(dum, (3, 1, 2))
        return Any[spectrum, reshape(ntap, 1, :), reshape(foi, 1, :), outs...]
    end

    if taps === nothing
        # dpss tapers with the quadratic inverse (qiinv), which needs all bins of the full
        # spectrum
        nt  = Int(ntap[1])
        dum = Array{ComplexF64}(undef, nchan, ndatsample + postpad, nt)
        for k in 1:nt
            dum[:, :, k] = tapered(tap[k, :])
        end
        if taper == "dpss"
            if adaptflag <= 2
                spec, se, wt = _adaptspec_dpss(dum, w, adaptflag)
                spec = spec[:, freqboi] .* (2 / endnsample)
                extra = ()
            else
                nw = N * (smo[1] / fsample)
                spec, se, wt, qispec, slope, quad = _adaptspec_dpss(dum, w, adaptflag, tap, nw)
                spec   = spec[:, freqboi] .* (2 / endnsample)
                extra  = (qispec[:, freqboi] .* (2 / endnsample), slope[:, freqboi], quad[:, freqboi])
            end
            wt = wt[:, freqboi, :]
            se = se[:, freqboi]
            if all(se .== se[1])
                se = se[1:1, :]
            end
            outs = (se, spec, extra...)
        else
            wt = ones(1, 1, 1)
            outs = (2.0,)
        end
        dum = dum[:, freqboi, :]
        dum = dum .* (wt ./ sqrt.(_sum3(wt .^ 2) ./ size(wt, 3)))
        if timedelay != 0
            dum = dum .* reshape(phase, 1, :, 1)
        end
        dum = dum .* sqrt(2 / endnsample)
        spectrum = permutedims(dum, (3, 1, 2))
        return Any[spectrum, reshape(ntap, 1, :), reshape(foi, 1, :), outs...]
    end

    if dimord == "tap_chan_freq"
        if any(ntap .!= ntap[1])
            throw(ArgumentError("a variable number of tapers across frequencies (tapsmofrq per frequency) is only supported with dimord 'chan_freqtap'"))
        end
        if taper == "dpss" && adaptflag > 0
            adaptflag == 3 && throw(ArgumentError("adaptively weighted multitapering with curvature correction is not allowed with variable number of tapers across frequencies"))
            # as in MATLAB, where the concentrations are not computed for a variable number
            # of tapers, and the weighting fails on the sizes of the arrays
            throw(ArgumentError("adaptively weighted multitapering needs the concentrations of the tapers, which are not computed for a variable number of tapers"))
        end
        nt = Int(ntap[1])
        spectrum = fill(complex(NaN, 0.0), nt, nchan, nfreqoi)
        se = 2.0; spec = nothing
        for f in 1:nfreqoi
            dum = Array{ComplexF64}(undef, nchan, ndatsample + postpad, nt)
            for k in 1:nt
                dum[:, :, k] = tapered(taps[f][k, :])
            end
            if taper == "dpss"
                spec, sef, wt = _adaptspec_dpss(dum, w, 0)
                wt = wt[:, freqboi[f]:freqboi[f], :]
                se = sef[:, freqboi[f]:freqboi[f]]
            else
                wt = ones(1, 1, 1)
            end
            d = dum[:, freqboi[f]:freqboi[f], :]
            d = d .* (wt ./ sqrt.(_sum3(wt .^ 2) ./ size(wt, 3)))
            if timedelay != 0
                d = d .* phase[f]
            end
            d = d .* sqrt(2 / endnsample)
            spectrum[:, :, f] = permutedims(d[:, 1, :])
        end
        outs = taper == "dpss" ? (se, spec) : (2.0,)
        return Any[spectrum, reshape(ntap, 1, :), reshape(foi, 1, :), outs...]
    elseif dimord == "chan_freqtap"
        taper == "dpss" && adaptflag != 0 &&
            throw(ArgumentError("adaptively weighted multitapering is not possible with the specified requested dimord"))
        spectrum = zeros(ComplexF64, nchan, Int(sum(ntap)))
        i = 0
        for f in 1:nfreqoi, k in 1:Int(ntap[f])
            i += 1
            b = freqboi[f]
            d = halfspectrum(taps[f][k, :])[halfbin(b), :]
            b > m && (d = conj.(d))
            if timedelay != 0
                d = d .* phase[f]
            end
            spectrum[:, i] = d .* sqrt(2 / endnsample)
        end
        return Any[spectrum, reshape(ntap, 1, :), reshape(foi, 1, :)]
    else
        throw(ArgumentError("unknown dimord '$dimord'"))
    end
end

# the needed bins of the half spectra of the data with each taper (Y: bins by channels by
# tapers), split over the Julia threads by taper
function _halfspectra!(Y, x, tap, padtype, postpad::Int, need)
    nt = size(Y, 3)
    _parallel_ranges(nt, 16 * length(x) * nt) do r
        for k in r
            p = padding(x .* transpose(tap[k, :]), padtype, 0; postpadlength = postpad)
            Y[:, :, k] = rfft(_transpose(p), 1)[need, :]
        end
    end
    return Y
end
