# the tapers of mtmconvol or mtmfft for one window of n samples: tapers by samples
function _tapers(taper::AbstractString, n::Int, smo, f::Float64, fsample::Float64, tapopt; what = "")
    if taper == "dpss"
        tap = permutedims(_dpss(n, n * (smo / fsample))[1])
        return tap[1:end-1, :]
    elseif taper == "sine"
        return permutedims(_sine_taper(n, n * (smo / fsample)))[1:end-1, :]
    elseif taper == "sine_old"
        return permutedims(_sine_taper(n, n * (smo / fsample); scaled = true))[1:end-1, :]
    elseif taper == "alpha"
        tap = permutedims(_alpha_taper(n, f / fsample))
        return tap ./ _fro(tap)
    elseif taper == "hanning"
        tap = permutedims(_hanning(n))
        return tap ./ _fro(tap)
    else
        tap = permutedims(_isempty(tapopt) ? _window(taper, n) : _window(taper, n, tapopt))
        return tap ./ _fro(tap)
    end
end

"""
    mtmconvol(dat, time; taper="dpss", timwin, freqoi="all", timeoi="all", tapsmofrq=[],
              pad=[], padtype="zero", dimord="tap_chan_freq_time", polyorder=0, taperopt=[])

Port of `ft_specest_mtmconvol`: time-frequency analysis with (multi)tapered wavelets, by
multiplication in the frequency domain. Returns `Any[spectrum, ntaper, freqoi, timeoi]`,
with `spectrum` tapers by channels by frequencies by times (`dimord`
"tap_chan_freq_time"), or channels by times by frequency-tapers ("chan_time_freqtap").
The tapers are `dpss` (with `tapsmofrq` per frequency), `sine`, `sine_old`, `alpha`,
`hanning`, or the windows `hann`, `hamming`, `blackman`, `blackmanharris`, `tukeywin`
and `kaiser` (with `taperopt`). The options `feedback`, `verbose`, `output`, `ntaper` and
`weightopt` (which `ft_freqanalysis` passes) are accepted and have no effect.
"""
function mtmconvol(dat::DataIn, time; taper = "dpss", pad = nothing, padtype = "zero", timeoi = "all",
                   timwin = nothing, freqoi = "all", tapsmofrq = nothing, dimord = "tap_chan_freq_time",
                   polyorder = 0, taperopt = nothing, feedback = nothing, verbose = true, output = nothing,
                   ntaper = nothing, weightopt = nothing)
    if taper in ("dpss", "sine", "sine_old") && _isempty(tapsmofrq)
        throw(ArgumentError("you need to specify tapsmofrq when using $taper tapers"))
    end
    _isempty(timwin) && throw(ArgumentError("you need to specify timwin"))
    win = _vector(timwin)
    if !(freqoi isa AbstractString) && length(win) != length(_vector(freqoi))
        throw(ArgumentError("timwin should be of equal length as freqoi"))
    end

    x = _specest_data(dat, polyorder)
    T = eltype(x)
    nchan, ndatsample = size(x)
    t, fsample = _timeaxis(time)
    dattime    = ndatsample / fsample
    padsec     = _checkpad(pad, fsample, ndatsample)
    postpad    = Int(_round((padsec - dattime) * fsample))
    endnsample = Int(_round(padsec * fsample))
    endtime    = padsec

    fin, _, foi = _freqoi(freqoi, fsample, endnsample, endtime)
    if !isempty(foi) && foi[1] == 0
        deleteat!(foi, 1)
        length(win) == length(foi) + 1 && deleteat!(win, 1)
    end
    nfreqoi = length(foi)
    _freqwarnings(fin, foi, endtime, eps() * 1e6)
    timeboi, toi = _timeoi(timeoi, time, t, fsample)
    ntimeboi = length(timeboi)

    if length(win) == 1 && nfreqoi != 1
        win = fill(win[1], nfreqoi)
    end
    winsample = Int.(_round.(win .* fsample))
    smo = _isempty(tapsmofrq) ? Float64[] : _vector(tapsmofrq)

    # the tapers per frequency, multiplied with the wavelets, and their spectra; a wavelet
    # that is longer than the padded data stays zero (and gives NaN); cached, as in MATLAB
    key = (:mtmconvol, String(taper), endnsample, copy(winsample), copy(smo), copy(foi), fsample, deepcopy(taperopt))
    wlt, ntap = let win = win, winsample = winsample, smo = smo
        _cached(key) do
        local wlt, ntap
        wlt = Vector{Matrix{ComplexF64}}(undef, nfreqoi)
        ntap = zeros(nfreqoi)
        for f in 1:nfreqoi
            n = winsample[f]
            if taper in ("dpss", "sine", "sine_old")
                f <= length(smo) || throw(BoundsError(smo, f))
                tap = _tapers(taper, n, smo[f], foi[f], fsample, taperopt)
                if taper == "dpss"
                    isempty(tap) && throw(ArgumentError(
                        "$(round(foi[f], digits=3)) Hz: datalength to short for specified smoothing\ndatalength: $(n/fsample) s, smoothing: $(smo[f]) Hz, minimum smoothing: $(fsample/n) Hz"))
                    size(tap, 1) == 1 && _warn("", "$(foi[f]) Hz: WARNING: using only one taper for specified smoothing")
                end
            else
                tap = _tapers(taper, n, nothing, foi[f], fsample, taperopt)
            end
            ntap[f] = size(tap, 1)
            tappad = cld(endnsample, 2) - fld(n, 2)
            npost  = endnsample - ((tappad - 1) + n) - 1
            anglein = _colon(-(n - 1) / 2, 1.0, (n - 1) / 2) .* ((2 * pi / fsample) * foi[f])
            w = zeros(ComplexF64, size(tap, 1), endnsample)
            for k in 1:size(tap, 1)
                len = max(tappad, 0) + n + max(npost, 0)
                len == endnsample || continue
                wv = complex.(vcat(zeros(max(tappad, 0)), tap[k, :] .* cos.(anglein), zeros(max(npost, 0))),
                              vcat(zeros(max(tappad, 0)), tap[k, :] .* sin.(anglein), zeros(max(npost, 0))))
                w[k, :] = fft(wv)
            end
            wlt[f] = w
        end
        (wlt, ntap)
        end
    end

    conv = _Convolver(x, padtype, postpad)
    maxtap = nfreqoi == 0 ? 0 : Int(maximum(ntap))
    req    = let win = win
        [_reqtime(timeboi, win[f] * fsample, ndatsample) for f in 1:nfreqoi]
    end
    scale  = [sqrt(2 / winsample[f]) for f in 1:nfreqoi]
    if dimord == "tap_chan_freq_time"
        # the tapers that a frequency does not have are NaN
        spectrum = fill(complex(NaN, 0.0), maxtap, nchan, nfreqoi, ntimeboi)
        jobs = [(f, k, k) for f in 1:nfreqoi for k in 1:Int(ntap[f])]
        _convjobs!(spectrum, conv, wlt, req, timeboi, scale, jobs, complex(NaN, 0.0), :tcft)
    elseif dimord == "chan_time_freqtap"
        spectrum = zeros(ComplexF64, nchan, ntimeboi, Int(sum(ntap)))
        offset = cumsum(vcat(0, Int.(ntap)))
        jobs = [(f, k, offset[f] + k) for f in 1:nfreqoi for k in 1:Int(ntap[f])]
        _convjobs!(spectrum, conv, wlt, req, timeboi, scale, jobs, complex(NaN, NaN), :ctft)
    else
        throw(ArgumentError("unknown dimord '$dimord'"))
    end
    return Any[spectrum, copy(ntap), reshape(foi, 1, :), toi]
end
