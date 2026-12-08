"""
    wavelet(dat, time; freqoi="all", timeoi="all", width=7, gwidth=3, pad=[],
            padtype="zero", polyorder=0)

Port of `ft_specest_wavelet`: time-frequency analysis with Morlet wavelets, by
multiplication in the frequency domain. `dat` is channels by samples, `time` the time
axis in seconds. Returns `Any[spectrum, freqoi, timeoi]`, with `spectrum` channels by
frequencies by times (NaN where the wavelet does not fit in the data). The options
`feedback`, `verbose`, and `output`, `tapsmofrq`, `weightopt` and `ntaper` (which
`ft_freqanalysis` passes to all methods) are accepted and have no effect.

The wavelets are applied by convolution, as in `mtmconvol` (the spectrum of the wavelet is
`fft(wavelet, [], 1).'`). The MATLAB code up to and including FieldTrip of 4 Dec 2026 used
the conjugate transpose (`'`), i.e. a cross-correlation, which for the symmetric Morlet
wavelets gives the same values for an odd number of samples N, but for an even N moves
the window by one sample (from b-N/2+1..b+N/2 to b-N/2..b+N/2-1), so that the first time
`b = N/2` used one sample before the start of the data.
"""
function wavelet(dat::DataIn, time; freqoi = "all", timeoi = "all", width = 7, gwidth = 3, pad = nothing,
                 padtype = "zero", polyorder = 0, feedback = nothing, verbose = true,
                 output = nothing, tapsmofrq = nothing, weightopt = nothing, ntaper = nothing)
    x = _specest_data(dat, polyorder)
    T = eltype(x)
    nchan, ndatsample = size(x)
    t, fsample = _timeaxis(time)
    dattime    = ndatsample / fsample
    padsec     = _checkpad(pad, fsample, ndatsample)
    postpad    = Int(_round((padsec - dattime) * fsample))
    endnsample = Int(_round(padsec * fsample))
    endtime    = padsec

    fin, freqboi, foi = _freqoi(freqoi, fsample, endnsample, endtime)
    if !isempty(foi) && foi[1] == 0
        deleteat!(foi, 1)
        deleteat!(freqboi, 1)
    end
    nfreqoi = length(foi)
    _freqwarnings(fin, foi, endtime, eps() * 1e6)
    timeboi, toi = _timeoi(timeoi, time, t, fsample)
    ntimeboi = length(timeboi)

    w  = _vector(width)
    w  = length(w) == 1 ? fill(w[1], nfreqoi) : w
    gw = Float64(_scalar(gwidth))

    # the wavelets and their spectra, cached
    wlt, taplen = let w = w
        _cached((:wavelet, endnsample, copy(foi), copy(w), gw, fsample)) do
        local wlt, taplen
        wlt    = Vector{Vector{ComplexF64}}(undef, nfreqoi)
        taplen = zeros(Int, nfreqoi)
        for f in 1:nfreqoi
            dt = 1 / fsample
            sf = foi[f] / w[f]
            st = 1 / (2 * pi * sf)
            toi2 = _colon(-gw * st, dt, gw * st)
            A   = 1 / sqrt(st * sqrt(pi))
            tap = A .* exp.(-toi2 .^ 2 ./ (2 * st^2))
            n   = length(tap)
            taplen[f] = n
            ins = cld(endnsample, 2) - fld(n, 2)
            npost = endnsample - ((ins - 1) + n) - 1
            ind = _colon(-(n - 1) / 2, 1.0, (n - 1) / 2) .* ((2 * pi / fsample) * foi[f])
            wv  = complex.(vcat(zeros(max(ins, 0)), tap .* cos.(ind), zeros(max(npost, 0))),
                           vcat(zeros(max(ins, 0)), tap .* sin.(ind), zeros(max(npost, 0))))
            # fft(wavelet, [], 1).' as in mtmconvol, a convolution (MATLAB up to 4 Dec 2026 had
            # the conjugate transpose ', a cross-correlation, see the help)
            wlt[f] = fft(wv)
        end
        (wlt, taplen)
        end
    end

    spectrum = fill(complex(NaN, NaN), nchan, nfreqoi, ntimeboi)
    conv = _Convolver(x, padtype, postpad)
    # the times for which the wavelet fits in the data: the convolution uses the samples
    # b-N/2+1 to b+N/2 for an even length N, so the first one is b >= N/2
    req = [_reqtime(timeboi, taplen[f], ndatsample) for f in 1:nfreqoi]
    jobs = [(f, 0, f) for f in 1:nfreqoi if !isempty(req[f])]
    scale = fill(sqrt(2 / fsample), nfreqoi)
    _convjobs!(spectrum, conv, wlt, req, timeboi, scale, jobs, complex(NaN, NaN), :wavelet)
    return Any[spectrum, reshape(foi, 1, :), toi]
end
