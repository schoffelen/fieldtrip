"""
    hilbert(dat, time; freqoi=[], timeoi="all", width=1, bpfilttype="but", bpfiltord=[],
            bpfiltdir=[], bpinstabilityfix="no", bpfiltdf=[], bpfiltwintype=[], bpfiltdev=[],
            pad=[], padtype="zero", polyorder=0, edgeartnan=false)

Port of `ft_specest_hilbert`: time-frequency analysis by band-pass filtering the data
around each frequency (`freqoi` ± `width`, with `FieldTrip.Preproc.bandpassfilter`)
followed by the Hilbert transform. Returns `Any[spectrum, freqoi, timeoi]`, with
`spectrum` channels by frequencies by times. The default `freqoi` is 50 frequencies from
`2*width` to a third of the sampling rate; frequencies whose band would include 0 Hz are
left out with a warning. With `edgeartnan` (FIR filters with a given order only) the
samples with edge artifacts are NaN. The options `feedback`, `verbose`, and `output`,
`tapsmofrq`, `weightopt` and `ntaper` (which `ft_freqanalysis` passes to all methods) are
accepted and have no effect. Not exported, because `FieldTrip.Preproc.hilbert` is.

Unlike the MATLAB code (up to and including FieldTrip of 4 Dec 2026), with `edgeartnan`
and a selection of `timeoi` the times that are not in the edges are stored at their
positions in `timeoi`; MATLAB indexed the spectrum with their sample numbers, which
extended the time axis (with zeros) to the last sample number.
"""
function hilbert(dat::DataIn, time; freqoi = nothing, timeoi = "all", width = 1, bpfilttype = nothing,
                 bpfiltord = nothing, bpfiltdir = nothing, bpinstabilityfix = "no", bpfiltdf = nothing,
                 bpfiltwintype = nothing, bpfiltdev = nothing, pad = nothing, padtype = "zero",
                 polyorder = 0, feedback = nothing, verbose = true, edgeartnan = false,
                 output = nothing, tapsmofrq = nothing, weightopt = nothing, ntaper = nothing)
    edgeartnan = _istrue(_default(edgeartnan, false))
    ftype = String(_default(bpfilttype, "but"))
    fdir  = String(_default(bpfiltdir, ftype == "firws" ? "onepass-zerophase" : "twopass"))
    if edgeartnan && !(ftype in ("firws", "fir", "firls"))
        throw(ArgumentError("edge artifacts are only exactly defined, and can only be replaced by NaNs, for FIR filters"))
    elseif edgeartnan && _isempty(bpfiltord)
        throw(ArgumentError("the filter order for the FIR filters needs to be specified for edge artifact replacement"))
    end

    nchan, ndatsample = size(_mat(dat))
    t, fsample = _timeaxis(time)
    dattime = ndatsample / fsample
    w = _vector(width)
    if _isempty(freqoi)
        length(w) == 1 || throw(ArgumentError("a default freqoi requires a scalar width"))
        foi = _linspace(2 * w[1], fsample / 3, 50)
    else
        foi = _vector(freqoi)
    end
    foi = foi[foi .!= 0]
    nfreqoi = length(foi)
    w = length(w) == 1 ? fill(w[1], nfreqoi) : w

    x = _specest_data(dat, polyorder)
    padsec  = _checkpad(pad, fsample, ndatsample)
    npad    = _snap((padsec - dattime) * fsample)
    prepad  = _floor(npad / 2)
    postpad = _ceil(npad / 2)
    timeboi, toi = _timeoi(timeoi, time, t, fsample)
    ntimeboi = length(timeboi)

    ord = _isempty(bpfiltord) ? nothing : _vector(bpfiltord)
    ord !== nothing && length(ord) == 1 && (ord = fill(ord[1], nfreqoi))

    filtfreq = Vector{Vector{Float64}}()
    invalid  = Int[]
    for f in 1:nfreqoi
        band = [foi[f] - w[f], foi[f] + w[f]]
        if all(sign.(band) .== 1)
            push!(filtfreq, band)
        else
            push!(invalid, f)
            _warn("", "frequency $(round(foi[f], digits=2)) Hz cannot be estimated with resolution $(round(w[f], digits=2)) Hz")
        end
    end
    deleteat!(foi, invalid)
    nfreqoi = length(filtfreq)

    spectrum = fill(complex(NaN, NaN), nchan, nfreqoi, ntimeboi)
    # the frequencies are split over the Julia threads; each writes spectrum[:, f, :]
    let x = x, ord = ord, filtfreq = filtfreq
        _parallel_ranges(nfreqoi, 64 * nchan * ndatsample * nfreqoi) do r
            _hilbert_freqs!(spectrum, r, x, fsample, filtfreq, ord, ftype, fdir, bpinstabilityfix, bpfiltdf,
                            bpfiltwintype, bpfiltdev, prepad, postpad, padtype, timeboi, edgeartnan, ndatsample)
        end
    end
    return Any[spectrum, reshape(foi, 1, :), toi]
end

# the band-pass filter and Hilbert transform for the frequencies r
function _hilbert_freqs!(spectrum, r, x, fsample, filtfreq, ord, ftype, fdir, bpinstabilityfix, bpfiltdf,
                         bpfiltwintype, bpfiltdev, prepad, postpad, padtype, timeboi, edgeartnan, ndatsample)
    for f in r
        o   = ord === nothing ? nothing : ord[f]
        flt = Preproc.bandpassfilter(x, fsample, filtfreq[f]; order = o, type = ftype, dir = fdir,
                                     instabilityfix = bpinstabilityfix, df = bpfiltdf, wintype = bpfiltwintype,
                                     dev = bpfiltdev)[1]
        p   = (prepad == 0 && postpad == 0) ? flt : padding(flt, padtype, prepad; postpadlength = postpad)
        dum = Preproc.hilbert(p; option = "complex")
        if !edgeartnan
            spectrum[:, f, :] = dum[:, timeboi .+ prepad]
        else
            n = Int(o)
            edge = if fdir in ("onepass", "onepass-minphase")
                collect(1:n)
            elseif fdir == "onepass-reverse"
                collect((ndatsample - n + 1):ndatsample)
            elseif fdir in ("twopass", "twopass-reverse", "twopass-average")
                vcat(1:n, (ndatsample - n + 1):ndatsample)
            elseif fdir in ("onepass-zerophase", "onepass-reverse-zerophase")
                h = cld(n, 2)
                vcat(1:h, (ndatsample - h + 1):ndatsample)
            else
                throw(ArgumentError("unknown filter direction '$fdir'"))
            end
            # the times of interest that are not in the edges, as positions in timeoi
            keep = findall(b -> !(b in edge), timeboi)
            spectrum[:, f, keep] = dum[:, timeboi[keep] .+ prepad]
        end
    end
    return spectrum
end
