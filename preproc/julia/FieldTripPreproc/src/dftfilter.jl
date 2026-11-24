"""
    dftfilter(dat, Fs, Fl, dftreplace="zero", dftbandwidth=NaN, dftneighbourwidth=NaN)

Removes line noise at the frequencies `Fl` from the data (channels by samples) with
sampling frequency `Fs`. The method `dftreplace` is one of
- `"zero"`: a sine and cosine are fitted at each frequency and subtracted;
- `"neighbour"`: the amplitude in the band `Fl ± dftbandwidth` is replaced by the mean
  amplitude in the neighbouring bands of width `dftneighbourwidth`, retaining the phase;
- `"neighbour_fft"`: spectrum interpolation, the same in the frequency domain, which
  requires an integer number of cycles of the line frequency in the data.
`dftbandwidth` and `dftneighbourwidth` have one value per frequency; they are not used
for `"zero"`. The defaults of the options are handled by the MATLAB gateway. Port of
`ft_preproc_dftfilter`.
"""
function dftfilter(dat::DataIn, Fs::Real, Fl::Union{Real,AbstractVecOrMat{<:Real}},
                   dftreplace::AbstractString = "zero",
                   dftbandwidth::Union{Real,AbstractVecOrMat{<:Real}} = NaN,
                   dftneighbourwidth::Union{Real,AbstractVecOrMat{<:Real}} = NaN)
    dat = _mat(dat)
    T   = _floattype(dat)
    out = _dftfilter(Matrix{Float64}(dat), Float64(Fs), Float64.(vec(collect(Fl))), dftreplace,
                     Float64.(vec(collect(dftbandwidth))), Float64.(vec(collect(dftneighbourwidth))))
    return _restore(T, out)
end

function _dftfilter(dat::Matrix{Float64}, Fs::Float64, Fl::Vector{Float64}, dftreplace::AbstractString,
                    bw::Vector{Float64}, nw::Vector{Float64})
    nchans, nsamples = size(dat)
    if dftreplace == "zero"
        bw = fill(NaN, length(Fl))
        nw = fill(NaN, length(Fl))
    end

    n = [_round(floor(nsamples * (f / Fs + 100 * eps())) * Fs / f) for f in Fl]
    n = Int.(n)

    if (dftreplace != "zero" && length(n) > 1) || !all(==(n[1]), n)
        # the frequencies require different numbers of samples, apply them one by one
        filt = dat
        for i in eachindex(Fl)
            filt = _dftfilter(filt, Fs, [Fl[i]], dftreplace, [bw[i]], [nw[i]])
        end
        return filt
    end

    time = collect(0:nsamples-1) ./ Fs

    if dftreplace == "zero"
        sel = 1:n[1]
        meandat = _nanmean_rows(dat[:, sel])
        x    = dat .- meandat
        tmp  = cis.(((2 * pi) .* Fl) .* time')         # complex sin and cos
        ampl = (2 .* x[:, sel]) / tmp[:, sel]          # least-squares fit on full cycles
        est  = ampl * tmp
        filt = real.(x .- est)
        return filt .+ meandat

    elseif dftreplace == "neighbour"
        f, b, w = Fl[1], bw[1], nw[1]
        sel = 1:n[1]
        meandat = _nanmean_rows(dat[:, sel])
        x = dat .- meandat
        R = Fs / n[1]                                   # Rayleigh frequency
        nbin  = Int(_round((w + b) / R))
        freqs = collect(-nbin:nbin) .* R .+ f
        tmp   = cis.(((2 * pi) .* freqs) .* time')
        beta  = (2 .* x[:, sel]) / tmp[:, sel]
        stop1 = _nearest(freqs .- f, -b)
        stop2 = _nearest(freqs .- f, b)
        stopbool = falses(length(freqs))
        stopbool[stop1:stop2] .= true
        stopsignal = real.(beta[:, stopbool] * tmp[stopbool, :])
        bs  = beta[:, stopbool]
        bs  = bs ./ abs.(bs)                            # retain the phase
        amp = vec(mean(abs.(beta[:, .!stopbool]), dims = 2))
        bs  = bs .* amp                                 # amplitude of the flanking bands
        replacesignal = real.(bs * tmp[stopbool, :])
        filt = x .- stopsignal .+ replacesignal
        return filt .+ meandat

    elseif dftreplace == "neighbour_fft"
        if n[1] != nsamples
            throw(ArgumentError("Spectrum interpolation requires that the data length fits complete cycles of the powerline frequency, e.g., exact multiples of 20 ms for a 50 Hz line frequency (sampling rate of 1000 Hz)."))
        end
        # the bandwidths are truncated to the number of frequencies (the default has three)
        bw = bw[1:min(end, length(Fl))]
        nw = nw[1:min(end, length(Fl))]
        if length(Fl) != length(bw) || length(Fl) != length(nw)
            throw(ArgumentError("The number of frequencies to interpolate (cfg.dftfreq) should be the same as the number of bandwidths (cfg.dftbandwidth) and bandwidths of neighbours (cfg.neighbourwidth)"))
        end
        nfft = nsamples
        data_fft = _fft_real(dat, 2)
        frq = Fs .* (collect(0:nfft) ./ nfft)
        for i in eachindex(Fl)
            lo, hi = Fl[i] - bw[i], Fl[i] + bw[i]
            smpl2int = _nearest(frq, lo):_nearest(frq, hi)
            smpl4int = vcat(_nearest(frq, lo - nw[i]):(_nearest(frq, lo) - 1),
                            (_nearest(frq, hi) + 1):_nearest(frq, hi + nw[i]))
            mns = vec(mean(abs.(data_fft[:, smpl4int]), dims = 2))
            data_fft[:, smpl2int] = cis.(angle.(data_fft[:, smpl2int])) .* mns
        end
        # ifft(..., 'symmetric') uses the first half of the spectrum only
        return irfft(data_fft[:, 1:nfft÷2+1], nfft, 2)
    else
        throw(ArgumentError("unsupported value for dftreplace: \"$dftreplace\""))
    end
end
