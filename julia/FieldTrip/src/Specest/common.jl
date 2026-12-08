# The steps that the ft_specest functions share: the data, the sampling rate, the padding
# and the frequencies and times of interest, with the same rounding and warnings as the
# MATLAB code.

# The data as in MATLAB: integer data is converted to double (and all data in mtmfft),
# single stays single; then the polynomial of order polyorder is removed (if >= 0) with
# Preproc.polyremoval, with its default: the time axis of the basis functions is
# standardized. The MATLAB functions use the copy of ft_preproc_polyremoval in
# specest/private, an older version that uses the unscaled time axis (the sample index);
# the result is the same up to rounding, which is larger for the unscaled time axis
# (ill-conditioned for higher orders and long data).
function _specest_data(dat, polyorder; todouble::Bool = false)
    x = _mat(dat)
    T = (todouble || !(eltype(x) <: AbstractFloat)) ? Float64 : eltype(x)
    x = Matrix{T}(x)
    po = _scalar(polyorder)
    if po >= 0
        x = polyremoval(x, po)[1]
    end
    return x
end

# the time axis as a vector, and the sampling rate 1/mean(diff(time))
function _timeaxis(time)
    t = _vector(time)
    fsample = 1 / (length(t) < 2 ? NaN : sum(diff(t)) / (length(t) - 1))
    isfinite(fsample) || throw(ArgumentError("the sampling rate cannot be determined from the time axis (NaN and Inf not allowed)"))
    return t, fsample
end

# the check of pad (in seconds) against the data, and pad itself (the length of the data
# if it is not specified)
function _checkpad(pad, fsample, ndatsample)
    if pad !== nothing && !_isempty(pad)
        p = Float64(_scalar(pad))
        _round(p * fsample) < ndatsample && throw(ArgumentError("the padding that you specified is shorter than the data"))
        return p
    end
    return ndatsample / fsample
end

# freqoi ('all' or a vector) to frequency bins and frequencies: returns the input (as a
# vector, or nothing for 'all'), freqboi and freqoi
function _freqoi(freqoi, fsample, endnsample, endtime)
    if freqoi isa AbstractString
        freqoi == "all" || throw(ArgumentError("freqoi should be 'all' or a vector"))
        lim = _round.([0.0, fsample / 2] ./ (fsample / endnsample)) .+ 1
        freqboi = collect(Int(lim[1]):Int(lim[2]))
        return nothing, freqboi, (freqboi .- 1) ./ endtime
    end
    fin = _vector(freqoi)
    freqboi = sort(unique(Int.(_round.(fin ./ (fsample / endnsample)) .+ 1)))
    return fin, freqboi, (freqboi .- 1) ./ endtime
end

function _freqwarnings(fin, freqoi, endtime, tol)
    fin === nothing && return nothing
    rayl = 1 / endtime
    if any(rem.(fin, rayl) .!= 0)
        _warn("", "padding not sufficient for requested frequency resolution, for more information please see the FAQs on www.ru.nl/neuroimaging/fieldtrip")
    end
    if length(fin) != length(freqoi)
        _warn("", "output frequencies are different from input frequencies, multiples of the same bin were requested but not given")
    elseif any(abs.(fin .- freqoi) .>= tol)
        _warn("", "output frequencies are different from input frequencies")
    end
    return nothing
end

# timeoi ('all' or a vector) to sample indices and times; timeoi 'all' returns the time
# axis as it was given (a row in MATLAB)
function _timeoi(timeoi, time, t, fsample)
    offset = _round(t[1] * fsample)
    if timeoi isa AbstractString
        timeoi == "all" || throw(ArgumentError("timeoi should be 'all' or a vector"))
        return collect(1:length(t)), reshape(collect(Float64, t), 1, :)
    end
    tin = _vector(timeoi)
    toi = sort(unique(_round.(tin .* fsample) ./ fsample))
    timeboi = Int.(_round.(toi .* fsample .- offset) .+ 1)
    if length(tin) != length(toi)
        _warn("", "output time-bins are different from input time-bins, multiples of the same bin were requested but not given")
    elseif any(abs.(tin .- toi) .>= eps() * 1e6)
        _warn("", "output time-bins are different from input time-bins")
    end
    return timeboi, reshape(toi, 1, :)
end

# The convolution of the data with wavelets in the frequency domain, as in MATLAB
# fftshift(ifft(datspectrum .* wavelet, [], 2), 2), but on the transposed data (samples by
# channels), so that the transforms run along contiguous columns, with one FFTW plan for
# all wavelets, and with only the requested samples taken from the result (instead of the
# whole fftshift).
struct _Convolver{T<:AbstractFloat,P}
    D::Matrix{Complex{T}}      # the spectrum of the padded data, samples by channels
    buf::Matrix{Complex{T}}
    plan::P
end
function _Convolver(dat::Matrix{T}, padtype, postpad::Int) where {T}
    p = postpad == 0 ? dat : padding(dat, padtype, 0; postpadlength = postpad)
    D = _fft_real(_transpose(Matrix{T}(p)), 1)
    buf = similar(D)
    return _Convolver{T,typeof(plan_ifft!(buf, 1))}(D, buf, plan_ifft!(buf, 1))
end

# a copy for another task, with its own buffer and plan (the spectrum of the data is shared)
function _Convolver(c::_Convolver{T,P}) where {T,P}
    buf = similar(c.D)
    return _Convolver{T,P}(c.D, buf, plan_ifft!(buf, 1))
end

# The convolutions of mtmconvol and wavelet as jobs (f, k, i): the wavelet spectrum
# wlt[f][k, :] (a matrix of tapers by samples) at the times req[f] (positions in timeoi),
# scaled by scale[f], stored as spectrum[k, :, f, :] (tcft, tapers by channels by
# frequencies by times) or spectrum[:, :, i] (channels by times by frequency-tapers), or
# spectrum[:, f, :] for wavelet (k = 0). The jobs are split over the Julia threads; each
# writes its own part of the spectrum, and the result does not depend on the number of
# threads.
function _convjobs!(spectrum, c::_Convolver{T}, wlt, req, timeboi, scale, jobs, nanval, layout::Symbol) where {T}
    nchan, ntimeboi = size(c.D, 2), length(timeboi)
    work = nchan * size(c.D, 1) * max(length(jobs), 1) * 8
    _parallel_ranges(length(jobs), work) do r
        cr = length(r) == length(jobs) ? c : _Convolver(c)
        for j in r
            f, k, i = jobs[j]
            w = layout === :wavelet ? wlt[f] : view(wlt[f], k, :)
            tmp = fill(nanval, nchan, ntimeboi)
            if !isempty(req[f])
                y = _convolve(cr, Complex{T}.(w), timeboi[req[f]])
                # wavelet scales in the precision of the data, before it is stored as double
                layout === :wavelet && (y .*= T(scale[f]))
                tmp[:, req[f]] = transpose(y)
            end
            if layout === :tcft
                spectrum[k, :, f, :] = tmp .* scale[f]
            elseif layout === :ctft
                spectrum[:, :, i] = tmp .* scale[f]
            else
                spectrum[:, f, :] = tmp
            end
        end
    end
    return spectrum
end

# the convolution with the wavelet whose spectrum is w (a vector, in the precision of the
# data), at the samples s (sample numbers of the data); returns length(s) by channels
function _convolve(c::_Convolver{T}, w::AbstractVector{Complex{T}}, s::AbstractVector{Int}) where {T}
    L = size(c.D, 1)
    c.buf .= c.D .* w
    c.plan * c.buf
    # fftshift moves sample j of the result to mod(j - 1 + fld(L, 2), L) + 1
    idx = mod.(s .- 1 .- fld(L, 2), L) .+ 1
    return c.buf[idx, :]
end

# Numbers of samples that are computed from times and the sampling rate (which is
# 1/mean(diff(time)), and can be off in the last bit) are whole numbers up to rounding.
# Within a relative tolerance of 1e-9 of a whole number they are taken as that number, so
# that ceil, floor and comparisons do not depend on the last bit. (The MATLAB code
# compares and rounds them as they are: e.g. ceil(1.3e-13) = 1 sample of padding where 0
# is meant, for a time axis at 300 Hz.)
_snap(x::Real) = (r = round(x); abs(x - r) <= 1e-9 * max(1, abs(x)) ? r : x)
_ceil(x::Real)  = Int(ceil(_snap(x)))
_floor(x::Real) = Int(floor(_snap(x)))

# the samples b for which the wavelet of length nsample (in samples, possibly not a whole
# number) fits in the data: b >= nsample/2 and b < ndatsample - nsample/2
function _reqtime(timeboi, nsample, ndatsample)
    lo = _snap(nsample / 2)
    hi = _snap(ndatsample - nsample / 2)
    return findall(b -> b >= lo && b < hi, timeboi)
end

# keyword arguments that the MATLAB functions accept but that have no effect here
const _NOEFFECT = (:feedback, :verbose, :output, :ntaper)

# ---------------------------------------------------------------------------------
# A cache of tapers and wavelet spectra, as the persistent variables of the MATLAB
# functions (which keep those of the previous call): computing them again for every trial
# of equal length is a large part of the time. The least recently used entries are removed
# when the total size exceeds _CACHEMAXBYTES. The cached values are not modified by the
# callers. Errors are not cached.
const _CACHE = Dict{Any,Tuple{Any,Int}}()   # key => (value, size in bytes)
const _CACHEKEYS = Any[]                    # the keys, least recently used first
const _CACHEBYTES = Ref(0)
const _CACHEMAXBYTES = Ref(512 * 2^20)
const _CACHELOCK = ReentrantLock()

_bytes(x::AbstractArray) = isbitstype(eltype(x)) ? sizeof(x) : sum(_bytes, x; init = 0)
_bytes(x::Tuple) = sum(_bytes, x; init = 0)
_bytes(x) = 0

function _cached(f, key)
    hit, v = lock(_CACHELOCK) do
        if haskey(_CACHE, key)
            deleteat!(_CACHEKEYS, findfirst(isequal(key), _CACHEKEYS))
            push!(_CACHEKEYS, key)
            return true, _CACHE[key][1]
        end
        return false, nothing
    end
    hit && return v
    val = f()
    b = _bytes(val)
    lock(_CACHELOCK) do
        if b <= _CACHEMAXBYTES[] && !haskey(_CACHE, key)
            _CACHE[key] = (val, b)
            push!(_CACHEKEYS, key)
            _CACHEBYTES[] += b
            while _CACHEBYTES[] > _CACHEMAXBYTES[]
                old = popfirst!(_CACHEKEYS)
                _CACHEBYTES[] -= _CACHE[old][2]
                delete!(_CACHE, old)
            end
        end
    end
    return val
end

"""
    _clearcache()

Empties the cache of tapers and wavelet spectra.
"""
function _clearcache()
    lock(_CACHELOCK) do
        empty!(_CACHE)
        empty!(_CACHEKEYS)
        _CACHEBYTES[] = 0
    end
    return nothing
end
