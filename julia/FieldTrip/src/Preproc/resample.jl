"""
    resample(dat, Fold, Fnew, method; variants=nothing)

Resamples the data (channels by samples) from the sampling frequency `Fold` to `Fnew`,
with `method` one of
- `"resample"`: polyphase anti-aliasing filter (firls and Kaiser window), as MATLAB
  `resample`; `Fnew` is adjusted to the rational approximation of `Fold/Fnew`;
- `"decimate"`: Chebyshev type I filter (zero-phase) and taking every `round(Fold/Fnew)`th
  sample, as MATLAB `decimate`;
- `"downsample"`: every `round(Fold/Fnew)`th sample, without filtering;
- `"fft"`: by truncating or zero-padding the spectrum.
`variants` selects whether the Signal Processing Toolbox (`"matlab"`, the default) or
the replacements in fieldtrip/external/signal (`"compat"`) are reproduced, as a `Dict`
with the keys `"resample"` and `"filtfilt"` (as the MATLAB gateway passes it): these
differ for `"resample"` (the normalisation of the filter) and slightly for `"decimate"`
(filtfilt).
Returns `[datout, tim, Fnew]`, where `tim` is the resampled sample index `1:nsamples`.
Port of `ft_preproc_resample`.
"""
function resample(dat::DataIn, Fold::Real, Fnew::Real, method::AbstractString; variants=nothing)
    variant = _variant(variants, method == "decimate" ? "filtfilt" : "resample")
    _checkvariant(variant)
    dat = _mat(dat)
    _nanwarning(dat)
    Fold == Fnew && _warn("", "requested sampling rate after resampling is the same as the sampling rate of the data, no resampling is performed")
    nsamples = size(dat, 2)
    tim = _resample(reshape(collect(1.0:nsamples), 1, :), Float64(Fold), Float64(Fnew), method, variant)[1]
    datout, Fnew = _resample(dat, Float64(Fold), Float64(Fnew), method, variant)
    return Any[datout, tim, Fnew]
end

function _resample(dat::AbstractMatrix, Fold::Float64, Fnew::Float64, method::AbstractString, variant::AbstractString)
    nchans, nsamples = size(dat)
    Fold == Fnew && return (Array(dat), Fnew)

    if method == "downsample"
        # without conversion to double; a channel with a NaN becomes all NaN
        fac = Int(_round(Fold / Fnew))
        # with upsampling the factor is 0, and 1:0:end is empty in MATLAB
        datout = fac > 0 ? Array(dat[:, 1:fac:end]) : Array(dat[:, 1:0])
        if eltype(dat) <: AbstractFloat
            datout[vec(any(isnan, dat, dims = 2)), :] .= NaN
        end
        return (datout, Fnew)
    end

    T = eltype(dat)
    x = Matrix{Float64}(dat)
    nanchan = vec(any(isnan, x, dims = 2))
    x[nanchan, :] .= 0                 # temporarily replaced by zeros

    if method == "resample"
        fold, fnew = _rat(Fold / Fnew)
        Fnew = Fold * (fnew / fold)
        datout = _polyphase(x, fnew, fold, variant)
    elseif method == "decimate"
        fac = Int(_round(Fold / Fnew))
        datout = zeros(nchans, ceil(Int, nsamples / fac))
        for i in 1:nchans
            datout[i, :] = _decimate(x[i, :], fac, variant)
        end
    elseif method == "fft"
        fac = Fnew / Fold
        nresampled = floor(Int, nsamples * fac)
        fac = nresampled / nsamples
        datfft = fftshift(_fft_real(x, 2), 2)
        middle = nsamples ÷ 2 + 1
        if fac > 1
            npad = (nresampled - nsamples) ÷ 2
            if iseven(nsamples)
                datfft = datfft[:, 2:end]   # the non-symmetric DFT coefficient
            end
            z = zeros(ComplexF64, nchans, npad)
            datfft = hcat(z, datfft, z)
        else
            ncut = nresampled ÷ 2
            datfft = datfft[:, middle-ncut:middle+ncut]
        end
        datout = fac .* _ifft_rows(ifftshift(datfft, 2))
    else
        throw(ArgumentError("unsupported resampling method"))
    end

    if any(nanchan)
        datout = datout isa AbstractMatrix{<:Complex} ? datout : Matrix{Float64}(datout)
        datout[nanchan, :] .= NaN
    end

    # convert back into the original element type
    if datout isa AbstractMatrix{<:Complex}
        return (T <: AbstractFloat ? Matrix{Complex{T}}(datout) : datout, Fnew)
    end
    return (_restore(T, Matrix{Float64}(datout)), Fnew)
end

# The anti-aliasing filter of resample for the reduced ratio p/q, as the toolbox designs
# it: firls with a Kaiser window (beta 5) of 2*10*max(p,q)+1 coefficients. Designing it
# takes as long as the convolution, so the filters are kept (they are small: 8 bytes per
# coefficient, and only a few ratios are used); the cached vector is not modified.
const _RESAMPLEFILTERS = Dict{Tuple{Int,Int,String},Vector{Float64}}()
const _RESAMPLEFILTERLOCK = ReentrantLock()

function _resamplefilter(p::Int, q::Int, variant::String)
    key = (p, q, variant)
    h = lock(() -> get(_RESAMPLEFILTERS, key, nothing), _RESAMPLEFILTERLOCK)
    h === nothing || return h
    pqmax = max(p, q)
    fc = 1 / 2 / pqmax
    L  = 2 * 10 * pqmax + 1
    h  = _firls_any(L - 1, [0, 2fc, 2fc, 1], [1.0, 1, 0, 0], variant) .* _kaiser(L, 5.0, variant)
    if variant == "matlab"
        h = p .* h ./ sum(h)
    end
    lock(_RESAMPLEFILTERLOCK) do
        length(_RESAMPLEFILTERS) >= 256 && empty!(_RESAMPLEFILTERS)
        _RESAMPLEFILTERS[key] = h
    end
    return h
end

# resample(x', p, q)': upsampling by p, the default anti-aliasing filter, and
# downsampling by q, applied along the rows
function _polyphase(x::Matrix{Float64}, p::Int, q::Int, variant::AbstractString)
    st = _polyphase_setup(size(x, 2), p, q, variant)
    st === nothing && return copy(x)
    return _polyphase!(zeros(size(x, 1), st.Ly), x, st)
end

# The reduced ratio, the padded filter, the delay and the number of output samples of
# _polyphase for data of Lx samples; nothing if the ratio is 1 (no resampling).
function _polyphase_setup(Lx::Int, p::Int, q::Int, variant::AbstractString)
    if variant == "matlab"
        p, q = _rat(p / q, 1e-12)
    else
        g = gcd(p, q)
        p, q = p ÷ g, q ÷ g
    end
    p == 1 && q == 1 && return nothing

    # the filter (designed once per p, q and variant)
    h = _resamplefilter(p, q, String(variant))
    L = length(h)

    # zero padding of the filter and the delay
    Lhalf = (L - 1) / 2
    nz    = floor(Int, q - mod(Lhalf, q))
    delay = floor(Int, ceil(Lhalf + nz) / q)
    nz1   = 0
    while ceil(((Lx - 1) * p + L + nz + nz1) / q) - delay < ceil(Lx * p / q)
        nz1 += 1
    end
    hpad = vcat(zeros(nz), h, zeros(nz1))
    Ly   = ceil(Int, Lx * p / q)
    return (p = p, q = q, hpad = hpad, delay = delay, Ly = Ly, compat = variant == "compat")
end

# _polyphase into y (rows of x by st.Ly, overwritten), e.g. a contiguous view of a buffer
# that is reused, which avoids the page faults of a new large array at every call.
# upfirdn(x, hpad, p, q), of which only the samples delay+1:delay+Ly are kept; sample k of
# the output is sample (k-1)*q+1 of the full convolution of the upsampled data with the
# filter. The indices do not depend on the channel, so the channels are in the inner loop,
# which reads a contiguous column of x; for each channel the terms are added in the same
# order as in a loop over the channels outside.
function _polyphase!(y::AbstractMatrix{Float64}, x::Matrix{Float64}, st)
    size(y) == (size(x, 1), st.Ly) || throw(DimensionMismatch("the output of _polyphase! should be $(size(x, 1)) by $(st.Ly)"))
    fill!(y, 0.0)
    nchan = size(x, 1)
    p, q, hpad, delay, Ly = st.p, st.q, st.hpad, st.delay, st.Ly
    # the output samples are split over the threads
    _parallel_ranges(Ly, nchan * Ly * cld(length(hpad), p)) do r
        _polyphase_samples!(y, x, hpad, p, q, delay, r)
    end
    if st.compat
        y .*= p                              # upfirdn in external/signal scales by p
    end
    return y
end

# the output samples r of _polyphase
function _polyphase_samples!(y::AbstractMatrix{Float64}, x::Matrix{Float64}, hpad::Vector{Float64},
                             p::Int, q::Int, delay::Int, r::UnitRange{Int})
    nchan, Lx = size(x)
    Lh = length(hpad)
    @inbounds for k in r
        m = (delay + k - 1) * q + 1          # index in the convolution
        # the upsampled sample m-j+1 is nonzero if (m-j) is a multiple of p
        j = mod(m - 1, p) + 1
        while j <= Lh
            i = (m - j) ÷ p + 1              # index in x
            i < 1 && break
            if i <= Lx
                hj = hpad[j]
                @simd for c in 1:nchan
                    y[c, k] += x[c, i] * hj
                end
            end
            j += p
        end
    end
    return y
end
