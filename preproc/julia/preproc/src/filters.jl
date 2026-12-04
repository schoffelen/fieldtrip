# The filter family: ft_preproc_lowpassfilter, _highpassfilter, _bandpassfilter and
# _bandstopfilter, with the private functions of preproc (filter_with_correction,
# fir_filterdcpadded, firws, fir_df, firwsord, invfirwsord, kaiserbeta, windows,
# minphaserceps) and the Signal Processing Toolbox functions they need (butter, fir1,
# fir2, firls, hamming, fftfilt, roots, poly).
#
# The public functions resolve the options; internally, an option that was not given is
# NaN. Where the toolbox function and its replacement in fieldtrip/external/signal differ,
# `variants` selects which is reproduced, per function: a vector of four strings for
# butter, fir1, filtfilt and firls.
#
# Warnings are collected in a vector of (identifier, message) pairs while filtering, and
# then given with _warn.

const _Warnings = Vector{Tuple{String,String}}

_given(x::Real) = !isnan(x)
_given(x::AbstractArray) = !isempty(x) && !all(isnan, x)

# ---------------------------------------------------------------------------------
# MATLAB functions

# poly(e) for a vector of roots
function _poly(e::AbstractVector{<:Number})
    e = [x for x in e if isfinite(x)]
    n = length(e)
    c = zeros(ComplexF64, n + 1)
    c[1] = 1
    for j in 1:n
        c[2:j+1] = c[2:j+1] .- e[j] .* c[1:j]
    end
    pos = sort(e[imag.(e) .> 0], by = x -> (real(x), imag(x)))
    neg = sort(conj.(e[imag.(e) .< 0]), by = x -> (real(x), imag(x)))
    return pos == neg ? real.(c) : c
end

# roots(c): the eigenvalues of the companion matrix, without leading and trailing zeros
function _roots(c::AbstractVector{<:Real})
    c = collect(Float64, c)
    nz = findall(!=(0), c)
    isempty(nz) && return ComplexF64[]
    ntrail = length(c) - nz[end]               # trailing zeros are roots at zero
    c = c[nz[1]:nz[end]]
    n = length(c)
    r = zeros(ComplexF64, ntrail)
    if n > 1
        A = diagm(-1 => ones(n - 2))
        A[1, :] = -c[2:n] ./ c[1]
        r = vcat(complex.(eigvals(A)), r)
    end
    return r
end

# a:d:b as MATLAB computes it, the first half from a and the second half from the end
function _colon(a::Float64, d::Float64, b::Float64)
    n = floor(Int, (b - a) / d * (1 + eps()))
    e = a + n * d
    return [k <= n / 2 ? a + k * d : e - (n - k) * d for k in 0:n]
end

# linear interpolation as interp1(x, v, xq) with x increasing
function _interp1(x::AbstractVector{Float64}, v::AbstractVector{Float64}, xq::AbstractVector{Float64})
    out = similar(xq)
    for (i, q) in pairs(xq)
        k = searchsortedlast(x, q)
        if k == length(x)
            out[i] = q == x[end] ? v[end] : NaN
        elseif k == 0
            out[i] = NaN
        else
            out[i] = v[k] + (q - x[k]) * (v[k+1] - v[k]) / (x[k+1] - x[k])
        end
    end
    return out
end

# polyval(b, x)
_polyval(b::AbstractVector, x::Number) = foldl((acc, c) -> acc * x + c, b; init = zero(x))

# ---------------------------------------------------------------------------------
# filter design

# hamming(L) of the toolbox (symmetric), as a vector
function _hamming(n::Int)
    n == 1 && return [1.0]
    half = iseven(n) ? n ÷ 2 : (n + 1) ÷ 2
    x = collect(0:half-1) ./ (n - 1)
    w = 0.54 .- 0.46 .* cos.(2 * pi .* x)
    return iseven(n) ? vcat(w, reverse(w)) : vcat(w, w[end-1:-1:1])
end

# [b, a] = butter(n, Wn, ftype) with ftype "low", "high", "bandpass" or "stop"
function _butter(n::Int, Wn::Vector{Float64}, ftype::String, variant::String)
    # the validation of the cutoff frequencies, in the same order as the MATLAB functions
    if variant == "compat"
        length(Wn) == 2 && !(Wn[1] < Wn[2]) && throw(ArgumentError("butter: first band edge must be smaller than second"))
        all(w -> 0 <= w <= 1, Wn) || throw(ArgumentError("butter: critical frequencies must be in (0 1)"))
    else
        all(w -> w > 0, Wn) || throw(ArgumentError("Expected Wn to be positive."))
        all(w -> w < 1, Wn) || throw(ArgumentError("The specified frequencies must be over the (0,1) interval."))
    end
    if variant == "compat"
        return _butter_compat(n, Wn, ftype)
    end
    # the toolbox: analog prototype, frequency transformation and bilinear transform of
    # the poles (the toolbox does this in state space and takes the eigenvalues), with
    # the zeros and gain computed analytically as in its buttzeros
    fs = 2.0
    u  = 2 * fs .* tan.(pi .* Wn ./ fs)
    ptemp = [exp(im * (pi * k / (2n) + pi / 2)) for k in 1:2:n-1]
    p  = ComplexF64[]
    for v in ptemp
        push!(p, v, conj(v))
    end
    isodd(n) && push!(p, -1)
    if length(Wn) == 1
        W1 = u[1]
        s = ftype == "low" ? W1 .* p : W1 ./ p
    else
        Bw = u[2] - u[1]
        W1 = sqrt(u[1] * u[2])
        if ftype == "bandpass"
            b = p .* (Bw / 2)
        else
            b = (Bw / 2) ./ p
        end
        d = sqrt.(b .^ 2 .- W1^2)
        s = vcat(b .+ d, b .- d)
    end
    pd = (1 .+ s ./ (2fs)) ./ (1 .- s ./ (2fs))
    Wd = 2 * atan(W1, 4)
    if ftype == "low"
        z = fill(-1.0 + 0im, n)
        k = real(prod(1 .- pd)) / 2^n
    elseif ftype == "high"
        z = fill(1.0 + 0im, n)
        k = real(prod(1 .+ pd)) / 2^n
    elseif ftype == "bandpass"
        z = ComplexF64.(vcat(ones(n), -ones(n)))
        zWn = exp(im * Wd)
        k = real(prod(zWn .- pd) / prod(zWn .- z))
    else
        z = [exp(im * Wd * (-1)^j) for j in 0:2n-1]
        k = real(prod(1 .- pd) / prod(1 .- z))
    end
    den = real.(_poly(pd))
    num = vcat(zeros(length(pd) - length(z)), k .* real.(_poly(z)))
    return num, den
end

# butter of fieldtrip/external/signal (from Octave)
function _butter_compat(n::Int, W::Vector{Float64}, ftype::String)
    stop = ftype in ("high", "stop")
    T = 2.0
    W = 2 / T .* tan.(pi .* W ./ T)
    C = 1.0
    pole = [C * exp(im * pi * (2k + n - 1) / (2n)) for k in 1:n]
    isodd(n) && (pole[(n+1)÷2] = -1)
    Sz = ComplexF64[]
    Sp = pole
    Sg = C^n
    p = length(Sp)
    z = length(Sz)
    # sftrans
    if length(W) == 2
        Fl, Fh = W
        if stop
            Sg = Sg * real(1 / prod(-Sp))
            b  = (C * (Fh - Fl) / 2) ./ Sp
            Sp = vcat(b .+ sqrt.(b .^ 2 .- Fh * Fl), b .- sqrt.(b .^ 2 .- Fh * Fl))
            ext = [sqrt(complex(-Fh * Fl)), -sqrt(complex(-Fh * Fl))]
            Sz = [ext[1+rem(k, 2)] for k in 1:2p]
        else
            Sg = Sg * (C / (Fh - Fl))^(z - p)
            b  = Sp .* ((Fh - Fl) / (2C))
            Sp = vcat(b .+ sqrt.(b .^ 2 .- Fh * Fl), b .- sqrt.(b .^ 2 .- Fh * Fl))
            Sz = zeros(ComplexF64, p)
        end
    else
        Fc = W[1]
        if stop
            Sg = Sg * real(1 / prod(-Sp))
            Sp = C * Fc ./ Sp
            Sz = zeros(ComplexF64, p)
        else
            Sg = Sg * (C / Fc)^(z - p)
            Sp = Fc .* Sp ./ C
            Sz = Fc .* Sz ./ C
        end
    end
    # bilinear
    p  = length(Sp)
    Zg = real(Sg * prod((2 .- Sz .* T) ./ T) / prod((2 .- Sp .* T) ./ T))
    Zp = (2 .+ Sp .* T) ./ (2 .- Sp .* T)
    Zz = isempty(Sz) ? fill(-1.0 + 0im, length(Zp)) : vcat((2 .+ Sz .* T) ./ (2 .- Sz .* T), fill(-1.0 + 0im, max(0, p - length(Sz))))
    num = real.(Zg .* _poly(Zz))
    den = real.(_poly(Zp))
    return num, den
end

# fir2(n, f, m, [], ramp_n, hamming) of fieldtrip/external/signal
function _fir2(n::Int, f::Vector{Float64}, m::Vector{Float64}, ramp_n::Int)
    window = _hamming(n + 1)
    grid_n = n + 1 < 1024 ? 512 : n + 1
    grid_n = 2^ceil(Int, log2(grid_n))
    if ramp_n > 0
        basef = copy(f)
        basem = copy(m)
        idx = findall(==(0), diff(f))
        f[idx] .-= ramp_n / grid_n / 2
        f[idx.+1] .+= ramp_n / grid_n / 2
        f = vcat(f, basef[idx])
        f = clamp.(f, 0, 1)
        f = sort(unique(vcat(f, basef[idx])))
        for k in 1:length(basef)-1
            if basef[k] == basef[k+1]
                basef[k] -= eps()
                basef[k+1] += eps()
            end
        end
        m = _interp1(basef, basem, f)
    end
    grid = _interp1(f, m, collect(0:grid_n) ./ grid_n)
    if iseven(n)
        b = real.(ifft(vcat(grid, grid[grid_n:-1:2])))
        mid = (n + 1) / 2
        b = vcat(b[end-floor(Int, mid)+1:end], b[1:ceil(Int, mid)])
    else
        b = ifft(vcat(grid, zeros(grid_n * 2), grid[grid_n:-1:2]))
        b = 2 .* real.(vcat(b[end-n+1:2:end], b[2:2:n+1]))
    end
    return b .* window
end

# b = fir1(n, Wn, ftype) with ftype "low", "high", "bandpass" or "stop", and the default
# Hamming window and scaling
function _fir1(n::Int, Wn::Vector{Float64}, ftype::String, variant::String, warnings::_Warnings)
    if variant == "compat"
        lowtype = ftype in ("low", "stop")
        bands = length(Wn) + 1
        f = zeros(2bands); f[2bands] = 1
        f[2:2:2bands-1] .= Wn
        f[3:2:2bands-1] .= Wn
        m = zeros(2bands)
        m[1:2:2bands] .= rem.((1:bands) .- (1 - lowtype), 2)
        m[2:2:2bands] .= m[1:2:2bands]
        if isodd(n) && m[end] == 1
            push!(warnings, ("", "n must be even for highpass and bandstop filters. Incrementing."))
            n += 1
        end
        b = _fir2(n, f, m, 2)
        w_o = m[1] == 1 ? 0.0 : (f[4] == 1 ? 1.0 : f[3] + (f[4] - f[3]) / 2)
        return b ./ abs(_polyval(b, exp(-im * pi * w_o)))
    end
    nbands = length(Wn) + 1
    freq = vcat(0.0, repeat(Wn, inner = 2), 1.0)
    firstband = ftype in ("low", "stop")
    mags = rem.(firstband .+ (0:nbands-1), 2)
    magnitude = Float64.(repeat(mags, inner = 2))
    if magnitude[end] != 0 && isodd(n)
        push!(warnings, ("signal:firchk:NeedZeroGain", "Odd order symmetric FIR filters must have a gain of zero at the Nyquist frequency. The order is being increased by 1."))
        n += 1
    end
    L = n + 1
    b = _firls_any(L - 1, freq, magnitude, "matlab") .* _hamming(L)
    if firstband
        return b ./ sum(b)
    else
        f0 = freq[4] == 1 ? 1.0 : (freq[3] + freq[4]) / 2
        return b ./ abs(sum(exp(-im * 2 * pi * (k - 1) * (f0 / 2)) * b[k] for k in 1:L))
    end
end

# firls(N, F, A) with unit weights: the toolbox, or the replacement in external/signal,
# which only makes even orders (an odd order is increased by one)
_firls_any(N::Int, F::Vector{Float64}, A::Vector{Float64}, variant::String) =
    variant == "matlab" ? _firls_toolbox(N, F, A) : _firls(N, F, A)

_sinc(x::Float64) = x == 0 ? 1.0 : sin(pi * x) / (pi * x)

# firls(N, freq, amp) of the toolbox for a symmetric filter (types I and II) with unit
# weights
function _firls_toolbox(N::Int, freq::AbstractVector{<:Real}, amp::AbstractVector{<:Real})
    freq = Float64.(freq); amp = Float64.(amp)
    iseven(length(freq)) || throw(ArgumentError("F must have even length"))
    length(freq) == length(amp) || throw(ArgumentError("F and A must have equal lengths"))
    N = N + 1
    F = freq ./ 2
    A = amp
    dF = diff(F)
    fullband = length(dF) > 1 && all(dF[i] == 0 for i in 2:2:length(dF))
    L = (N - 1) / 2
    Nodd = isodd(N)
    m = Nodd ? collect(0.0:L) : collect(0:floor(Int, L)) .+ 0.5
    k = Nodd ? m[2:end] : m
    # the matrix G is only needed if the bands are not adjacent (the weights are constant)
    if !fullband
        I1 = m .+ m'
        I2 = m .- m'
        G = zeros(length(m), length(m))
    end
    b = zeros(length(k))
    b0 = 0.0
    for s in 1:2:length(F)
        m_s = (A[s+1] - A[s]) / (F[s+1] - F[s])
        b1 = A[s] - m_s * F[s]
        if Nodd
            b0 += b1 * (F[s+1] - F[s]) + m_s / 2 * (F[s+1] * F[s+1] - F[s] * F[s])
        end
        b .+= m_s / (4 * pi * pi) .* (cos.(2 * pi .* k .* F[s+1]) .- cos.(2 * pi .* k .* F[s])) ./ (k .* k)
        b .+= F[s+1] * (m_s * F[s+1] + b1) .* _sinc.(2 .* k .* F[s+1]) .- F[s] * (m_s * F[s] + b1) .* _sinc.(2 .* k .* F[s])
        if !fullband
            G .+= 0.5 * F[s+1] .* (_sinc.(2 .* I1 .* F[s+1]) .+ _sinc.(2 .* I2 .* F[s+1])) .-
                  0.5 * F[s] .* (_sinc.(2 .* I1 .* F[s]) .+ _sinc.(2 .* I2 .* F[s]))
        end
    end
    Nodd && (b = vcat(b0, b))
    if !fullband
        a = G \ b
    else
        a = 4 .* b
        Nodd && (a[1] /= 2)
    end
    Li = floor(Int, L)
    return Nodd ? vcat(a[Li+1:-1:2] ./ 2, a[1], a[2:Li+1] ./ 2) : 0.5 .* vcat(reverse(a), a)
end

# fir_df(cutoff, Fs): the default and maximum transition band width of firws
function _fir_df(cutoff::Vector{Float64}, Fs::Float64)
    c = sort(cutoff)
    Fn = Fs / 2
    maxtbw = vcat(c .* 2, (Fn .- c) .* 2, diff(c))
    maxDf = minimum(maxtbw)
    df = min(max(c[1] * 0.25, 2), maxDf)
    return df, maxDf
end

const _WINTYPES = ["rectangular", "bartlett", "hann", "hamming", "blackman", "kaiser"]
const _WINDF    = [0.9, 2.9, 3.1, 3.3, 5.5]
const _WINDEV   = [0.089, 0.056, 0.0063, 0.0022, 0.0002]

function _wintype(wintype::String)
    k = findfirst(==(wintype), _WINTYPES)
    k === nothing && throw(ArgumentError("Unknown window type."))
    return k
end

# [m, dev] = firwsord(wintype, fs, df, dev)
function _firwsord(wintype::String, fs::Float64, df::Float64, dev::Float64)
    k = _wintype(wintype)
    df = df / fs
    if k == 6
        _given(dev) || throw(ArgumentError("Not enough input arguments."))
        devdb = -20 * log10(dev)
        m = 1 + (devdb - 8) / (2.285 * 2 * pi * df)
    else
        m = _WINDF[k] / df
        dev = _WINDEV[k]
    end
    return ceil(Int, m / 2) * 2, dev
end

# [df, dev] = invfirwsord(wintype, fs, m, dev)
function _invfirwsord(wintype::String, fs::Float64, m::Real, dev::Float64)
    k = _wintype(wintype)
    if k == 6
        _given(dev) || throw(ArgumentError("Not enough input arguments."))
        devdb = -20 * log10(dev)
        df = (devdb - 8) / (2.285 * 2 * pi * (m - 1))
    else
        df = _WINDF[k] / m
        dev = _WINDEV[k]
    end
    return df * fs, dev
end

function _kaiserbeta(dev::Float64)
    devdb = -20 * log10(dev)
    if devdb > 50
        return 0.1102 * (devdb - 8.7)
    elseif devdb >= 21
        return 0.5842 * (devdb - 21)^0.4 + 0.07886 * (devdb - 21)
    else
        return 0.0
    end
end

# windows(t, m, a) of preproc/private
function _windows(t::String, m::Int, a::Float64 = NaN)
    m < 1 && throw(ArgumentError("Invalid window length."))
    m == 1 && return [1.0]
    oddlength = isodd(m)
    x = oddlength ? collect(0:(m-1)÷2) ./ (m - 1) : collect(0:m÷2-1) ./ (m - 1)
    w = if t == "rectangular"
        ones(length(x))
    elseif t == "bartlett"
        2 .* x
    elseif t == "hann"
        0.5 .- (1 - 0.5) .* cos.(2 * pi .* x)
    elseif t == "hamming"
        0.54 .- (1 - 0.54) .* cos.(2 * pi .* x)
    elseif t == "blackman"
        0.42 .- 0.5 .* cos.(2 * pi .* x) .+ 0.08 .* cos.(4 * pi .* x) .- 0 .* cos.(6 * pi .* x)
    elseif t == "blackmanharris"
        0.35875 .- 0.48829 .* cos.(2 * pi .* x) .+ 0.14128 .* cos.(4 * pi .* x) .- 0.01168 .* cos.(6 * pi .* x)
    elseif t == "kaiser"
        a = _given(a) ? a : 0.5
        [_besseli0(a * sqrt(1 - (2v - 1)^2)) for v in x] ./ _besseli0(a)
    elseif t == "tukey"
        a = _given(a) ? a : 0.5
        if a <= 0
            ones(length(x))
        elseif a >= 1
            0.5 .- (1 - 0.5) .* cos.(2 * pi .* x)
        else
            mtaper = floor(Int, (m - 1) * a / 2) + 1
            xtaper = 2 .* collect(0:mtaper-1) ./ (a * (m - 1)) .- 1
            vcat(0.5 .* (1 .+ cos.(pi .* xtaper)), ones(length(x) - mtaper))
        end
    else
        throw(ArgumentError("Unkown window type"))
    end
    return oddlength ? vcat(w, w[end-1:-1:1]) : vcat(w, reverse(w))
end

# b = firws(m, f, t, w) of preproc/private: windowed sinc FIR filter
function _firws(m::Int, f::Vector{Float64}, t::String, w::Vector{Float64})
    (iseven(m) && m >= 2) || throw(ArgumentError("Filter order must be a real, even, positive integer."))
    f = f ./ 2
    any(v -> v <= 0 || v >= 0.5, f) && throw(ArgumentError("Frequencies must fall in range between 0 and 1."))
    b = _fkernel(m, f[1], w)
    if length(f) == 1 && lowercase(t) == "high"
        b = _fspecinv(b)
    end
    if length(f) == 2
        b = b .+ _fspecinv(_fkernel(m, f[2], w))
        if isempty(t) || lowercase(t) != "stop"
            b = _fspecinv(b)
        end
    end
    return b
end

function _fkernel(m::Int, f::Float64, w::Vector{Float64})
    k = -m/2:m/2
    b = [v == 0 ? 2 * pi * f : sin(2 * pi * f * v) / v for v in k]
    b = b .* w
    return b ./ sum(b)
end

function _fspecinv(b::Vector{Float64})
    b = -b
    mid = (length(b) - 1) ÷ 2 + 1
    b[mid] += 1
    return b
end

# minimum-phase version of a linear-phase filter by the real cepstrum
function _minphaserceps(b::Vector{Float64})
    n = length(b)
    nfft = 2^ceil(Int, log2(n * 1000))
    s = abs.(fft(vcat(b, zeros(nfft - n))))
    s[s.<1e-8] .= 1e-8
    c = real.(ifft(log.(s)))
    # [c(1) [c(2:nfft/2) 0] + conj(c(nfft:-1:nfft/2+1)) zeros(1, nfft/2-1)]
    c = vcat(c[1], vcat(c[2:nfft÷2], 0.0) .+ conj.(c[nfft:-1:nfft÷2+1]), zeros(nfft ÷ 2 - 1))
    return real.(ifft(exp.(fft(c))))[1:n]
end

# ---------------------------------------------------------------------------------
# applying the filter, along the rows (channels by samples)

# filter(b, a, x) along the rows with zero initial conditions
# filters with at most this many coefficients are applied to all channels together
const _MULTI_MAXCOEF = 32

function _filter_rows(b::Vector{Float64}, a::Vector{Float64}, x::Matrix{Float64})
    n = max(length(b), length(a))
    nchan, N = size(x)
    if n <= _MULTI_MAXCOEF
        # the channels are split over the threads
        y = similar(x)
        _parallel_ranges(nchan, 2 * n * nchan * N) do r
            xr = _rows(x, r)
            y[r, :] = _filter_multi(b, a, xr, zeros(size(xr, 1), n - 1))
        end
        return y
    end
    zi = zeros(n - 1)
    # the channels are filtered as contiguous columns of the transposed data
    xt = _transpose(x)
    yt = similar(xt)
    _parallel_ranges(nchan, n * nchan * N) do r
        for c in r
            yt[:, c] = _filter(b, a, view(xt, :, c), zi)
        end
    end
    return _transpose(yt)
end

function _filtfilt_rows(b, a, x::Matrix{Float64}, variant::String)
    if variant == "matlab"
        # the toolbox filtfilt validates its input (validateattributes) for all channels
        all(isfinite, x) || throw(ArgumentError("Expected input signal to be finite."))
        (all(isfinite, b) && all(isfinite, a)) || throw(ArgumentError("Expected filter coefficients to be finite."))
    end
    n = max(length(b), length(a))
    nchan, N = size(x)
    if n <= _MULTI_MAXCOEF
        # the channels are split over the threads
        y = similar(x)
        _parallel_ranges(nchan, 4 * n * nchan * N) do r
            y[r, :] = _filtfilt_multi(b, a, _rows(x, r), variant)
        end
        return y
    end
    # the channels are filtered as contiguous columns of the transposed data
    xt = _transpose(x)
    yt = similar(xt)
    _parallel_ranges(nchan, 2 * n * nchan * N) do r
        for c in r
            yt[:, c] = _filtfilt(b, a, view(xt, :, c), variant)
        end
    end
    return _transpose(yt)
end

# fftfilt(b, x) of the toolbox, along the rows of x
function _fftfilt_rows(b::Vector{Float64}, x::Matrix{Float64})
    nb = length(b)
    nx = size(x, 2)
    if nb >= nx || nb > 2^20
        nfft = 2^ceil(Int, log2(nb + nx - 1))
        L = nx
    else
        fftflops = [18, 59, 138, 303, 660, 1441, 3150, 6875, 14952, 32373, 69762, 149647, 319644,
                    680105, 1441974, 3047619, 6422736, 13500637, 28311786, 59244791, 59244791 * 2.09]
        ns = 2 .^ (1:21)
        valid = ns .> nb - 1
        nvalid = ns[valid]
        L1 = nvalid .- (nb - 1)
        cost = ceil.(nx ./ L1) .* fftflops[valid]
        ind = argmin(cost)
        nfft = nvalid[ind]
        L = L1[ind]
    end
    B = fft(vcat(b, zeros(nfft - nb)))
    y = zeros(ComplexF64, size(x))
    istart = 1
    while istart <= nx
        iend = min(istart + L - 1, nx)
        seg = x[:, istart:iend]
        X = fft(hcat(seg, zeros(size(x, 1), nfft - size(seg, 2))), 2)
        Y = ifft(X .* transpose(B), 2)
        yend = min(nx, istart + nfft - 1)
        y[:, istart:yend] .+= Y[:, 1:yend-istart+1]
        istart += L
    end
    return real.(y)
end

# fir_filterdcpadded(b, a, data', causal, usefftfilt)' of preproc/private
function _fir_filterdcpadded(b::Vector{Float64}, a::Vector{Float64}, x::Matrix{Float64}, causal::Bool,
                             usefftfilt::Bool, warnings::_Warnings)
    (length(a) == 1 && a[1] == 1) || throw(ArgumentError("Not a FIR filter. onepass-zerophase and onepass-minphase filtering is available for FIR filters only."))
    isodd(length(b)) || throw(ArgumentError("Filter order must be a real, even, positive integer."))
    gd = (length(b) - 1) ÷ 2
    if !causal
        b = copy(b)
        lo = b[1:gd]
        hi = b[end:-1:gd+2]
        issym = lo == hi
        isanti = lo == -hi && b[gd+1] == 0
        if !issym && all(abs.(lo .- hi) .<= eps() * 10)
            push!(warnings, ("", "Filter coefficients are nearly symmetric, making them explicitly symmetric"))
            avg = (lo .+ hi) ./ 2
            b[1:gd] = avg
            b[end:-1:gd+2] = avg
        end
        issym = b[1:gd] == b[end:-1:gd+2]
        lo = b[1:gd]; hi = b[end:-1:gd+2]
        if !isanti && all(abs.(lo .+ hi) .<= eps() * 10) && abs(b[gd+1]) <= eps() * 10
            push!(warnings, ("", "Filter coefficients are nearly antisymmetric, making them explicitly antisymmetric"))
            dif = (lo .- hi) ./ 2
            b[1:gd] = dif
            b[end:-1:gd+2] = -dif
        end
        isanti = b[1:gd] == -b[end:-1:gd+2] && b[gd+1] == 0
        (issym || isanti) || throw(ArgumentError("Filter is not anti-/symmetric. For onepass-zerophase filtering the filter must be anti-/symmetric."))
    end
    nchan = size(x, 1)
    if causal
        padded = hcat(repeat(x[:, 1], 1, 2gd), x)
    else
        padded = hcat(repeat(x[:, 1], 1, gd), x, repeat(x[:, end], 1, gd))
    end
    y = usefftfilt ? _fftfilt_rows(b, padded) : _filter_rows(b, [1.0], padded)
    return y[:, 2gd+1:end]
end

# filter_with_correction(B, A, dat, dir, usefftfilt) of preproc/private
function _filter_with_correction(B::Vector{Float64}, A::Vector{Float64}, dat::Matrix{Float64}, dir::String,
                                 usefftfilt::Bool, filtfiltvariant::String, warnings::_Warnings)
    poles = _roots(A)
    if any(abs.(poles) .>= 1)
        throw(ArgumentError("Calculated filter coefficients have poles on or outside the unit circle and will not be stable. Try a higher cutoff frequency or a different type/order of filter."))
    end
    dcgain = sum(B) / sum(A)
    if dir == "onepass"
        offset = dat[:, 1]
        return _filter_rows(B, A, dat .- offset) .+ dcgain .* offset
    elseif dir == "onepass-reverse"
        offset = dat[:, end]
        f = _filter_rows(B, A, reverse(dat, dims = 2) .- offset)
        return reverse(f, dims = 2) .+ dcgain .* offset
    elseif dir == "twopass"
        return _filtfilt_rows(B, A, dat, filtfiltvariant)
    elseif dir == "twopass-reverse"
        return reverse(_filtfilt_rows(B, A, reverse(dat, dims = 2), filtfiltvariant), dims = 2)
    elseif dir == "twopass-average"
        f1 = _filtfilt_rows(B, A, dat, filtfiltvariant)
        f2 = reverse(_filtfilt_rows(B, A, reverse(dat, dims = 2), filtfiltvariant), dims = 2)
        return (f1 .+ f2) ./ 2
    elseif dir == "onepass-zerophase"
        return _fir_filterdcpadded(B, A, dat, false, usefftfilt, warnings)
    elseif dir == "onepass-reverse-zerophase"
        return reverse(_fir_filterdcpadded(B, A, reverse(dat, dims = 2), false, usefftfilt, warnings), dims = 2)
    elseif dir == "onepass-minphase"
        return _fir_filterdcpadded(B, A, dat, true, usefftfilt, warnings)
    else
        throw(ArgumentError("unsupported filter direction \"$dir\""))
    end
end

# ---------------------------------------------------------------------------------
# the four filter functions

const _FILTERNAMES = Dict("low" => "lowpass", "high" => "highpass", "bandpass" => "bandpass", "stop" => "bandstop")

@doc """
    lowpassfilter(dat, Fs, Flp; order, type="but", dir, instabilityfix="no", df, wintype="hamming", dev,
                  plotfiltresp="no", usefftfilt=false, variants=nothing)
    highpassfilter(dat, Fs, Fhp; ...), bandpassfilter(dat, Fs, Fbp; ...), bandstopfilter(dat, Fs, Fbs; ...)

Filters the data (channels by samples). Ports of `ft_preproc_lowpassfilter` etc., with
the same options and defaults: the default `order` depends on the filter type, the
default `dir` is `"onepass-zerophase"` for `"firws"` and `"twopass"` otherwise, and the
default `dev` is 0.001 for the Kaiser window. `plotfiltresp` is not supported.
`variants` gives for butter, fir1, filtfilt and firls whether the Signal Processing
Toolbox (`"matlab"`, the default) or fieldtrip/external/signal (`"compat"`) is
reproduced, as a `Dict` with these keys (as the MATLAB gateway passes it). Returns
`Any[filt, B, A]`, or `Any[filt]` for the brickwall filter, which has no coefficients.
"""
function lowpassfilter end
function highpassfilter end
function bandpassfilter end
function bandstopfilter end

for (fname, kind) in ((:lowpassfilter, "low"), (:highpassfilter, "high"), (:bandpassfilter, "bandpass"), (:bandstopfilter, "stop"))
    @eval function $fname(dat::DataIn, Fs::Real, F::Union{Real,AbstractVecOrMat{<:Real}}; order=nothing, type="but",
                          dir=nothing, instabilityfix="no", df=nothing, wintype="hamming", dev=nothing,
                          plotfiltresp="no", usefftfilt=false, variants=nothing)
        dat = _mat(dat)
        _nanwarning(dat)
        _istrue(_default(plotfiltresp, false)) &&
            throw(ArgumentError("plotting the filter response is not implemented in Julia"))
        type    = String(_default(type, "but"))
        dir     = String(_default(dir, type == "firws" ? "onepass-zerophase" : "twopass"))
        wintype = String(_default(wintype, "hamming"))
        dev     = Float64(_scalar(_default(dev, wintype == "kaiser" ? 0.001 : NaN)))
        v = [_variant(variants, f) for f in ("butter", "fir1", "filtfilt", "firls")]
        warnings = _Warnings()
        filt, B, A = _filterdata($kind, dat, Float64(Fs), _vector(F), Float64(_scalar(_default(order, NaN))), type,
                                 dir, String(_default(instabilityfix, "no")), Float64(_scalar(_default(df, NaN))),
                                 wintype, dev, _istrue(_default(usefftfilt, false)), v, warnings)
        for (id, msg) in warnings
            _warn(id, msg)
        end
        # the filter coefficients are row vectors in MATLAB
        return B === nothing ? Any[filt] : Any[filt, reshape(B, 1, :), reshape(A, 1, :)]
    end
end

function _filterdata(kind::String, dat::AbstractMatrix, Fs::Float64, F::Vector{Float64}, N::Float64, type::String,
                     dir::String, instabilityfix::String, df::Float64, wintype::String, dev::Float64,
                     usefftfilt::Bool, variants::Vector{String}, warnings::_Warnings)
    vbutter, vfir1, vfiltfilt, vfirls = variants
    T = eltype(dat) <: AbstractFloat ? eltype(dat) : Float64
    x = Matrix{T}(dat)
    nsamples = size(x, 2)
    Fn = Fs / 2
    meandat = T.(_nanmean_rows(x))
    x = x .- meandat
    order = N
    B = nothing
    A = nothing

    if type == "but"
        _given(order) || (order = kind in ("low", "high") ? 6.0 : 4.0)
        Wn = length(F) == 1 || kind in ("low", "high") ? [maximum(F) / Fn] : [minimum(F) / Fn, maximum(F) / Fn]
        B, A = _butter(_int(order, "the filter order"), Wn, kind, vbutter)

    elseif type == "firws"
        nf = kind in ("low", "high") ? 1 : 2
        length(F) == nf || throw(ArgumentError(nf == 1 ? "One cutoff frequency required." : "Two cutoff frequencies required."))
        if _given(order) && _given(df)
            push!(warnings, ("firws:dfOverridesN", "Filter order AND transition width set - transition width setting will override filter order."))
        elseif !_given(order) && !_given(df)
            df = _fir_df(F, Fs)[1]
        end
        maxDf = _fir_df(F, Fs)[2]
        if _given(df)
            df > maxDf && throw(ArgumentError("Transition band too wide. Maximum transition width is $(round(maxDf, digits = 2)) Hz."))
            m, dev = _firwsord(wintype, Fs, df, dev)
            order = Float64(m)
        else
            df, dev = _invfirwsord(wintype, Fs, order, dev)
            if df > maxDf
                nopt = _firwsord(wintype, Fs, maxDf, dev)[1]
                push!(warnings, ("firws:filterOrderLow", "Filter order too low. For better results a minimum filter order of $nopt is recommended. Effective cutoff frequency might deviate from requested cutoff frequency."))
            end
        end
        m = _int(order, "the filter order")
        win = wintype == "kaiser" ? _windows("kaiser", m + 1, _kaiserbeta(dev)) : _windows(wintype, m + 1)
        ftype = kind == "low" ? "low" : kind == "high" ? "high" : kind == "bandpass" ? "band" : "stop"
        B = _firws(m, sort(F) ./ Fn, ftype, win)
        A = [1.0]
        if dir == "onepass-minphase"
            B = _minphaserceps(B)
        end
        if kind in ("bandpass", "stop")
            # the original reuses this variable for the reported order, which is then
            # also used by the instabilityfix
            order = Float64(startswith(dir, "twopass") ? 2 * (length(B) - 1) : length(B) - 1)
        end

    elseif type == "fir" || type == "firls"
        if type == "firls"
            push!(warnings, ("", "The filter type you requested is not recommended for neural signals, only proceed if you know what you are doing."))
        end
        makeeven = kind == "high" || (kind == "stop" && type == "fir")
        if !_given(order)
            order = 3 * trunc(Fs / F[1])
            makeeven && isodd(order) && (order += 1)
        end
        if order > floor((nsamples - 1) / 3)
            order = floor(nsamples / 3) - (makeeven ? 2 : 1)
            makeeven && isodd(order) && (order += 1)
        end
        n = _int(order, "the filter order")
        if type == "fir"
            Wn = kind in ("low", "high") ? [maximum(F) / Fn] : [minimum(F) / Fn, maximum(F) / Fn]
            B = _fir1(n, Wn, kind, vfir1, warnings)
        else
            f = _colon(0.0, 0.001, 1.0)
            iseven(length(f)) || (f = f[1:end-1])
            fr = Fs .* f ./ 2
            nearestidx(target) = argmin(abs.(fr .- target))
            if kind == "low"
                z = zeros(length(f))
                pos1 = nearestidx(0.0)
                pos2 = isfinite(F[1]) ? nearestidx(F[1]) : length(f)
                z[pos1:pos2] .= 1
            elseif kind == "high"
                z = zeros(length(f))
                z[nearestidx(F[1]):length(f)] .= 1
            else
                z = kind == "bandpass" ? zeros(length(f)) : ones(length(f))
                if isfinite(minimum(F))
                    pos1 = nearestidx(minimum(F))
                else
                    pos1 = nearestidx(maximum(F))
                end
                pos2 = isfinite(maximum(F)) ? nearestidx(maximum(F)) : length(f)
                z[pos1:pos2] .= kind == "bandpass" ? 1 : 0
            end
            B = _firls_any(n, f, z, vfirls)
        end
        A = [1.0]

    elseif type == "brickwall"
        n = nsamples
        ax = collect(0:n-1) .* (Fs / n)
        sel = ax .> Fs / 2
        ax[sel] = Fs .- ax[sel]
        if kind == "low"
            a = ones(n); a[ax.>=F[1]] .= 0
        elseif kind == "high"
            a = ones(n); a[ax.<=F[1]] .= 0
        elseif kind == "bandpass"
            a = zeros(n); a[(ax.>=F[1]).&(ax.<=F[2])] .= 1
        else
            a = ones(n); a[(ax.>=F[1]).&(ax.<=F[2])] .= 0
        end
        filt = real.(ifft(_fft_real(x, 2) .* T.(a)', 2))
        filt = T.(filt)
        if kind in ("low", "stop")
            filt = filt .+ meandat
        end
        return filt, nothing, nothing
    else
        throw(ArgumentError("unsupported filter type \"$type\""))
    end

    filt = try
        T.(_filter_with_correction(B, A, Matrix{Float64}(x), dir, usefftfilt, vfiltfilt, warnings))
    catch err
        err isa InterruptException && rethrow()
        if instabilityfix == "no"
            rethrow()
        elseif instabilityfix == "reduce"
            o = Int(order)
            push!(warnings, ("", "instability detected - reducing the $(o)th order filter to an $(o - 1)th order filter"))
            _refilter(kind, x, Fs, F, order - 1, type, dir, instabilityfix, df, wintype, dev, usefftfilt, variants, warnings)
        elseif instabilityfix == "split"
            o = Int(order)
            N1, N2 = ceil(o / 2), floor(o / 2)
            push!(warnings, ("", "instability detected - splitting the $(o)th order filter in a sequential $(Int(N1))th and a $(Int(N2))th order filter"))
            f1 = _refilter(kind, x, Fs, F, N1, type, dir, instabilityfix, df, wintype, dev, usefftfilt, variants, warnings)
            _refilter(kind, f1, Fs, F, N2, type, dir, instabilityfix, df, wintype, dev, usefftfilt, variants, warnings)
        else
            throw(ArgumentError("incorrect specification of instabilityfix"))
        end
    end

    # the lowpass and bandstop filters retain the mean
    if kind in ("low", "stop")
        filt = filt .+ meandat
    end
    return filt, B, A
end

# The recursive call of the original for the instabilityfix: the bandpass filter passes
# all options, the others only the first seven, so that the remaining ones are reset to
# their defaults.
function _refilter(kind, x, Fs, F, N, type, dir, instabilityfix, df, wintype, dev, usefftfilt, variants, warnings)
    if kind != "bandpass"
        df, wintype, usefftfilt = NaN, "hamming", false
        dev = NaN
    end
    return _filterdata(kind, x, Fs, F, Float64(N), type, dir, instabilityfix, df, wintype, dev, usefftfilt,
                       variants, warnings)[1]
end
