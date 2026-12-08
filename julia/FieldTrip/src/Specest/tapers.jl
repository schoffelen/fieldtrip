# Tapers and windows, as in the Signal Processing Toolbox (which the reference uses) and
# the private functions of specest

# MATLAB's colon operator a:d:b, which computes the elements from both ends (the second
# half as b' - k*d, where b' is b itself if a + n*d is within the tolerance of b, and
# a + n*d otherwise) and allows a small tolerance on the number of intervals; Julia's
# ranges round differently in the last bit
function _colon(a::Float64, d::Float64, b::Float64)
    (d == 0 || (d > 0 && a > b) || (d < 0 && a < b)) && return Float64[]
    tol = 2 * eps(max(abs(a), abs(b)))
    n   = floor(Int, (b - a + sign(d) * tol) / d)
    bb  = a + n * d
    abs(bb - b) <= tol && (bb = b)
    v   = Vector{Float64}(undef, n + 1)
    h   = n ÷ 2
    for k in 0:h
        v[k+1] = a + k * d
    end
    for k in 0:(n - h - 1)
        v[n+1-k] = bb - k * d
    end
    return v
end

# linspace(a, b, n) of MATLAB
function _linspace(a::Float64, b::Float64, n::Int)
    n < 1 && return Float64[]
    n == 1 && return [b]
    n1 = n - 1
    v = [a + k * ((b - a) / n1) for k in 0:n1]
    v[end] = b
    return v
end

"""
    _dpss(N, NW)

The discrete prolate spheroidal sequences of the Signal Processing Toolbox,
`[E, V] = dpss(N, NW)`, with the default number of sequences `max(min(round(2NW), N), 1)`:
the tapers in the columns of `E` (N by k) and their concentration eigenvalues `V`. As in
the toolbox, the eigenvalues of the tridiagonal matrix are computed by bisection, the
tapers by inverse iteration, with the sign convention that the even tapers (1, 3, ...)
have a positive mean and the odd ones a positive second sample, and the concentrations
from the autocorrelation of the tapers.
"""
function _dpss(N::Real, NW::Real)
    (isfinite(N) && N >= 1) || throw(ArgumentError("N must be a positive integer"))
    (isfinite(NW) && NW >= 0) || throw(ArgumentError("Time-bandwidth product NW must be a positive number."))
    NW < N / 2 || throw(ArgumentError("Time-bandwidth product NW must be less than N/2."))
    return _cached(() -> _dpss_compute(N, NW), (:dpss, Int(N), Float64(NW)))
end

function _dpss_compute(N::Real, NW::Real)
    (isfinite(NW) && NW >= 0) || throw(ArgumentError("Time-bandwidth product NW must be a positive number."))
    NW < N / 2 || throw(ArgumentError("Time-bandwidth product NW must be less than N/2."))
    N  = Int(N)
    NW = Float64(NW)
    k  = max(min(Int(_round(2NW)), N), 1)
    W  = NW / N
    d  = ((N - 1 .- 2 .* (0:N-1)) .^ 2) .* 0.25 .* cos(2pi * W)
    ee = Float64.((1:N-1) .* (N-1:-1:1)) ./ 2
    v  = reverse(eigvals(SymTridiagonal(d, ee), N-k+1:N))
    E  = zeros(N, k)
    t  = (0:N-1) ./ (N - 1) .* pi
    for j in 1:k
        T = Tridiagonal(ee, d .- v[j], ee)
        e = sin.(j .* t)
        e = T \ e
        e = T \ (e ./ norm(e))
        e = T \ (e ./ norm(e))
        E[:, j] = e ./ norm(e)
    end
    for i in 1:k
        if isodd(i)
            sum(view(E, :, i)) / N < 0 && (E[:, i] .*= -1)
        else
            N >= 2 && E[2, i] < 0 && (E[:, i] .*= -1)
        end
    end
    # the concentrations, from the first N samples of the convolution of each taper with
    # its time-reversed version (fftfilt in the toolbox)
    s = vcat(2W, [4W * _sinc(2W * n) for n in 1:N-1])
    sr = reverse(s)
    V = zeros(k)
    nfft = nextpow(2, 2N - 1)
    for j in 1:k
        a = zeros(nfft); a[1:N] = reverse(E[:, j])
        b = zeros(nfft); b[1:N] = E[:, j]
        q = irfft(rfft(a) .* rfft(b), nfft)[1:N]
        V[j] = clamp(dot(q, sr), 0.0, 1.0)
    end
    return E, V
end

_sinc(x::Float64) = x == 0 ? 1.0 : sin(pi * x) / (pi * x)

# sine_taper and sine_taper_scaled in specest/private: n by k
function _sine_taper(n::Int, k::Real; scaled::Bool = false)
    name = scaled ? "sine_taper_scaled" : "sine_taper"
    k = Int(_round(k * 2))
    (k <= 0 || k > n) && throw(ArgumentError("$name: k is $k, must be in (1:n)/2"))
    x = (1:k) .* (pi / (n + 1))
    d = sqrt(2 / (n + 1)) .* sin.((1:n) * x')
    if scaled
        for i in 1:k
            d[:, i] .*= sqrt(1 - ((i - 1) / (k - 1))^2)
        end
    end
    return d
end

# alpha_taper in specest/private, as a column vector
function _alpha_taper(n::Int, f::Float64)
    t = ((-n+1):0) .* f
    return -(5 / 4) .* t .* exp.(1 .+ (5 / 4) .* t)
end

# hanning(n) of the toolbox (symmetric, without the zeros at the ends)
function _hanning(n::Int)
    n == 0 && return Float64[]
    n == 1 && return [1.0]
    m = iseven(n) ? n ÷ 2 : (n + 1) ÷ 2
    w = 0.5 .* (1 .- cos.(2pi .* (1:m) ./ (n + 1)))
    return iseven(n) ? vcat(w, reverse(w)) : vcat(w, w[end-1:-1:1])
end

# the generalized cosine windows of the toolbox (gencoswin), symmetric
function _gencoswin(name::String, n::Int)
    n == 0 && return Float64[]
    n == 1 && return [1.0]
    m = iseven(n) ? n ÷ 2 : (n + 1) ÷ 2
    x = collect(0:m-1) ./ (n - 1)
    if name == "hann"
        w = 0.5 .- 0.5 .* cos.(2pi .* x)
    elseif name == "hamming"
        w = 0.54 .- 0.46 .* cos.(2pi .* x)
    else # blackman
        w = 0.42 .- 0.5 .* cos.(2pi .* x) .+ 0.08 .* cos.(4pi .* x)
        w[1] = 0
    end
    return iseven(n) ? vcat(w, reverse(w)) : vcat(w, w[end-1:-1:1])
end

"""
    _window(name, n, opt=nothing)

`window(name, n)` or `window(name, n, opt)` of the toolbox, for the windows `hann`,
`hamming`, `blackman`, `blackmanharris`, `tukeywin` (opt: the ratio, default 0.5) and
`kaiser` (opt: beta, default 0.5); other windows give an error. Returns a vector.
"""
function _window(name::AbstractString, n::Int, opt = nothing)
    if name in ("hann", "hamming", "blackman")
        return _gencoswin(String(name), n)
    elseif name == "blackmanharris"
        n == 0 && return Float64[]
        n == 1 && return [1.0]
        x = 2pi .* (0:n-1) ./ (n - 1)
        return 0.35875 .- 0.48829 .* cos.(x) .+ 0.14128 .* cos.(2 .* x) .- 0.01168 .* cos.(3 .* x)
    elseif name == "tukeywin"
        n == 0 && return Float64[]
        n == 1 && return [1.0]
        r = opt === nothing ? 0.5 : Float64(_scalar(opt))
        r <= 0 && return ones(n)
        r >= 1 && return _gencoswin("hann", n)
        t   = _linspace(0.0, 1.0, n)
        per = r / 2
        tl  = floor(Int, per * (n - 1)) + 1
        th  = n - tl + 1
        return vcat((1 .+ cos.(pi / per .* (t[1:tl] .- per))) ./ 2, ones(th - tl - 1),
                    (1 .+ cos.(pi / per .* (t[th:end] .- 1 .+ per))) ./ 2)
    elseif name == "kaiser"
        n == 0 && return Float64[]
        beta = opt === nothing ? 0.5 : Float64(_scalar(opt))
        return Preproc._kaiser(n, beta, "matlab")
    else
        throw(ArgumentError("the taper '$name' is not supported by the Julia implementation"))
    end
end

# the Frobenius norm of a taper
_fro(x::AbstractArray) = sqrt(sum(abs2, x))
