# Ports of MATLAB and Signal Processing Toolbox functions that are used by the wave 2
# functions (hilbert, denoise, dftfilter, resample). They follow the MATLAB code
# (or the drop-in replacements in fieldtrip/external/signal), including the order of
# the operations where that matters for the numerical result.
#
# Where the toolbox function and its replacement in external/signal differ, the
# argument `variant` selects "matlab" (the toolbox) or "compat" (external/signal).

# MATLAB round: halfway values are rounded away from zero (Julia rounds them to even).
_round(x::Real) = round(x, RoundNearestTiesAway)

_checkvariant(variant) = variant in ("matlab", "compat") ||
    throw(ArgumentError("variant should be \"matlab\" or \"compat\", not \"$variant\""))

# The variant for the function name, from the option variants: nothing (the toolbox), a
# string (the same for all functions), or a Dict or named tuple with one per function, as
# the MATLAB gateway passes it (a structure).
_variant(::Nothing, ::AbstractString) = "matlab"
_variant(v::AbstractString, ::AbstractString) = String(v)
_variant(v::AbstractDict, name::AbstractString) = String(get(v, name, "matlab"))
_variant(v::NamedTuple, name::AbstractString) = String(get(v, Symbol(name), "matlab"))

# nanmean(x, 2) of fieldtrip/src: the mean over the non-NaN values of each row, as a
# column vector; NaN for a row without any non-NaN value.
function _nanmean_rows(x::AbstractMatrix)
    T = float(eltype(x))
    m = zeros(T, size(x, 1))
    for c in axes(x, 1)
        s = zero(T)
        n = 0
        for v in view(x, c, :)
            isnan(v) && continue
            s += v
            n += 1
        end
        m[c] = s / n
    end
    return m
end

# nearest(array, val) of fieldtrip/utilities, without the optional flags: the index of
# the element closest to val; for a tie the smaller element of a sorted array.
function _nearest(array::AbstractVector{<:Real}, val::Real)
    isnan(val) && throw(ArgumentError("the selected value should not be NaN"))
    if val > maximum(array)
        return length(array) + 1 - argmax(reverse(array))   # the last maximum
    elseif val < minimum(array)
        return argmin(array)                                 # the first minimum
    end
    idx = issorted(array) ? collect(eachindex(array)) : sortperm(array)
    a   = array[idx]
    i2  = findlast(<=(val), a)
    i3  = findfirst(>=(val), a)
    return abs(a[i2] - val) <= abs(a[i3] - val) ? idx[i2] : idx[i3]
end

# [N, D] = rat(x), or rat(x, tol): rational approximation by a continued fraction.
function _rat(x::Real, tol::Real = 1e-6 * abs(x))
    X = Float64(x)
    isfinite(X) || throw(ArgumentError("rat requires a finite value"))
    y  = X
    C  = [1.0 0.0; 0.0 1.0]          # [n(k) n(k-1); d(k) d(k-1)]
    while true
        d = _round(y)
        y = y - d
        C = hcat(C * [d, 1.0], C[:, 1])
        (y == 0 || abs(C[1, 1] / C[2, 1] - X) <= max(tol, eps(X))) && break
        y = 1 / y
    end
    N, D = C[1, 1] * sign(C[2, 1]), abs(C[2, 1])
    return Int(N), Int(D)
end

# The modified Bessel function of the first kind and order 0, by its power series,
# which converges quickly for the arguments used here (the Kaiser window).
function _besseli0(x::Float64)
    s, t, k = 1.0, 1.0, 0
    while true
        k += 1
        t *= (x / (2k))^2
        s += t
        t < eps(s) && break
    end
    return s
end

# kaiser(L, beta) as a column vector
function _kaiser(L::Int, beta::Float64, variant::AbstractString)
    L == 1 && return [1.0]
    if variant == "compat"
        m = L - 1
        k = 0:m
        return [_besseli0(2 * beta / m * sqrt(v * (m - v))) for v in k] ./ _besseli0(beta)
    else
        bes  = abs(_besseli0(beta))
        odd  = isodd(L)
        xind = (L - 1)^2
        n    = (L + 1) ÷ 2
        xi   = 4 .* ((0:n-1) .+ 0.5 * (1 - odd)) .^ 2
        w    = [_besseli0(beta * sqrt(1 - v / xind)) / bes for v in xi]
        return abs.(vcat(w[n:-1:(odd ? 2 : 1)], w))
    end
end

# firls(N, F, A) for a linear-phase (type I) filter, with weights 1, as in
# external/signal/firls.m. F are the band edges as a fraction of the Nyquist frequency.
function _firls(N::Int, frequencies::AbstractVector{<:Real}, pass::AbstractVector{<:Real})
    weight = ones(length(pass) ÷ 2)
    N  = 2 * ceil(Int, N / 2)
    M  = N ÷ 2
    w  = vec(kron(weight, [-1.0, 1.0]))
    omega = collect(Float64, frequencies) .* pi
    i1 = 1:2:length(omega)
    i2 = 2:2:length(omega)
    cos_ints = vcat(omega', sin.((1:N) * omega'))
    q  = [1.0; 1 ./ (1:N)] .* (cos_ints * w)
    # as in the toolbox: no matrix Q for adjacent bands that span 0 to 1 (the weights
    # are constant here), Q is then q[1] times the identity, plus q[1] for Q[1,1]
    F = omega ./ pi
    fullband = length(F) > 2 && F[1] == 0 && F[end] == 1 && all(F[3:2:end-1] .== F[2:2:end-2])
    cos_ints2 = vcat((omega[i1] .^ 2 .- omega[i2] .^ 2)',
                     cos.((1:M) * omega[i2]') .- cos.((1:M) * omega[i1]')) ./
                ([2; 1:M] * (omega[i2] .- omega[i1])')
    d  = vcat((-weight .* pass[i1])', (weight .* pass[i2])')
    b  = [1.0; 1 ./ (1:M)] .* ((kron(cos_ints2, [1.0 1.0]) .+ cos_ints[1:M+1, :]) * vec(d))
    if fullband
        a = b ./ (q[1] .* [2.0; ones(M)])
    else
        Q = _toeplitz(q[1:M+1]) + _hankel(q[1:M+1], q[M+1:end])
        a = Q \ b
    end
    return vcat(a[end:-1:2], 2 * a[1], a[2:end])
end

_toeplitz(c::AbstractVector) = [c[abs(i - j) + 1] for i in eachindex(c), j in eachindex(c)]
function _hankel(c::AbstractVector, r::AbstractVector)
    n, m = length(c), length(r)
    v = vcat(c, r[2:end])
    return [v[i + j - 1] for i in 1:n, j in 1:m]
end

# y = filter(b, a, x, zi): direct form II transposed, as the MATLAB function filter.
function _filter(b::AbstractVector{Float64}, a::AbstractVector{Float64},
                 x::AbstractVector{Float64}, zi::AbstractVector{Float64})
    n  = max(length(b), length(a))
    bb = zeros(n); bb[1:length(b)] .= b
    aa = zeros(n); aa[1:length(a)] .= a
    if aa[1] != 1
        bb ./= aa[1]
        aa ./= aa[1]
    end
    z = zeros(n)
    z[1:n-1] .= zi
    y = zeros(length(x))
    # as MATLAB, a scalar a is an FIR filter without feedback, so that NaN or Inf in
    # the input only affect length(b) output samples (0*NaN in the feedback would
    # propagate them to the end); an a padded with zeros still has the feedback
    fir = length(a) == 1
    # each z[k] reads z[k+1] before that is updated, so the updates can be vectorised
    # (@simd) without changing the operations for each element, i.e. the result
    @inbounds for i in eachindex(x)
        xi = x[i]
        yi = bb[1] * xi + z[1]
        if fir
            @simd for k in 1:n-1
                z[k] = bb[k+1] * xi + z[k+1]
            end
        else
            @simd for k in 1:n-1
                z[k] = bb[k+1] * xi + z[k+1] - aa[k+1] * yi
            end
        end
        y[i] = yi
    end
    return y
end

# filtfilt(b, a, x) for a vector x: zero-phase filtering with reflected edges and the
# initial conditions for a step response. The toolbox and external/signal compute the
# initial conditions in a different way.
function _filtfilt(b::Vector{Float64}, a::Vector{Float64}, x::AbstractVector{Float64}, variant::AbstractString)
    bb, aa, zi, nedge = _filtfilt_setup(b, a, length(x), variant)
    v = vcat(2 * x[1] .- x[nedge+1:-1:2], x, 2 * x[end] .- x[end-1:-1:end-nedge])
    v = _filter(bb, aa, v, zi .* v[1])
    v = reverse(v)
    v = _filter(bb, aa, v, zi .* v[1])
    return v[end-nedge:-1:nedge+1]
end

# the coefficients, initial conditions and the number of samples at each edge for
# filtfilt of data with lx samples
function _filtfilt_setup(b::Vector{Float64}, a::Vector{Float64}, lx::Int, variant::AbstractString)
    n  = max(length(b), length(a))
    bb = zeros(n); bb[1:length(b)] .= b
    aa = zeros(n); aa[1:length(a)] .= a
    if variant == "compat"
        nedge = min(3 * (n - 1), lx - 1)
        kdc = sum(bb) / sum(aa)
        si  = isfinite(kdc) ? reverse(cumsum(reverse(bb .- kdc .* aa))) : zeros(n)
        zi  = si[2:end]
    else
        nedge = max(1, 3 * (n - 1))
        lx <= nedge && throw(ArgumentError("the data length must be larger than $nedge for filtfilt"))
        B = bb ./ aa[1]
        A = aa ./ aa[1]
        if n > 1
            av  = A[2:n]
            rhs = B[2:n] .- B[1] .* A[2:n]
            S   = hcat(-av, vcat(Matrix{Float64}(I, n - 2, n - 2), zeros(1, n - 2)))
            zi  = (Matrix{Float64}(I, n - 1, n - 1) - S) \ rhs
        else
            zi = Float64[]
        end
        bb, aa = B, A
    end
    return bb, aa, zi, nedge
end

# filter(b, a, x, zi) along the rows of x (channels by samples), with the initial
# conditions zi (channels by max(length(b),length(a))-1), for all channels together:
# for each sample the state of all channels is updated in a loop over the channels,
# which can be vectorised. For each channel the operations are those of _filter, so
# the result is the same. This is faster for filters with few coefficients (IIR),
# where _filter is limited by the dependence of each sample on the previous one.
function _filter_multi(b::AbstractVector{Float64}, a::AbstractVector{Float64},
                       x::AbstractMatrix{Float64}, zi::AbstractMatrix{Float64})
    n  = max(length(b), length(a))
    bb = zeros(n); bb[1:length(b)] .= b
    aa = zeros(n); aa[1:length(a)] .= a
    if aa[1] != 1
        bb ./= aa[1]
        aa ./= aa[1]
    end
    nchan, N = size(x)
    z = zeros(nchan, n)
    z[:, 1:n-1] .= zi
    y  = similar(x, Float64)
    yi = zeros(nchan)
    fir = length(a) == 1
    b1  = bb[1]
    @inbounds for i in 1:N
        @simd for c in 1:nchan
            yi[c] = b1 * x[c, i] + z[c, 1]
        end
        for k in 1:n-1
            bk = bb[k+1]
            ak = aa[k+1]
            if fir
                @simd for c in 1:nchan
                    z[c, k] = bk * x[c, i] + z[c, k+1]
                end
            else
                @simd for c in 1:nchan
                    z[c, k] = bk * x[c, i] + z[c, k+1] - ak * yi[c]
                end
            end
        end
        @simd for c in 1:nchan
            y[c, i] = yi[c]
        end
    end
    return y
end

# filtfilt along the rows of x for all channels together, see _filter_multi
function _filtfilt_multi(b::Vector{Float64}, a::Vector{Float64}, x::AbstractMatrix{Float64}, variant::AbstractString)
    bb, aa, zi, nedge = _filtfilt_setup(b, a, size(x, 2), variant)
    v = hcat(2 .* x[:, 1] .- x[:, nedge+1:-1:2], x, 2 .* x[:, end] .- x[:, end-1:-1:end-nedge])
    v = _filter_multi(bb, aa, v, v[:, 1] .* transpose(zi))
    v = v[:, end:-1:1]
    v = _filter_multi(bb, aa, v, v[:, 1] .* transpose(zi))
    return v[:, end-nedge:-1:nedge+1]
end

# y = decimate(x, r) with the default Chebyshev type I filter of order 8
function _decimate(x::AbstractVector{Float64}, r::Int, variant::AbstractString)
    r == 1 && return collect(x)
    rip   = 0.05
    nfilt = 8
    b, a  = _cheby1(nfilt, rip, 0.8 / r)
    while all(==(0), b) || abs(_filtmag_db(b, a, 0.8 / r) + rip) > 1e-6
        nfilt -= 1
        nfilt == 0 && throw(ArgumentError("the resampling rate is too large for decimate"))
        b, a = _cheby1(nfilt, rip, 0.8 / r)
    end
    nd   = length(x)
    nout = ceil(Int, nd / r)
    odata = _filtfilt(b, a, x, variant)
    nbeg = r - (r * nout - nd)
    return odata[nbeg:r:nd]
end

function _cheby1(n::Int, rip::Float64, Wn::Float64)
    p = convert(PolynomialRatio, digitalfilter(Lowpass(Wn), Chebyshev1(n, rip)))
    return Float64.(coefb(p)), Float64.(coefa(p))
end

function _filtmag_db(b, a, f)
    top = sum(exp(-im * (k - 1) * pi * f) * b[k] for k in eachindex(b))
    bot = sum(exp(-im * (k - 1) * pi * f) * a[k] for k in eachindex(a))
    return 20 * log10(abs(top / bot))
end

# The analytic signal (MATLAB hilbert) along the rows of x; a matrix with a single
# column is a vector, which MATLAB transforms along its length (i.e. over the rows).
function _analytic(x::AbstractMatrix{<:AbstractFloat})
    dim = size(x, 2) == 1 ? 1 : 2
    n = size(x, dim)
    n == 0 && return complex(float.(x))
    if dim == 2 && all(isfinite, x)
        return _analytic_rows(x)
    end
    X = _fft_real(x, dim)
    h = zeros(eltype(real(X)), n)
    if iseven(n)
        h[[1, n ÷ 2 + 1]] .= 1
        h[2:n÷2] .= 2
    else
        h[1] = 1
        h[2:(n+1)÷2] .= 2
    end
    return dim == 2 ? ifft(X .* h', 2) : ifft(X .* h, 1)
end

# The analytic signal along the rows of finite data, as _analytic, but faster: the
# transforms are along the columns of the transposed data (contiguous in memory), and
# the one-sided spectrum is constructed directly (the factors 1 and 2 are exact, the
# second half is zero, which is X .* 0 for finite X up to the sign of the zeros).
function _analytic_rows(x::AbstractMatrix{T}) where {T<:AbstractFloat}
    n  = size(x, 2)
    xt = _transpose(x)                      # samples by channels
    R  = rfft(xt, 1)                        # n÷2+1 by channels
    Z  = zeros(Complex{T}, n, size(x, 1))
    half = iseven(n) ? n ÷ 2 : (n + 1) ÷ 2  # the last index with the factor 2
    @inbounds for c in axes(Z, 2)
        Z[1, c] = R[1, c]
        for k in 2:half
            Z[k, c] = 2 * R[k, c]
        end
        if iseven(n)
            Z[n ÷ 2 + 1, c] = R[n ÷ 2 + 1, c]
        end
    end
    ifft!(Z, 1)
    return _transpose(Z)
end

# unwrap(p, [], 2) for a real matrix: the phase along the rows, where the non-finite
# values are skipped.
function _unwrap_rows(p::AbstractMatrix{<:AbstractFloat}, cutoff = pi)
    q = copy(p)
    for c in axes(p, 1)
        idx = findall(isfinite, view(p, c, :))
        length(idx) < 2 && continue
        v  = p[c, idx]
        dp = diff(v)
        corr = dp ./ (2 * pi)
        corr = [abs(rem(d, 1)) <= 0.5 ? trunc(d) : _round(d) for d in corr]
        corr[abs.(dp) .< cutoff] .= 0
        v[2:end] .-= (2 * pi) .* cumsum(corr)
        q[c, idx] = v
    end
    return q
end

# MATLAB ifft along the rows returns a real result if all rows are conjugate symmetric
function _ifft_rows(X::AbstractMatrix{<:Complex})
    m = size(X, 2)
    y = ifft(X, 2)
    symmetric = all(X[:, k] == conj(X[:, mod(m - k + 1, m) + 1]) for k in 1:m)
    return symmetric ? real(y) : y
end

# fft(x, [], dim) of real data, with the second half of the spectrum the exact complex
# conjugate of the first half, as in MATLAB (which uses a real-to-complex transform)
function _fft_real(x::AbstractMatrix{<:AbstractFloat}, dim::Int)
    n = size(x, dim)
    n == 0 && return complex(float.(x))
    R = rfft(x, dim)
    m = n ÷ 2 + 1
    if dim == 2
        return hcat(R, conj.(R[:, n-m+1:-1:2]))
    else
        return vcat(R, conj.(R[n-m+1:-1:2, :]))
    end
end
