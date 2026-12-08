# adaptspec_dpss and qiinv of specest/private: the weighting of the multitaper spectra

# MATLAB's max over an array ignores NaN (NaN only if all elements are NaN)
function _nanmax(x)
    m = NaN
    for v in x
        isnan(v) && continue
        m = isnan(m) ? v : max(m, v)
    end
    return m
end

# MATLAB's min(x, 1) ignores NaN
_min1(x::Float64) = isnan(x) ? 1.0 : min(x, 1.0)

# sum over the third dimension, in order
function _sum3(x::AbstractArray{T,3}) where {T}
    s = x[:, :, 1]
    for k in 2:size(x, 3)
        s .+= view(x, :, :, k)
    end
    return s
end

_wt2dof(wt) = 2 .* (_sum3(wt) .^ 2) ./ _sum3(wt .^ 2)

"""
    _adaptspec_dpss(yk, lambda, adaptflag, tap=nothing, nw=nothing)

Port of `adaptspec_dpss`: `yk` are the Fourier coefficients (channels by frequencies by
tapers), `lambda` the concentrations of the tapers, and `adaptflag` 0 (mean), 1
(eigenvalue weights), 2 (adaptive weights) or 3 (adaptive weights and the quadratic
inverse spectrum, which needs the tapers `tap` (tapers by samples) and `nw`). Returns
`(spec, se, wt)`, plus `(qispec, slope, quad)` for adaptflag 3, with the dimensions of
the MATLAB function: `spec` channels by frequencies, `se` 1 or channels by frequencies,
`wt` channels by frequencies by tapers, the others channels by frequencies.
"""
function _adaptspec_dpss(yk::Array{ComplexF64,3}, lambda::AbstractVector{Float64}, adaptflag::Int,
                         tap = nothing, nw = nothing)
    yk = permutedims(yk, (2, 1, 3))
    nfft, nchan, ntap = size(yk)
    sk = abs.(yk) .^ 2
    lam = reshape(collect(lambda), 1, 1, :)
    local spec, se, wt
    extra = ()
    if adaptflag == 0
        wt   = ones(nfft, nchan, ntap)
        spec = _sum3(sk) ./ ntap
        se   = 2 * ntap .* ones(nfft, 1)
    elseif adaptflag == 1
        length(lambda) == ntap || throw(DimensionMismatch("Arrays have incompatible sizes for this operation."))
        wt   = repeat(lam, nfft, nchan, 1)
        spec = _sum3(sk .* (wt .^ 2)) ./ _sum3(wt .^ 2)
        se   = _wt2dof(wt)
    else
        spec, se, wt = _adaptive(sk, lambda, nfft, nchan, ntap)
        if adaptflag == 3
            qispec, slope, quad = _qiinv(yk, wt, permutedims(tap), lambda, nw)
            extra = (permutedims(qispec), permutedims(slope), permutedims(quad))
        end
    end
    wt   = permutedims(wt, (2, 1, 3))
    spec = permutedims(spec)
    se   = permutedims(se)
    return (spec, se, wt, extra...)
end

function _adaptive(sk, lambda, nfft, nchan, ntap; mult = nothing)
    length(lambda) == ntap || throw(DimensionMismatch("Arrays have incompatible sizes for this operation."))
    ntap >= 2 || throw(BoundsError("Index exceeds the number of array elements: adaptive weighting needs at least 2 tapers"))
    lam   = reshape(collect(lambda), 1, 1, :)
    df    = 1 / (nfft - 1)
    # the sum over all frequency bins; with mult the bins are those of the half spectrum,
    # each counted as often as it occurs in the full spectrum
    varsk = mult === nothing ? sum(sk, dims = 1) .* df :
            sum(sk .* mult, dims = 1) .* df          # 1 x nchan x ntap
    dvar  = _sum3(varsk) ./ ntap                    # 1 x nchan
    bk    = dvar .* (1 .- lam)                      # 1 x nchan x ntap
    sbar  = (sk[:, :, 1] .+ sk[:, :, 2]) ./ 2
    spec  = sbar
    rerr  = 1e-9
    mloop = 1000
    sqlam = sqrt.(lam)
    nb    = size(sk, 1)
    wt    = similar(sk)
    num   = similar(sbar)
    den   = similar(sbar)
    for i in 1:mloop
        slast = sbar
        # wt = min((sbar .* sqrt(lam)) ./ (sbar .* lam .+ bk), 1), and the weighted sums
        # over the tapers, in a loop with the same operations in the same order as the
        # broadcasts in MATLAB, without the temporary arrays
        fill!(num, 0.0)
        fill!(den, 0.0)
        @inbounds for k in 1:ntap, c in 1:nchan
            sl = sqlam[k]; l = lam[k]; bkc = bk[1, c, k]
            for b in 1:nb
                v = _min1((slast[b, c] * sl) / (slast[b, c] * l + bkc))
                wt[b, c, k] = v
                v2 = v^2
                den[b, c] += v2
                num[b, c] += v2 * sk[b, c, k]
            end
        end
        sbar = num ./ den
        oerr = _nanmax(abs.((sbar .- slast) ./ (sbar .+ slast)))
        if i == mloop
            spec = sbar
            _warn("", "adaptspec did not converge, rerr=$oerr (target $rerr)")
            break
        end
        if oerr <= rerr
            spec = sbar
            break
        end
    end
    return spec, _wt2dof(wt), wt
end

# adaptspec_dpss for the Fourier coefficients of selected frequency bins, in the layout
# bins by channels by tapers (the MATLAB function takes channels by bins by tapers, and
# all bins): returns spec (bins by channels), se (bins by 1 for adaptflag 0, otherwise
# bins by channels) and wt (bins by channels by tapers). For adaptflag 0 and 1 every bin
# is computed on its own, so any selection of bins gives the same values. The adaptive
# weights (adaptflag 2) depend on all bins (the sum over the bins, and the convergence
# criterion is the maximum over the bins): Y must then hold the bins of the half spectrum
# (1 to nfft/2+1), which for real data contain all values, and mult the number of times
# that each occurs in the full spectrum of nfft bins.
function _adaptspec_bins(Y::Array{ComplexF64,3}, lambda::AbstractVector{Float64}, adaptflag::Int, nfft::Int;
                         mult = nothing)
    nb, nchan, ntap = size(Y)
    sk = abs.(Y) .^ 2
    if adaptflag == 0
        return _sum3(sk) ./ ntap, 2 * ntap .* ones(nb, 1), ones(nb, nchan, ntap)
    elseif adaptflag == 1
        length(lambda) == ntap || throw(DimensionMismatch("Arrays have incompatible sizes for this operation."))
        wt = repeat(reshape(collect(lambda), 1, 1, :), nb, nchan, 1)
        return _sum3(sk .* (wt .^ 2)) ./ _sum3(wt .^ 2), _wt2dof(wt), wt
    elseif adaptflag == 2
        mult === nothing && throw(ArgumentError("the adaptive weights need the half spectrum and mult"))
        return _adaptive(sk, lambda, nfft, nchan, ntap; mult = mult)
    else
        throw(ArgumentError("_adaptspec_bins supports adaptflag 0, 1 and 2"))
    end
end

# trapz(x, y)
_trapz(x, y) = sum((x[i+1] - x[i]) * (y[i] + y[i+1]) / 2 for i in 1:length(x)-1)

# the QR decomposition of hk (L by 3, L >= 3) as qr in MATLAB, and the covariance of the
# least-squares estimate up to the scaling with sigma^2: Ri = R \ eye(L) is inv(R3) followed
# by zeros, so covb = real(inv(R3) * transpose(inv(R3)))
function _qrbasis(hk::Matrix{ComplexF64})
    F  = qr(hk)
    R3 = UpperTriangular(F.R)
    Ri = inv(R3)
    covb = real(Ri * transpose(Ri))
    return F, R3, covb
end

"""
    _qiinv(yk, wt, vn, lambda, nw)

Port of `qiinv` (quadratic inverse multitaper spectrum with curvature correction): `yk`
the Fourier coefficients (frequencies by channels by tapers), `wt` the adaptive weights
(same size), `vn` the tapers (samples by tapers), `lambda` the concentrations and `nw` the
time-bandwidth product. Returns `(qispec, slope, quad)`, each frequencies by channels.
Unlike the MATLAB code (up to and including FieldTrip of 4 Dec 2026), the frequencies away
from 0 and Nyquist use the unfolded basis `hk0` also for the prediction from which the
residual variance is computed; MATLAB used the folded basis of the last folded frequency
before them there. This only affects `qispec` (by up to about 0.2% relative), and only
if the bandwidth `nw/nsmp` does not fall on a frequency bin.
"""
function _qiinv(yk::Array{ComplexF64,3}, wt::Array{Float64,3}, vn::Matrix{Float64},
                lambda::AbstractVector{Float64}, nw::Real)
    nsmp, ntap = size(vn)
    nfft, nchan, ntap_yk = size(yk)
    ntap_yk == ntap || throw(ArgumentError("yk and vn must have the same number of tapers (columns)."))
    nxi = 79
    L   = ntap^2
    minimum(lambda) < 0.9 && _warn("", "careful, poor leakage of eigenvalue $(minimum(lambda)). ntap may be too large.")

    bp  = nw / nsmp
    xi  = _linspace(-bp, bp, nxi)
    dxi = xi[2] - xi[1]
    t   = 0:nsmp-1
    Vj  = zeros(ComplexF64, nxi, ntap)
    for k in 1:ntap, i in 1:nxi
        om = 2.0 * pi * xi[i]
        ct = sum(vn[:, k] .* cos.(om .* t))
        st = sum(vn[:, k] .* sin.(om .* t))
        Vj[i, k] = (1.0 / sqrt(lambda[k])) * complex(ct, st)
    end

    C  = zeros(ComplexF64, L, nchan, nfft)
    Pk = zeros(ComplexF64, L, nxi)
    xk = yk .* wt
    m = 0
    for i in 1:ntap, k in 1:ntap
        m += 1
        C[m, :, :] = permutedims(conj.(xk[:, :, i]) .* xk[:, :, k])
        Pk[m, :]   = conj.(Vj[:, i]) .* Vj[:, k]
    end
    Pk[:, 1]   .*= 0.5
    Pk[:, end] .*= 0.5

    hslope = xi ./ bp
    hquad  = 2.0 .* (xi ./ bp) .^ 2 .- 1.0
    h1 = (Pk * ones(nxi)) .* dxi
    h2 = (Pk * hslope) .* dxi
    h3 = (Pk * hquad) .* dxi
    hk0 = hcat(h1, h2, h3)
    nh  = 3
    F0, R0, covb0 = _qrbasis(hk0)

    cte   = zeros(nfft, nchan); cte2 = zeros(nfft, nchan)
    slope = zeros(nfft, nchan); quad = zeros(nfft, nchan)
    sigma2 = zeros(nfft, nchan)
    slope_var = zeros(nfft, nchan); quad_var = zeros(nfft, nchan)
    faxis = collect((0:nfft-1) ./ nfft)
    faxis[faxis .> 0.5] .+= -1

    # lsqnonneg with a single column: the least-squares weight if the gradient is above the
    # tolerance and the weight is positive, otherwise 0
    rh1  = real(h1)
    tol  = 10 * eps() * sum(abs, rh1) * length(rh1)
    hh   = dot(rh1, rh1)
    hk   = hk0
    F, R, covb = F0, R0, covb0
    for ii in 1:nfft
        cjk = C[:, :, ii]
        f0  = abs(faxis[ii])
        if f0 <= bp || f0 >= 0.5 - bp
            hk = _folded_basis(Pk, xi, f0, bp)
            F, R, covb = _qrbasis(hk)
        else
            hk = hk0
            F, R, covb = F0, R0, covb0
        end
        for i in 1:nchan
            g = dot(rh1, real(cjk[:, i]))
            cte2[ii, i] = g > tol ? max(g / hh, 0.0) : 0.0
        end
        cjk2   = cjk .- h1 * transpose(cte2[ii, :])
        btilde = (F.Q' * cjk2)[1:nh, :]
        hmodel = R \ btilde
        cte[ii, :]   = real(hmodel[1, :])
        slope[ii, :] = real(hmodel[2, :])
        quad[ii, :]  = real(hmodel[3, :])
        pred = hk * real(hmodel)
        sigma2[ii, :] = vec(sum(abs.(cjk2 .- pred) .^ 2, dims = 1)) ./ (L - nh)
        slope_var[ii, :] = sigma2[ii, :] .* covb[2, 2]
        quad_var[ii, :]  = sigma2[ii, :] .* covb[3, 3]
    end
    slope     = slope ./ bp
    quad      = quad ./ (bp^2)
    slope_var = slope_var ./ (bp^2)
    quad_var  = quad_var ./ (bp^4)

    qispec = zeros(nfft, nchan)
    sr2 = quad .^ 2 ./ (quad .^ 2 .+ quad_var)
    sr1 = slope .^ 2 ./ (slope .^ 2 .+ slope_var)
    for ii in 1:nfft
        f0 = abs(faxis[ii])
        if f0 >= bp && f0 <= 0.5 - bp
            qicorr = sr2[ii, :] .* quad[ii, :] .* (1 / 6) .* bp^2
        else
            mu1, mu2 = _folded_moments(Pk, xi, f0)
            qicorr = sr1[ii, :] .* slope[ii, :] .* mu1 .+ sr2[ii, :] .* quad[ii, :] .* 0.5 .* mu2
        end
        qispec[ii, :] = cte2[ii, :] .- qicorr
    end
    return qispec, slope, quad
end

function _folded_basis(Pk, xi, f0, bp)
    dxi = xi[2] - xi[1]
    nu  = abs.(f0 .+ xi)
    nu  = 0.5 .- abs.(0.5 .- nu)
    hslope = (nu .- f0) ./ bp
    hquad  = 2.0 .* hslope .^ 2 .- 1.0
    return hcat((Pk * ones(length(xi))) .* dxi, (Pk * hslope) .* dxi, (Pk * hquad) .* dxi)
end

function _folded_moments(Pk, xi, f0)
    w  = vec(sum(real(Pk), dims = 1)) ./ size(Pk, 1)
    nu = abs.(f0 .+ xi)
    nu = 0.5 .- abs.(0.5 .- nu)
    d  = nu .- f0
    W0 = _trapz(xi, w)
    return _trapz(xi, w .* d) / W0, _trapz(xi, w .* d .^ 2) / W0
end
