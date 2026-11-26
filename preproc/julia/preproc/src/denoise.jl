"""
    denoise(dat, refdat; hilbertflag=false)

Regresses the reference channels `refdat` out of the data `dat` (both channels by
samples), after removing the mean (ignoring NaNs) of both. With `hilbertflag` the real
and imaginary parts of the Hilbert transform of the references are used as regressors.
Returns `[dat, w]` with the cleaned data and the regression weights. Port of
`ft_preproc_denoise`.
"""
function denoise(dat::DataIn, refdat::DataIn; hilbertflag=false)
    dat    = _mat(dat)
    refdat = _mat(refdat)
    _nanwarning(dat, refdat)
    hilbertflag = _scalar(_default(hilbertflag, false))
    T  = _floattype(dat)
    x  = Matrix{Float64}(dat)
    r  = Matrix{Float64}(refdat)

    m1 = _nanmean_rows(x)
    m2 = _nanmean_rows(r)
    r  = r .- m2
    tmpdat = x .- m1

    if hilbertflag > 0
        # hilbert(refdat')' transforms along the samples (or over the references if
        # there is only one sample); the ' is the complex conjugate transpose, which
        # flips the sign of the imaginary part
        h = conj.(_analytic(r))
        r = vcat(real.(h), imag.(h))
    end

    c12 = tmpdat * r'          # covariance between signals and references
    c1  = r * r'               # covariance between references and references
    w   = Matrix((_pinv(c1) * c12')')
    out = x - w * r
    return Any[_restore(T, out), _restore(T, w)]
end
