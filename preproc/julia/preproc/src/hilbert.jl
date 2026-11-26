"""
    hilbert(dat; option="abs", handlenan=false, padnan=0)

The Hilbert transform of the data (channels by samples), post-processed according to
`option`, which is one of `"abs"` (or `"yes"`), `"complex"` (or `"no"`), `"real"`,
`"imag"`, `"absreal"`, `"absimag"`, `"angle"` or `"unwrap_angle"`. With `handlenan`
the non-finite samples are set to zero before the transform and to NaN afterwards,
extended by `padnan` samples. Port of `ft_preproc_hilbert`.
"""
function hilbert(dat::DataIn; option="abs", handlenan=false, padnan=0)
    dat = _mat(dat)
    _nanwarning(dat)
    option    = String(_default(option, "abs"))
    handlenan = _istrue(_default(handlenan, false))
    padnan    = _scalar(_default(padnan, 0))
    T   = _floattype(dat)
    x   = Matrix{T}(dat)
    if handlenan
        nonfinite = .!isfinite.(x)
        x[nonfinite] .= 0
    end

    z = _analytic(x)

    out = if option in ("yes", "abs")
        abs.(z)
    elseif option in ("no", "complex")
        z
    elseif option == "real"
        real.(z)
    elseif option == "imag"
        imag.(z)
    elseif option == "absreal"
        abs.(real.(z))
    elseif option == "absimag"
        abs.(imag.(z))
    elseif option == "angle"
        angle.(z ./ abs.(z))
    elseif option == "unwrap_angle"
        _unwrap_rows(angle.(z ./ abs.(z)))
    else
        throw(ArgumentError("incorrect specification of the optional input argument"))
    end

    if handlenan
        n = _int(padnan, "padnan")
        if n != 0
            # convn(double(nonfinite), ones(1,n), 'same') > 0
            N   = size(nonfinite, 2)
            off = n ÷ 2
            grown = falses(size(nonfinite))
            for c in axes(nonfinite, 1), i in 1:N
                lo = max(1, i + off - n + 1)
                hi = min(N, i + off)
                grown[c, i] = any(view(nonfinite, c, lo:hi))
            end
            nonfinite = grown
        end
        out[nonfinite] .= NaN
    end
    return out
end
