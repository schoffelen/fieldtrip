"""
    rectify(dat)

Rectify the data, i.e. convert all samples with a negative value into the positive
value of the same magnitude. Port of `ft_preproc_rectify`. NaNs are retained.
"""
function rectify(dat::AbstractArray{<:Number})
    return Array(abs.(dat))
end
rectify(x::Number) = abs(x)
