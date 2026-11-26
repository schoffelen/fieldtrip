"""
    derivative(dat; order=1, deltat=1)

Temporal `order`-th derivative of the data (channels by samples), computed by
applying the central-difference gradient `order` times and dividing by `deltat`.
Port of `ft_preproc_derivative`. NaNs propagate to neighbouring samples.
"""
function derivative(dat::DataIn; order=1, deltat=1)
    dat = _mat(dat)
    _nanwarning(dat)
    n  = _int(_scalar(_default(order, 1)), "order")
    T  = _floattype(dat)
    d  = Matrix{T}(dat)
    dt = T(_scalar(_default(deltat, 1)))
    for _ in 1:n
        d = _gradient(d) ./ dt
    end
    return d
end

# Equivalent of the MATLAB function gradient(F) for a matrix with unit spacing:
# along the second dimension (samples), or along the first for a column vector.
function _gradient(F::Matrix{T}) where {T<:AbstractFloat}
    nr, nc = size(F)
    isempty(F) && return copy(F)
    nr > 1 && nc == 1 && return permutedims(_gradient(permutedims(F)))
    g = zeros(T, nr, nc)
    nc == 1 && return g
    g[:, 1]   = F[:, 2] .- F[:, 1]
    g[:, end] = F[:, end] .- F[:, end-1]
    if nc > 2
        g[:, 2:end-1] = (F[:, 3:end] .- F[:, 1:end-2]) ./ 2
    end
    return g
end
