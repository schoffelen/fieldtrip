"""
    neuvar(dat, time; order=1, pad=[], padtype="zero", polyorder=1)

Port of `ft_specest_neuvar`: the "neuronal variance", the standard deviation over time of
the `order`-th derivative of the (padded) data, per channel. Returns `Any[spectrum, 0]`,
with `spectrum` 1 by channels (as a spectrum with one frequency, 0 Hz). The polynomial
is removed on the standardized time axis (see `FieldTrip.Specest`). The options
`feedback`, `verbose`, and `freqoi`, `output`, `tapsmofrq`, `weightopt` and `ntaper` (which
`ft_freqanalysis` passes to all methods) are accepted and have no effect.
"""
function neuvar(dat::DataIn, time; order = 1, pad = nothing, padtype = "zero", feedback = nothing,
                polyorder = 1, verbose = true, freqoi = nothing, output = nothing, tapsmofrq = nothing,
                weightopt = nothing, ntaper = nothing)
    x = _specest_data(dat, polyorder; todouble = true)
    nchan, ndatsample = size(x)
    t, fsample = _timeaxis(time)
    dattime = ndatsample / fsample
    padsec  = _checkpad(pad, fsample, ndatsample)
    postpad = _ceil((padsec - dattime) * fsample)
    x = derivative(x; order = order)
    p = postpad == 0 ? x : padding(x, padtype, 0; postpadlength = postpad)
    spectrum = sqrt.(var(p, dims = 2, corrected = true))
    return Any[reshape(spectrum, 1, :), 0.0]
end
