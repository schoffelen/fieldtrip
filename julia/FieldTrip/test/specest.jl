# The unit tests of FieldTrip.Specest, included by runtests.jl. The comparison with the
# MATLAB originals is done in MATLAB, see specest/julia/README.md.

using LinearAlgebra
using Statistics
using FieldTrip.Specest
const SP = FieldTrip.Specest

@testset "dpss and windows" begin
    E, V = SP._dpss(500, 4)
    @test size(E) == (500, 8) && length(V) == 8
    @test E' * E ≈ I atol = 1e-10                       # orthonormal
    @test issorted(V, rev = true) && V[1] > 0.999999 && all(0 .<= V .<= 1)
    @test sum(E[:, 1]) > 0 && E[2, 2] > 0                # the sign convention
    @test E[:, 1] ≈ reverse(E[:, 1])                     # even and odd symmetry
    @test E[:, 2] ≈ -reverse(E[:, 2])
    @test size(SP._dpss(100, 0.4)[1], 2) == 1            # round(2NW) = 1
    @test_throws ArgumentError SP._dpss(100, NaN)
    @test_throws ArgumentError SP._dpss(100, 60)

    @test SP._hanning(5) ≈ [0.25, 0.75, 1, 0.75, 0.25]   # without the zeros at the ends
    @test SP._window("hamming", 5) ≈ [0.08, 0.54, 1, 0.54, 0.08]
    @test SP._window("tukeywin", 11, 0) == ones(11)
    @test SP._window("tukeywin", 11, 1) ≈ SP._window("hann", 11)
    @test SP._window("blackmanharris", 1) == [1.0]
    @test_throws ArgumentError SP._window("foo", 10)
    @test SP._colon(-1.0, 0.1, 1.0) ≈ collect(-1:0.1:1) && length(SP._colon(-1.0, 0.1, 1.0)) == 21
    # the second half is computed from b itself (1.1 + 16*0.05 is 1.9000000000000001), as MATLAB
    h = SP._colon(1.1, 0.05, 1.9)
    @test h[end] == 1.9 && h[10] == 1.5499999999999998 && h[2] == 1.1 + 0.05
    @test SP._sine_taper(10, 1)' * SP._sine_taper(10, 1) ≈ I
end

@testset "wavelet" begin
    fs = 1000.0
    t  = reshape(collect(0:999) ./ fs, 1, :)
    x  = sin.(2pi * 20 .* t) .+ 0.0 .* randn(2, 1000)
    spectrum, foi, toi = wavelet(x, t; freqoi = [10 20 30], timeoi = [0.3 0.5 0.7])
    @test size(spectrum) == (2, 3, 3) && vec(foi) == [10, 20, 30] && vec(toi) ≈ [0.3, 0.5, 0.7]
    p = abs.(spectrum[1, :, 2])
    @test argmax(p) == 2                                 # the power is at 20 Hz
    # times where the wavelet does not fit in the data are NaN
    s2 = wavelet(x, t; freqoi = [20], timeoi = [0.05 0.5])[1]   # 0.33 s long
    @test isnan(s2[1, 1, 1]) && !isnan(s2[1, 1, 2])
    # an even wavelet length (40 Hz: 168 samples): the convolution gives the first value at
    # b = N/2 = 84, and none of the values depends on the wrap-around of the circular
    # convolution (the zero padding)
    y  = randn(1, 1000)
    s1 = wavelet(y, t; freqoi = [40])[1][1, 1, :]
    s2 = wavelet(y, t; freqoi = [40], pad = 2)[1][1, 1, :]
    @test findfirst(isfinite, s1) == 84 && findlast(isfinite, s1) == 915
    @test all(i -> !isfinite(s1[i]) || abs(s1[i] - s2[i]) < 1e-12, eachindex(s1))
    @test_throws ArgumentError wavelet(x, t; pad = 0.5)
    @test_throws ArgumentError wavelet(x[:, 1], 0.0)     # one sample: no sampling rate
    # the options that have no effect are accepted
    @test wavelet(x, t; freqoi = [20], timeoi = [0.5], verbose = false, feedback = Dict())[1] ≈
          wavelet(x, t; freqoi = [20], timeoi = [0.5])[1]
end

@testset "mtmconvol" begin
    fs = 1000.0
    t  = reshape(collect(0:999) ./ fs, 1, :)
    x  = randn(3, 1000)
    r  = mtmconvol(x, t; taper = "hanning", freqoi = [10 20], timwin = [0.2 0.2], timeoi = [0.3 0.5])
    @test size(r[1]) == (1, 3, 2, 2) && r[2] == [1.0, 1.0]
    r = mtmconvol(x, t; taper = "dpss", freqoi = [10 20], timwin = [0.5 0.5], tapsmofrq = [4 8], timeoi = [0.3 0.5])
    @test r[2] == [3.0, 7.0] && size(r[1]) == (7, 3, 2, 2)
    @test all(isnan, r[1][4:7, :, 1, :])                 # fewer tapers at 10 Hz
    r2 = mtmconvol(x, t; taper = "dpss", freqoi = [10 20], timwin = [0.5 0.5], tapsmofrq = [4 8], timeoi = [0.3 0.5], dimord = "chan_time_freqtap")
    @test size(r2[1]) == (3, 2, 10) && r2[1][:, :, 1] ≈ r[1][1, :, 1, :]
    @test_throws ArgumentError mtmconvol(x, t; taper = "hanning", freqoi = [10 20])
    @test_throws ArgumentError mtmconvol(x, t; taper = "hanning", freqoi = [10 20], timwin = [0.2])
    @test_throws ArgumentError mtmconvol(x, t; taper = "dpss", freqoi = [10 20], timwin = [0.2 0.2])
    @test_throws ArgumentError mtmconvol(x, t; taper = "foo", freqoi = [10 20], timwin = [0.2 0.2])
end

@testset "mtmfft" begin
    fs = 1000.0
    t  = reshape(collect(0:999) ./ fs, 1, :)
    x  = randn(3, 1000)
    r  = mtmfft(x, t; taper = "hanning")
    @test length(r) == 4 && size(r[1]) == (1, 3, 501) && r[4] == 2.0
    r  = mtmfft(x, t; taper = "dpss", tapsmofrq = 4)
    @test length(r) == 5 && size(r[1]) == (7, 3, 501) && size(r[5]) == (3, 501)
    # the mean over tapers of the power is the spectrum
    @test vec(sum(abs2, r[1][:, 1, 10:12], dims = 1)) ./ 7 ≈ r[5][1, 10:12]
    r  = mtmfft(x, t; taper = "dpss", tapsmofrq = 4, weightopt = "qiinv")
    @test length(r) == 8 && all(size.(r[5:8]) .== Ref((3, 501)))
    # a variable number of tapers: only with dimord chan_freqtap, unless it is constant
    @test_throws ArgumentError mtmfft(x, t; taper = "dpss", freqoi = [5 10], tapsmofrq = [2 4])
    r  = mtmfft(x, t; taper = "dpss", freqoi = [5 10], tapsmofrq = [2 4], dimord = "chan_freqtap")
    @test size(r[1]) == (3, 3 + 7) && vec(r[2]) == [3, 7]
    r  = mtmfft(x, t; taper = "dpss", freqoi = [5 10], tapsmofrq = [4 4])
    @test size(r[1]) == (7, 3, 2)
    @test_throws ArgumentError mtmfft(x, t)
    @test_throws ArgumentError mtmfft(x, t; taper = "dpss", tapsmofrq = 4, weightopt = "foo")
    # through mexcall, as from MATLAB
    r = FieldTrip.mexcall("Specest", "mtmfft", Any[x, t], Any["taper", "hanning", "output", "pow", "ntaper", zeros(0, 0)])
    @test r[1] && size(r[2][1]) == (1, 3, 501)
end

@testset "neuvar" begin
    t = reshape(collect(0:999) ./ 1000, 1, :)
    x = randn(3, 1000) .+ 5
    r = neuvar(x, t)
    @test size(r[1]) == (1, 3) && r[2] == 0.0
    # the first derivative (central differences, as ft_preproc_derivative)
    @test vec(neuvar(x, t; polyorder = -1)[1]) ≈ vec(sqrt.(var(FieldTrip.Preproc.derivative(x), dims = 2)))
    # order 0 without the polynomial removal is the standard deviation of the data
    @test vec(neuvar(x, t; order = 0, polyorder = -1)[1]) ≈ vec(std(x, dims = 2))
    @test_throws ArgumentError neuvar(x, t; pad = 0.5)
end

@testset "hilbert" begin
    fs = 1000.0
    t  = reshape(collect(0:1999) ./ fs, 1, :)
    x  = sin.(2pi * 20 .* t) .+ 0.1 .* randn(2, 2000)
    toi = reshape(collect(0.5:0.1:1.5), 1, :)
    spectrum, foi, toi2 = SP.hilbert(x, t; freqoi = [10 20 40], width = 4, timeoi = toi, bpfilttype = "firws")
    @test size(spectrum) == (2, 3, 11) && vec(foi) == [10, 20, 40]
    @test all(abs.(spectrum[:, 2, :]) .> 0.8) && all(abs.(spectrum[:, 1, :]) .< 0.3)   # the 20 Hz oscillation
    # a band that includes 0 Hz is left out
    @test vec(SP.hilbert(x, t; freqoi = [2 20], width = 4, timeoi = toi, bpfilttype = "firws")[2]) == [20]
    # edge artifacts as NaN (all times)
    s = SP.hilbert(x, t; freqoi = [20], width = 4, bpfilttype = "firws", bpfiltord = 200, edgeartnan = true)[1]
    @test all(isnan, s[:, 1, 1:100]) && !any(isnan, s[:, 1, 101:1900]) && all(isnan, s[:, 1, 1901:2000])
    # and for a selection of times: at their positions in timeoi (MATLAB used the sample
    # numbers as positions, see the help of FieldTrip.Specest.hilbert)
    s2, _, toi3 = SP.hilbert(x, t; freqoi = [20], width = 4, bpfilttype = "firws", bpfiltord = 200,
                             edgeartnan = true, timeoi = [0.05 0.5 1.0 1.95])
    @test size(s2) == (2, 1, 4) && vec(toi3) ≈ [0.05, 0.5, 1.0, 1.95]
    @test all(isnan, s2[:, 1, [1, 4]]) && s2[:, 1, 2] == s[:, 1, 501] && s2[:, 1, 3] == s[:, 1, 1001]
    @test_throws ArgumentError SP.hilbert(x, t; freqoi = [20], edgeartnan = true)
    @test_throws ArgumentError SP.hilbert(x, t; freqoi = [20], bpfilttype = "firws", edgeartnan = true)
    @test FieldTrip.mexcall("Specest", "hilbert", Any[x, t], Any["freqoi", [20.0], "width", 4.0, "timeoi", toi])[1]
end

@testset "sampling rate off in the last bit" begin
    # a time axis at 300 Hz on which 1/mean(diff(time)) is not exactly 300
    t0 = findfirst(t0 -> (t = t0 .+ (0:599) ./ 300; 1 / (sum(diff(t)) / 599) != 300), 1.0:0.37:200.0)
    t  = reshape(collect((1.0:0.37:200.0)[t0] .+ (0:599) ./ 300), 1, :)
    @test 1 / (sum(diff(vec(t))) / 599) != 300
    x  = randn(2, 600)
    # pad equal to the length of the data: no padding (MATLAB would pad one sample when
    # (pad - dattime)*fsample is just above 0)
    @test neuvar(x, t; pad = 2.0)[1] == neuvar(x, t)[1]
    @test SP.hilbert(x, t; freqoi = [20], width = 4, bpfilttype = "firws", pad = 2.0)[1] ==
          SP.hilbert(x, t; freqoi = [20], width = 4, bpfilttype = "firws")[1]
    # a window of 0.3 s is 90 samples, which fits for samples 45 to 554 (convolution)
    s = mtmconvol(x, t; taper = "hanning", freqoi = [20], timwin = [0.3], dimord = "chan_time_freqtap")[1]
    @test findfirst(!isnan, s[1, :, 1]) == 45 && findlast(!isnan, s[1, :, 1]) == 554
    @test SP._snap(90.00000000000001) == 90 && SP._snap(89.5) == 89.5 && SP._ceil(1.3e-13) == 0
end

@testset "cache of tapers and wavelets" begin
    t = reshape(collect(0:999) ./ 1000, 1, :)
    x = randn(3, 1000)
    calls = (() -> mtmfft(x, t; taper = "dpss", tapsmofrq = 4),
             () -> mtmconvol(x, t; taper = "dpss", freqoi = [10 20], timwin = [0.5 0.5], tapsmofrq = [4 6], timeoi = [0.5]),
             () -> wavelet(x, t; freqoi = [10 20], timeoi = [0.5]))
    for f in calls
        SP._clearcache()
        a = f()                # computed
        b = f()                # from the cache
        SP._clearcache()
        c = f()                # computed again
        @test isequal(a, b) && isequal(a, c)
    end
    @test !isempty(SP._CACHE)
    # another smoothing is another entry, and the cached values are not changed by the caller
    n0 = length(SP._CACHE)
    r = mtmconvol(x, t; taper = "dpss", freqoi = [10 20], timwin = [0.5 0.5], tapsmofrq = [5 6], timeoi = [0.5])
    @test length(SP._CACHE) > n0
    r[2] .= 0
    @test mtmconvol(x, t; taper = "dpss", freqoi = [10 20], timwin = [0.5 0.5], tapsmofrq = [5 6], timeoi = [0.5])[2] != r[2]
    # the size limit: the least recently used entries are removed
    old = SP._CACHEMAXBYTES[]
    try
        SP._clearcache()
        SP._CACHEMAXBYTES[] = 200_000
        for nw in 2:6
            SP._dpss(1000, nw)  # 64 kB per 8 tapers of 1000 samples
        end
        @test SP._CACHEBYTES[] <= 200_000 && haskey(SP._CACHE, (:dpss, 1000, 6.0)) && !haskey(SP._CACHE, (:dpss, 1000, 2.0))
    finally
        SP._CACHEMAXBYTES[] = old
        SP._clearcache()
    end
    # errors are not cached
    @test_throws ArgumentError SP._dpss(100, 60)
    @test isempty(SP._CACHE)
end

@testset "irasa" begin
    fs = 250.0
    t  = reshape(collect(0:1999) ./ fs, 1, :)
    # 1/f-like noise (cumulative sum of white noise) plus a 10 Hz oscillation
    x  = cumsum(randn(2, 2000), dims = 2) ./ 10 .+ sin.(2pi * 10 .* t)
    spectrum, ntaper, foi, hset = irasa(x, t)
    W = 2^floor(Int, log2(0.9 * 2000))                   # 1024 samples, padded to 2048
    @test size(spectrum) == (1, 2, 1025) && vec(foi) ≈ (0:1024) ./ (2048 / fs) && all(ntaper .== 1)
    @test vec(hset) == SP._colon(1.1, 0.05, 1.9) && W == 1024
    orig = irasa(x, t; output = "original")[1]
    i10 = argmin(abs.(vec(foi) .- 10))
    # the oscillation is in the original spectrum but not in the fractal one
    @test all(orig[1, :, i10] .> 20 .* spectrum[1, :, i10])
    # frequencies at which all factors h take them above fs/2 (foi*1.1 > 125 Hz) are NaN
    nanf = vec(foi) .* 1.1 .> fs / 2
    @test all(isnan, spectrum[1, :, nanf]) && all(spectrum[1, :, .!nanf][:, 2:end] .> 0)
    # with mfunc none_* the individual spectra, and hset followed by 1 ./ hset
    s1, n1, _, h1 = irasa(x, t; hset = [1.2 1.5], mfunc = "none_individual")
    @test size(s1) == (4, 2, 1025) && vec(h1) == [1.2, 1.5, 1 / 1.2, 1 / 1.5] && all(n1 .== 4)
    s2 = irasa(x, t; hset = [1.2 1.5], mfunc = "none_mean")[1]
    @test s2 ≈ sqrt.(s1[1:2, :, :] .* s1[3:4, :, :])
    # median over the factors of these geometric means; above fs/2/h left out
    s3 = irasa(x, t; hset = [1.2 1.5 1.7], freqoi = [10 50 100])[1]
    s4 = irasa(x, t; hset = [1.2 1.5 1.7], freqoi = [10 50 100], mfunc = "none_mean")[1]
    @test s3[1, :, 1] ≈ vec(median(s4[:, :, 1], dims = 1))
    @test s3[1, :, 3] ≈ s4[1, :, 3]                      # 100 Hz: only h = 1.2 stays below 125 Hz
    # the windows: one window of all data
    @test size(irasa(x, t; windowlength = "all")[1]) == (1, 2, 2001)
    @test_throws ArgumentError irasa(x, t; windowlength = 10)
    @test_throws ArgumentError irasa(x, t; output = "pow")
    @test_throws ArgumentError irasa(x, t; mfunc = "mean")
    @test_throws ArgumentError irasa(x, t; taper = "sine", tapsmofrq = 2)
    @test_throws ArgumentError irasa(x, t; taper = "dpss", tapsmofrq = 2, weightopt = "qiinv")
    @test_throws ArgumentError irasa(x, t; taper = "dpss")
    @test_throws ArgumentError irasa(x, t; pad = 1)
    # as in MATLAB: without ntaper the compressed data has too few dpss tapers
    @test_throws ArgumentError irasa(x, t; taper = "dpss", tapsmofrq = 2)
    @test size(irasa(x, t; taper = "dpss", tapsmofrq = 2, ntaper = 3, weightopt = "adapt")[1]) == (1, 2, 1025)
    @test SP._trimmean([1.0, NaN, 3, 100, -50], 0.1) ≈ 13.5    # 0.1 percent of 4 values: none trimmed
    @test SP._trimmean(collect(1.0:10), 20) == 5.5 && SP._trimmean([1.0, 2, 30], 40) == 2.0
    @test isnan(SP._nanmedian([NaN, NaN])) && SP._nanmedian([1.0, NaN, 3]) == 2.0
end

@testset "threads (specest)" begin
    # the loops over frequencies and tapers are split over the Julia threads; the result
    # is identical for any number of threads (run with julia -t 4 to test this)
    nt = Threads.nthreads(:default)
    t  = reshape(collect(0:1999) ./ 1000, 1, :)
    x  = randn(8, 2000)
    toi = reshape(collect(0.2:0.01:1.8), 1, :)
    foi = reshape(collect(4.0:4:40), 1, :)
    calls = (() -> mtmfft(x, t; taper = "dpss", tapsmofrq = 4),
             () -> mtmfft(x, t; taper = "dpss", tapsmofrq = 4, weightopt = "adapt"),
             () -> mtmconvol(x, t; taper = "dpss", freqoi = foi, timwin = fill(0.5, 1, 10), tapsmofrq = fill(6.0, 1, 10), timeoi = toi),
             () -> mtmconvol(x, t; taper = "hanning", freqoi = foi, timwin = fill(0.5, 1, 10), timeoi = toi, dimord = "chan_time_freqtap"),
             () -> wavelet(x, t; freqoi = foi, timeoi = toi),
             () -> wavelet(Float32.(x), t; freqoi = foi, timeoi = toi),
             () -> SP.hilbert(x, t; freqoi = foi, width = 2, timeoi = toi, bpfilttype = "firws"),
             () -> irasa(x, t),
             () -> irasa(x, t; taper = "dpss", tapsmofrq = 4, ntaper = 3, mfunc = "median_dpss"))
    old = FieldTrip.Shared._NTHREADS[]
    try
        for f in calls
            FieldTrip.setthreads(1);  a = f()
            FieldTrip.setthreads(nt); b = f()
            @test isequal(a, b)
        end
    finally
        FieldTrip.setthreads(max(old, 1))
    end
end

@testset "options of ft_freqanalysis" begin
    # ft_freqanalysis passes pad, padtype, freqoi, polyorder and output to all methods, and
    # tapsmofrq, weightopt and ntaper if cfg.tapsmofrq is set; the MATLAB functions ignore
    # the ones they do not use, the Julia functions accept them
    t = reshape(collect(0:999) ./ 1000, 1, :)
    x = randn(2, 1000)
    common = Any["pad", zeros(0, 0), "padtype", "zero", "polyorder", 0.0, "output", "pow",
                 "tapsmofrq", 4.0, "weightopt", "mean", "ntaper", zeros(0, 0), "feedback", Dict{String,Any}("i" => 1.0, "n" => 1.0), "verbose", false]
    for (f, opt) in (("wavelet", Any["freqoi", [10.0 20.0], "timeoi", [0.5]]),
                     ("hilbert", Any["freqoi", [10.0 20.0], "timeoi", [0.5], "width", 2.0, "edgeartnan", "no"]),
                     ("neuvar", Any["freqoi", zeros(0, 0)]),
                     ("mtmfft", Any["freqoi", [10.0 20.0], "taper", "hanning"]),
                     ("mtmconvol", Any["freqoi", [10.0 20.0], "timeoi", [0.5], "timwin", [0.2 0.2], "taper", "hanning", "dimord", "chan_time_freqtap"]))
        r = FieldTrip.mexcall("Specest", f, Any[x, t], vcat(opt, common))
        @test r[1] || (println(f, ": ", r[2]); false)
    end
    # irasa, as ft_freqanalysis calls it (with cfg.output 'fractal')
    irasaopt = Any["taper", "hanning", "taperopt", zeros(0, 0), "hset", zeros(0, 0), "nwindow", 10.0,
                   "windowlength", "auto", "mfunc", "median", "pad", 2.048, "padtype", "zero",
                   "freqoi", [10.0 20.0], "polyorder", 0.0, "output", "fractal",
                   "feedback", Dict{String,Any}("i" => 1.0, "n" => 1.0), "verbose", false]
    r = FieldTrip.mexcall("Specest", "irasa", Any[x, t], irasaopt)
    @test r[1] || (println("irasa: ", r[2]); false)
end
