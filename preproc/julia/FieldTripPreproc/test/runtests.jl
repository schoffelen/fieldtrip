using Test
using Statistics
using FieldTripPreproc

@testset "rectify" begin
    dat = [-1.0 2.0 -3.0; 4.0 -5.0 6.0]
    @test FieldTripPreproc.rectify(dat) == [1.0 2.0 3.0; 4.0 5.0 6.0]
    @test FieldTripPreproc.rectify(dat) isa Matrix{Float64}

    # element type is retained
    @test FieldTripPreproc.rectify(Float32.(dat)) isa Matrix{Float32}

    # NaNs are retained
    r = FieldTripPreproc.rectify([-1.0 NaN 2.0])
    @test r[1] == 1.0 && isnan(r[2]) && r[3] == 2.0

    # empty input
    @test size(FieldTripPreproc.rectify(zeros(0, 0))) == (0, 0)
    @test size(FieldTripPreproc.rectify(zeros(3, 0))) == (3, 0)

    # the result is a plain Array, also for a lazy input
    @test FieldTripPreproc.rectify(transpose(dat)) isa Matrix{Float64}
    @test FieldTripPreproc.rectify(view(dat, :, 1:2)) isa Matrix{Float64}
end

@testset "derivative" begin
    t = collect(0.0:9.0)
    f = reshape(t .^ 2, 1, :)
    d = FieldTripPreproc.derivative(f)
    @test d[2:end-1] ≈ 2 .* t[2:end-1]            # exact for a quadratic (central difference)
    @test d[1] == 1.0 && d[end] == 17.0            # one-sided at the edges
    @test FieldTripPreproc.derivative(f, 2)[3:end-2] ≈ fill(2.0, 6)
    @test FieldTripPreproc.derivative(f, 1, 0.5) ≈ 2 .* d
    @test FieldTripPreproc.derivative(f, 0) == f
    @test FieldTripPreproc.derivative(Float32.(f)) isa Matrix{Float32}
    @test FieldTripPreproc.derivative(reshape(t, :, 1)) ≈ ones(10, 1)   # column vector
    @test FieldTripPreproc.derivative(zeros(2, 1)) == zeros(2, 1)
    @test size(FieldTripPreproc.derivative(zeros(3, 0))) == (3, 0)
    @test_throws ArgumentError FieldTripPreproc.derivative(f, 1.5)
end

@testset "polyremoval and detrend" begin
    t   = reshape(collect(0.0:99.0), 1, :)
    dat = [3 .+ 2 .* t; 1 .- 0.5 .* t]
    r = FieldTripPreproc.polyremoval(dat, 1)
    @test r isa Vector{Any} && length(r) == 3
    @test maximum(abs, r[1]) < 1e-8
    @test size(r[3]) == (2, 100)

    # the default is flag=true: a standardised time axis
    rt = FieldTripPreproc.polyremoval(dat, 1, 1, 100, true)
    @test r[2] == rt[2] && r[3] == rt[3]
    @test abs(mean(r[3][2, :])) < 1e-12 && std(r[3][2, :]) ≈ 1
    @test r[2] * r[3] ≈ dat - r[1]

    # flag=false: the basis functions are the powers of the sample index, starting at 0
    rf0 = FieldTripPreproc.polyremoval(dat, 1, 1, 100, false)
    @test rf0[3][2, :] == collect(0.0:99.0)
    @test rf0[2] ≈ [3 2; 1 -0.5]
    @test rf0[1] ≈ r[1] atol=1e-8

    # a single sample: no scaling (the standard deviation is zero), and no NaN
    r1 = FieldTripPreproc.polyremoval(ones(2, 1), 1)
    @test !any(isnan, r1[1]) && !any(isnan, r1[3])
    @test FieldTripPreproc.detrend(dat)[1] ≈ r[1] atol=1e-8

    # order 0 removes the mean
    m = FieldTripPreproc.polyremoval(dat, 0)[1]
    @test m ≈ dat .- sum(dat, dims=2) ./ 100

    # estimate on a part of the data
    r2 = FieldTripPreproc.polyremoval(dat, 1, 11, 90)
    @test maximum(abs, r2[1]) < 1e-8

    # NaN in one sample for all channels: that sample is not used, but retained
    dn = copy(dat); dn[:, 5] .= NaN
    rn = FieldTripPreproc.polyremoval(dn, 1)[1]
    @test all(isnan, rn[:, 5])
    @test maximum(abs, rn[:, [1:4; 6:100]]) < 1e-8

    # NaN scattered over channels and samples: handled per channel
    ds = copy(dat); ds[1, 5] = NaN
    rs = FieldTripPreproc.polyremoval(ds, 1)[1]
    @test isnan(rs[1, 5]) && !isnan(rs[2, 5])
    @test maximum(abs, rs[2, :]) < 1e-8

    # element types
    @test FieldTripPreproc.polyremoval(Float32.(dat), 1)[1] isa Matrix{Float32}
    @test FieldTripPreproc.polyremoval(Float32.(dat), 1)[2] isa Matrix{Float32}
    @test FieldTripPreproc.polyremoval(Float32.(dat), 1)[3] isa Matrix{Float64}
    @test FieldTripPreproc.polyremoval(round.(Int32, dat), 1)[1] isa Matrix{Int32}

    # flag=true: the time axis is standardised before the basis functions are made
    for order in 1:4
        rf = FieldTripPreproc.polyremoval(dat, order, 1, 100, true)
        r0 = FieldTripPreproc.polyremoval(dat, order, 1, 100, false)
        @test all(rf[3][1, :] .== 1)
        @test abs(mean(rf[3][2, :])) < 1e-12 && std(rf[3][2, :]) ≈ 1
        @test rf[3][order+1, :] ≈ rf[3][2, :] .^ order
        # the same polynomial is removed. Without the flag this only holds for low orders: for
        # higher orders the raw time axis makes the estimate so ill-conditioned that pinv
        # discards singular values that are needed, and the polynomial is not removed (also
        # in the MATLAB original)
        order <= 2 && @test rf[1] ≈ r0[1] atol=1e-6
        @test dat - rf[1] ≈ rf[2] * rf[3]           # beta and x reproduce what was removed
    end
    # with the flag an exactly linear signal is removed completely at any order
    for order in 1:4
        @test maximum(abs, FieldTripPreproc.polyremoval(dat, order, 1, 100, true)[1]) < 1e-8
    end
    @test FieldTripPreproc.polyremoval(dat, 1, 1, 100, 1.0)[3] == FieldTripPreproc.polyremoval(dat, 1, 1, 100, true)[3]
    @test FieldTripPreproc.polyremoval(dat, 2)[3] == FieldTripPreproc.polyremoval(dat, 2, 1, 100, true)[3]
end

@testset "baselinecorrect" begin
    dat = [1.0 2.0 3.0 4.0; 10.0 10.0 20.0 20.0]
    r = FieldTripPreproc.baselinecorrect(dat)
    @test length(r) == 2
    @test r[1] ≈ [-1.5 -0.5 0.5 1.5; -5.0 -5.0 5.0 5.0]
    @test r[2] ≈ [2.5; 15.0]
    r2 = FieldTripPreproc.baselinecorrect(dat, 1, 2)
    @test r2[2] ≈ [1.5; 10.0]
    @test r2[1] ≈ dat .- [1.5; 10.0]
    @test FieldTripPreproc.baselinecorrect(Float32.(dat))[1] isa Matrix{Float32}
end

@testset "standardize" begin
    dat = [1.0 2.0 3.0 4.0; 2.0 4.0 6.0 8.0]
    r = FieldTripPreproc.standardize(dat)
    @test length(r) == 4
    @test vec(sum(r[1], dims=2)) ≈ zeros(2) atol=1e-12
    @test vec(std(r[1], dims=2)) ≈ ones(2)
    @test r[2] ≈ [10.0, 20.0] && r[3] ≈ [30.0, 120.0] && r[4] == [4.0, 4.0]

    # the state of two halves combined gives the same as all data at once
    ra = FieldTripPreproc.standardize(dat[:, 1:2], 1, 2)
    rb = FieldTripPreproc.standardize(dat, 3, 4, ra[2], ra[3], ra[4])
    @test rb[2] ≈ r[2] && rb[3] ≈ r[3] && rb[4] == r[4]
    @test rb[1] ≈ r[1]

    # non-finite samples are ignored for the estimate, but retained
    dn = copy(dat); dn[1, 2] = NaN
    rn = FieldTripPreproc.standardize(dn)
    @test isnan(rn[1][1, 2]) && rn[4] == [3.0, 4.0]
    @test FieldTripPreproc.standardize(Float32.(dat))[1] isa Matrix{Float32}
end

@testset "rereference" begin
    dat = [1.0 2.0 3.0; 3.0 4.0 5.0; 5.0 6.0 7.0]
    r = FieldTripPreproc.rereference(dat, 1:3)
    @test r[2] ≈ [3.0 4.0 5.0]
    @test r[1] ≈ dat .- [3.0 4.0 5.0]
    @test FieldTripPreproc.rereference(dat, 1)[1] ≈ dat .- dat[1:1, :]
    @test FieldTripPreproc.rereference(dat, [1.0 2.0], "median")[2] ≈ [2.0 3.0 4.0]
    @test FieldTripPreproc.rereference(dat, [1, 2, 3], "median")[2] ≈ [3.0 4.0 5.0]

    # NaNs spread to all channels, unless handlenan is true
    dn = copy(dat); dn[2, 2] = NaN
    @test all(isnan, FieldTripPreproc.rereference(dn, 1:3)[1][:, 2])
    rh = FieldTripPreproc.rereference(dn, 1:3, "avg", true)
    @test rh[2][2] ≈ 4.0 && !any(isnan, rh[1][[1, 3], :])
    @test_throws ArgumentError FieldTripPreproc.rereference(dn, 1:3, "rest", true, ones(3, 4))
    @test_throws ArgumentError FieldTripPreproc.rereference(dat, 1:3, "foo")

    # REST gives one output, and keeps only the reference channels
    G = reshape(sin.(1:3*20), 3, 20)
    rr = FieldTripPreproc.rereference(dat, 1:3, "rest", false, G)
    @test length(rr) == 1 && size(rr[1]) == (3, 3)
    @test_throws ArgumentError FieldTripPreproc.rereference(dat, 1:3, "rest")
end

@testset "padding" begin
    dat = [1.0 2.0 3.0 4.0 5.0 6.0; 6.0 5.0 4.0 3.0 2.0 1.0]
    pad(t, a, b...) = FieldTripPreproc.padding(dat, t, a, b...)
    @test pad("zero", 2) == hcat(zeros(2, 2), dat, zeros(2, 2))
    @test pad("zero", 1, 2) == hcat(zeros(2, 1), dat, zeros(2, 2))
    @test pad("nan", 1)[:, 1] |> x -> all(isnan, x)
    @test pad("edge", 2)[1, :] == [1, 1, 1, 2, 3, 4, 5, 6, 6, 6]
    @test pad("mean", 1)[:, 1] == [3.5, 3.5]
    @test pad("mirror", 2)[1, :] == [2, 1, 1, 2, 3, 4, 5, 6, 6, 5]   # the edge sample is repeated
    m = pad("mirror", 8)                                              # mirrors repeatedly
    @test size(m) == (2, 22) && all(in.(m[1, :], Ref(dat[1, :])))
    @test pad("localmean", 2)[:, 1:2] == [1.5 1.5; 5.5 5.5]           # mean of the first 2 samples
    @test pad("localmean", 5)[1, 1] == 2.0                            # at most half of the data (3 samples)
    @test pad("remove", 2) == dat[:, 3:4]
    @test pad("zero", 0, 0) == dat
    @test_throws ArgumentError pad("foo", 1)
    @test FieldTripPreproc.padding(Float32.(dat), "mean", 1) isa Matrix{Float32}
    @test FieldTripPreproc.padding(round.(Int32, dat), "mean", 1) isa Matrix{Int32}
end

@testset "medfilt1 and medianfilter" begin
    x = [1.0 5.0 2.0 8.0 3.0 9.0 4.0]
    @test FieldTripPreproc.medfilt1(x, 1) == x
    @test FieldTripPreproc.medfilt1(x, 3) == [1.0 2.0 5.0 3.0 8.0 4.0 4.0]  # zero padded ends
    @test FieldTripPreproc.medfilt1(x, 2)[1, 2] == 3.0                       # median of x[1:2]
    @test isnan(FieldTripPreproc.medfilt1([1.0 NaN 3.0 4.0 5.0], 3)[1, 1])
    @test FieldTripPreproc.medfilt1(Float32.(x), 3) isa Matrix{Float32}
    @test FieldTripPreproc.medianfilter(x, 3) == FieldTripPreproc.padding(
        FieldTripPreproc.medfilt1(FieldTripPreproc.padding(x, "localmean", 2), 3), "remove", 2)
    @test FieldTripPreproc.medianfilter(x, 1) == x
end

@testset "slidingrange" begin
    x = [1.0 5.0 2.0 8.0 3.0]
    @test FieldTripPreproc.slidingrange(x, 1) == zeros(1, 5)
    @test FieldTripPreproc.slidingrange(x, 3) == [4.0 4.0 6.0 6.0 5.0]
    @test FieldTripPreproc.slidingrange(x, 3, true) ≈ [4.0 4.0 6.0 6.0 5.0] ./ sqrt(3)
    @test FieldTripPreproc.slidingrange(Float32.(x), 3) isa Matrix{Float64}
    r = FieldTripPreproc.slidingrange([1.0 NaN 3.0 4.0 5.0], 3)
    @test r == [0.0 2.0 1.0 2.0 1.0]
    @test isnan(FieldTripPreproc.slidingrange([NaN NaN NaN], 3)[1, 1])
    @test_throws ArgumentError FieldTripPreproc.slidingrange(x, 4)
end

@testset "smooth" begin
    x = reshape(collect(1.0:20.0), 1, :)
    @test FieldTripPreproc.smooth(x, 1) == x
    s = FieldTripPreproc.smooth(x, 3)
    @test s[2:end-1] ≈ x[2:end-1]                    # a line is not changed by a symmetric kernel
    @test size(s) == size(x)
    @test FieldTripPreproc.smooth(x, [1, 1, 1]) ≈ s
    @test FieldTripPreproc.smooth(Float32.(x), 3) isa Matrix{Float32}
    c = FieldTripPreproc.smooth(ones(2, 30), 5)
    @test c ≈ ones(2, 30)
end

@testset "vector and scalar input" begin
    # Mex.jl passes a MATLAB row vector as a 1xN Matrix, a column vector as a Vector, a scalar as a number
    row = [1.0 -2.0 3.0 -4.0 5.0]
    col = [1.0, -2.0, 3.0]
    @test FieldTripPreproc.rectify(-0.75) == 0.75
    @test FieldTripPreproc.rectify(col) == abs.(col)
    @test FieldTripPreproc.rectify(row) == abs.(row)
    padf = x -> FieldTripPreproc.padding(x, "mean", 2)   # adds 2 samples at both ends
    for f in (x -> FieldTripPreproc.derivative(x, 1),
              x -> FieldTripPreproc.detrend(x),
              x -> FieldTripPreproc.baselinecorrect(x),
              x -> FieldTripPreproc.polyremoval(x, 1),
              x -> FieldTripPreproc.standardize(x),
              x -> FieldTripPreproc.medianfilter(x, 3),
              x -> FieldTripPreproc.slidingrange(x, 3),
              x -> FieldTripPreproc.smooth(x, 3),
              padf)
        for x in (row, col, -0.75)
            r = f(x)
            r = r isa Vector{Any} ? r[1] : r
            @test r isa AbstractMatrix
            sz = size(FieldTripPreproc._mat(x))
            @test size(r) == (f === padf ? (sz[1], sz[2] + 4) : sz)
        end
    end
    # a column vector is N channels of one sample, the same as the Nx1 matrix
    @test FieldTripPreproc.derivative(col, 1) == FieldTripPreproc.derivative(reshape(col, :, 1), 1)
    # like MATLAB's gradient(), which differentiates a column vector along its first dimension
    @test FieldTripPreproc.derivative(col, 1) == reshape([-3.0, 1.0, 5.0], 3, 1)
    @test FieldTripPreproc.baselinecorrect(col)[1] == zeros(3, 1)
    @test FieldTripPreproc.rereference(col, 1:3, "avg", false)[1] ≈ reshape(col .- sum(col)/3, 3, 1) # col .- sum(col)/3
end

@testset "signal helpers" begin
    @test FieldTripPreproc._round(2.5) == 3 && FieldTripPreproc._round(-2.5) == -3
    @test FieldTripPreproc._rat(1000 / 300) == (10, 3)
    @test FieldTripPreproc._rat(4.0) == (4, 1)
    @test FieldTripPreproc._rat(0.75) == (3, 4)
    @test FieldTripPreproc._nearest([1.0, 2.0, 3.0], 2.5) == 2       # a tie goes to the smaller
    @test FieldTripPreproc._nearest([1.0, 2.0, 3.0], 10.0) == 3
    @test FieldTripPreproc._nearest([1.0, 2.0, 3.0], -10.0) == 1
    @test FieldTripPreproc._nearest([3.0, 1.0, 2.0], 2.9) == 1       # unsorted
    @test FieldTripPreproc._nanmean_rows([1.0 NaN 3.0; NaN NaN NaN])[1] == 2.0
    @test isnan(FieldTripPreproc._nanmean_rows([NaN NaN])[1])
    # the two forms of the Kaiser window are the same
    @test FieldTripPreproc._kaiser(21, 5.0, "matlab") ≈ FieldTripPreproc._kaiser(21, 5.0, "compat")
    @test FieldTripPreproc._kaiser(20, 5.0, "matlab") ≈ FieldTripPreproc._kaiser(20, 5.0, "compat")
    # firls without a transition band is the truncated ideal lowpass filter
    h = FieldTripPreproc._firls(20, [0, 0.2, 0.2, 1], [1, 1, 0, 0])
    @test h ≈ [0.2 * (k == 0 ? 1.0 : sin(0.2pi * k) / (0.2pi * k)) for k in -10:10] atol=1e-12
    # filter with a FIR filter is a convolution
    x = randn(50)
    @test FieldTripPreproc._filter([0.5, 0.5], [1.0], x, [0.0]) ≈ 0.5 .* (x .+ [0; x[1:end-1]])
    # filtfilt of a constant signal is the constant times the squared DC gain, which for
    # an even-order Chebyshev filter is at the bottom of the passband ripple
    b, a = FieldTripPreproc._cheby1(4, 0.05, 0.3)
    g = sum(b) / sum(a)
    @test g ≈ 10^(-0.05 / 20)
    for v in ("matlab", "compat")
        @test FieldTripPreproc._filtfilt(b, a, fill(2.0, 100), v) ≈ fill(2 * g^2, 100)
    end
    # the full spectrum of real data is exactly conjugate symmetric
    for n in (8, 9)
        x = randn(2, n)
        X = FieldTripPreproc._fft_real(x, 2)
        @test X ≈ FieldTripPreproc.FFTW.fft(x, 2)
        @test FieldTripPreproc._fft_real(permutedims(x), 1) == permutedims(X)
        @test all(X[:, k] == conj(X[:, mod(n - k + 1, n) + 1]) for k in 1:n)
    end
end

@testset "hilbert" begin
    t = (0:999) ./ 1000
    x = reshape(cos.(2pi * 5 .* t), 1, :)                    # whole periods
    @test FieldTripPreproc.hilbert(x) ≈ ones(1, 1000)
    @test FieldTripPreproc.hilbert(x, "imag") ≈ reshape(sin.(2pi * 5 .* t), 1, :) atol=1e-12
    @test FieldTripPreproc.hilbert(x, "complex") ≈ reshape(cis.(2pi * 5 .* t), 1, :)
    @test FieldTripPreproc.hilbert(x, "complex") isa Matrix{ComplexF64}
    @test FieldTripPreproc.hilbert(x, "unwrap_angle") ≈ reshape(2pi * 5 .* t, 1, :) atol=1e-10
    @test FieldTripPreproc.hilbert(x, "yes") == FieldTripPreproc.hilbert(x, "abs")
    @test FieldTripPreproc.hilbert(Float32.(x)) isa Matrix{Float32}
    @test_throws ArgumentError FieldTripPreproc.hilbert(x, "foo")
    # a channel with a NaN becomes all NaN, unless handlenan
    y = [x; x]
    y[2, 100] = NaN
    @test all(isnan, FieldTripPreproc.hilbert(y)[2, :])
    r = FieldTripPreproc.hilbert(y, "abs", true, 0)
    @test isnan(r[2, 100]) && count(isnan, r) == 1
    r = FieldTripPreproc.hilbert(y, "abs", true, 4)
    @test findall(isnan, r[2, :]) == 98:101                  # convn(..., ones(1,4), 'same')
end

@testset "denoise" begin
    ref = randn(2, 500)
    dat = [2 .* ref[1:1, :] .- ref[2:2, :]; 0.5 .* ref[2:2, :]] .+ 3
    r = FieldTripPreproc.denoise(dat, ref)
    @test r isa Vector{Any} && length(r) == 2
    @test r[2] ≈ [2 -1; 0 0.5] atol=1e-12
    @test r[1] ≈ dat .- r[2] * (ref .- mean(ref, dims = 2))
    @test std(r[1][1, :]) < 1e-10
    rh = FieldTripPreproc.denoise(dat, ref, true)
    @test size(rh[2]) == (2, 4)                              # real and imaginary parts
    @test std(rh[1][1, :]) < 1e-8
end

@testset "dftfilter" begin
    Fs = 1000.0
    t  = (0:1999) ./ Fs
    s  = randn(2, 2000)
    line = reshape(sin.(2pi * 50 .* t), 1, :)
    dat = s .+ line
    for method in ("zero", "neighbour", "neighbour_fft")
        r = FieldTripPreproc.dftfilter(dat, Fs, 50.0, method, 1.0, 2.0)
        @test size(r) == size(dat)
        @test maximum(abs, r .- s) < 0.5
    end
    # the zero method removes a pure sine on whole periods exactly, and keeps the mean
    @test FieldTripPreproc.dftfilter(line .+ 3, Fs, 50.0) ≈ fill(3.0, 1, 2000)
    # several frequencies at once
    l3 = line .+ reshape(0.5 .* sin.(2pi * 100 .* t .+ 0.2), 1, :)
    @test FieldTripPreproc.dftfilter(l3, Fs, [50.0, 100.0]) ≈ zeros(1, 2000) atol=1e-10
    # the default bandwidths have three values, which are truncated
    @test size(FieldTripPreproc.dftfilter(dat, Fs, 50.0, "neighbour_fft", [1.0, 2.0, 3.0], [2.0, 2.0, 2.0])) == size(dat)
    @test_throws ArgumentError FieldTripPreproc.dftfilter(dat[:, 1:1999], Fs, 50.0, "neighbour_fft", 1.0, 2.0)
    @test_throws ArgumentError FieldTripPreproc.dftfilter(dat, Fs, 50.0, "foo", 1.0, 2.0)
    @test FieldTripPreproc.dftfilter(Float32.(dat), Fs, 50.0) isa Matrix{Float32}
end

@testset "resample" begin
    dat = randn(3, 1000)
    for v in ("matlab", "compat")
        r = FieldTripPreproc.resample(dat, 1000, 250, "downsample", v)
        @test r[1] == dat[:, 1:4:end] && r[2] == reshape(collect(1.0:4:1000), 1, :) && r[3] == 250
        r = FieldTripPreproc.resample(dat, 1000, 300, "resample", v)
        @test size(r[1]) == (3, 300) && size(r[2]) == (1, 300) && r[3] ≈ 300
        @test size(FieldTripPreproc.resample(dat, 1000, 250, "decimate", v)[1]) == (3, 250)
    end
    # a slow signal is retained by all methods with an anti-aliasing filter
    t = (0:999) ./ 1000
    slow = reshape(sin.(2pi * 3 .* t), 1, :)
    for m in ("resample", "decimate", "fft")
        r = FieldTripPreproc.resample(slow, 1000, 250, m)
        n = size(r[1], 2)
        off = m == "decimate" ? 3 / 1000 : 0.0         # decimate keeps samples 4:4:1000
        fs  = m == "fft" ? n : 250                     # fft: n samples span the same period
        ref = reshape(sin.(2pi * 3 .* ((0:n-1) ./ fs .+ off)), 1, :)
        @test maximum(abs, (r[1] .- ref)[:, 20:end-20]) < 0.02
    end
    # the fft method gives real output for real input
    @test FieldTripPreproc.resample(dat, 1000, 250, "fft")[1] isa Matrix{Float64}
    @test FieldTripPreproc.resample(dat, 1000, 1500, "fft")[1] isa Matrix{Float64}
    # NaN channels
    d = copy(dat); d[2, 10] = NaN
    r = FieldTripPreproc.resample(d, 1000, 250, "resample")[1]
    @test all(isnan, r[2, :]) && !any(isnan, r[[1, 3], :])
    # the same sampling rate
    @test FieldTripPreproc.resample(dat, 1000, 1000, "resample")[1] == dat
    @test FieldTripPreproc.resample(Float32.(dat), 1000, 250, "resample")[1] isa Matrix{Float32}
    @test_throws ArgumentError FieldTripPreproc.resample(dat, 1000, 250, "foo")
    @test_throws ArgumentError FieldTripPreproc.resample(dat, 1000, 250, "resample", "foo")
end

@testset "mexcall" begin
    @test FieldTripPreproc.mexcall("rectify", [-1.0 2.0]) == Any[true, [1.0 2.0]]
    r = FieldTripPreproc.mexcall("hilbert", [1.0 2.0], "foo")
    @test r[1] == false && occursin("incorrect specification", r[2])
    @test FieldTripPreproc.mexcall("nonexistent", 1.0)[1] == false
end
