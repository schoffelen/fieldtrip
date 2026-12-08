# The unit tests of FieldTrip.Preproc, included by runtests.jl

using Statistics
using FieldTrip.Preproc

# runs f and returns its result and the warnings that it gave with _warn, as mexcall
# collects them for MATLAB
function collectwarnings(f)
    empty!(Preproc._WARNINGS)
    Preproc._COLLECT[] = true
    try
        return f(), copy(Preproc._WARNINGS)
    finally
        Preproc._COLLECT[] = false
    end
end

@testset "rectify" begin
    dat = [-1.0 2.0 -3.0; 4.0 -5.0 6.0]
    @test Preproc.rectify(dat) == [1.0 2.0 3.0; 4.0 5.0 6.0]
    @test Preproc.rectify(dat) isa Matrix{Float64}

    # element type is retained
    @test Preproc.rectify(Float32.(dat)) isa Matrix{Float32}

    # NaNs are retained
    r = Preproc.rectify([-1.0 NaN 2.0])
    @test r[1] == 1.0 && isnan(r[2]) && r[3] == 2.0

    # empty input
    @test size(Preproc.rectify(zeros(0, 0))) == (0, 0)
    @test size(Preproc.rectify(zeros(3, 0))) == (3, 0)

    # the result is a plain Array, also for a lazy input
    @test Preproc.rectify(transpose(dat)) isa Matrix{Float64}
    @test Preproc.rectify(view(dat, :, 1:2)) isa Matrix{Float64}
end

@testset "derivative" begin
    t = collect(0.0:9.0)
    f = reshape(t .^ 2, 1, :)
    d = Preproc.derivative(f)
    @test d[2:end-1] ≈ 2 .* t[2:end-1]            # exact for a quadratic (central difference)
    @test d[1] == 1.0 && d[end] == 17.0            # one-sided at the edges
    @test Preproc.derivative(f; order=2)[3:end-2] ≈ fill(2.0, 6)
    @test Preproc.derivative(f; order=1, deltat=0.5) ≈ 2 .* d
    @test Preproc.derivative(f; order=0) == f
    @test Preproc.derivative(Float32.(f)) isa Matrix{Float32}
    @test Preproc.derivative(reshape(t, :, 1)) ≈ ones(10, 1)   # column vector
    @test Preproc.derivative(zeros(2, 1)) == zeros(2, 1)
    @test size(Preproc.derivative(zeros(3, 0))) == (3, 0)
    @test_throws ArgumentError Preproc.derivative(f; order=1.5)
end

@testset "polyremoval and detrend" begin
    t   = reshape(collect(0.0:99.0), 1, :)
    dat = [3 .+ 2 .* t; 1 .- 0.5 .* t]
    r = Preproc.polyremoval(dat, 1)
    @test r isa Vector{Any} && length(r) == 3
    @test maximum(abs, r[1]) < 1e-8
    @test size(r[3]) == (2, 100)

    # the default is flag=true: a standardised time axis
    rt = Preproc.polyremoval(dat, 1; begsample=1, endsample=100, flag=true)
    @test r[2] == rt[2] && r[3] == rt[3]
    @test abs(mean(r[3][2, :])) < 1e-12 && std(r[3][2, :]) ≈ 1
    @test r[2] * r[3] ≈ dat - r[1]

    # flag=false: the basis functions are the powers of the sample index, starting at 0
    rf0 = Preproc.polyremoval(dat, 1; begsample=1, endsample=100, flag=false)
    @test rf0[3][2, :] == collect(0.0:99.0)
    @test rf0[2] ≈ [3 2; 1 -0.5]
    @test rf0[1] ≈ r[1] atol=1e-8

    # a single sample: no scaling (the standard deviation is zero), and no NaN
    r1 = Preproc.polyremoval(ones(2, 1), 1)
    @test !any(isnan, r1[1]) && !any(isnan, r1[3])
    @test Preproc.detrend(dat)[1] ≈ r[1] atol=1e-8

    # order 0 removes the mean
    m = Preproc.polyremoval(dat, 0)[1]
    @test m ≈ dat .- sum(dat, dims=2) ./ 100

    # estimate on a part of the data
    r2 = Preproc.polyremoval(dat, 1; begsample=11, endsample=90)
    @test maximum(abs, r2[1]) < 1e-8

    # NaN in one sample for all channels: that sample is not used, but retained
    dn = copy(dat); dn[:, 5] .= NaN
    rn = Preproc.polyremoval(dn, 1)[1]
    @test all(isnan, rn[:, 5])
    @test maximum(abs, rn[:, [1:4; 6:100]]) < 1e-8

    # NaN scattered over channels and samples: handled per channel
    ds = copy(dat); ds[1, 5] = NaN
    rs = Preproc.polyremoval(ds, 1)[1]
    @test isnan(rs[1, 5]) && !isnan(rs[2, 5])
    @test maximum(abs, rs[2, :]) < 1e-8

    # element types
    @test Preproc.polyremoval(Float32.(dat), 1)[1] isa Matrix{Float32}
    @test Preproc.polyremoval(Float32.(dat), 1)[2] isa Matrix{Float32}
    @test Preproc.polyremoval(Float32.(dat), 1)[3] isa Matrix{Float64}
    @test Preproc.polyremoval(round.(Int32, dat), 1)[1] isa Matrix{Int32}

    # flag=true: the time axis is standardised before the basis functions are made
    for order in 1:4
        rf = Preproc.polyremoval(dat, order; begsample=1, endsample=100, flag=true)
        r0 = Preproc.polyremoval(dat, order; begsample=1, endsample=100, flag=false)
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
        @test maximum(abs, Preproc.polyremoval(dat, order; begsample=1, endsample=100, flag=true)[1]) < 1e-8
    end
    @test Preproc.polyremoval(dat, 1; flag=1.0)[3] == Preproc.polyremoval(dat, 1; flag="yes")[3]
    @test Preproc.polyremoval(dat, 2)[3] == Preproc.polyremoval(dat, 2; begsample=1, endsample=100, flag=true)[3]
end

@testset "baselinecorrect" begin
    dat = [1.0 2.0 3.0 4.0; 10.0 10.0 20.0 20.0]
    r = Preproc.baselinecorrect(dat)
    @test length(r) == 2
    @test r[1] ≈ [-1.5 -0.5 0.5 1.5; -5.0 -5.0 5.0 5.0]
    @test r[2] ≈ [2.5; 15.0]
    r2 = Preproc.baselinecorrect(dat; begsample=1, endsample=2)
    @test r2[2] ≈ [1.5; 10.0]
    @test r2[1] ≈ dat .- [1.5; 10.0]
    @test Preproc.baselinecorrect(Float32.(dat))[1] isa Matrix{Float32}
end

@testset "standardize" begin
    dat = [1.0 2.0 3.0 4.0; 2.0 4.0 6.0 8.0]
    r = Preproc.standardize(dat)
    @test length(r) == 2 && keys(r[2]) == (:s, :ss, :n)
    @test vec(sum(r[1], dims=2)) ≈ zeros(2) atol=1e-12
    @test vec(std(r[1], dims=2)) ≈ ones(2)
    @test r[2].s ≈ [10.0, 20.0] && r[2].ss ≈ [30.0, 120.0] && r[2].n == [4.0, 4.0]

    # the state of two halves combined gives the same as all data at once
    ra = Preproc.standardize(dat[:, 1:2]; begsample=1, endsample=2)
    rb = Preproc.standardize(dat; begsample=3, endsample=4, state=ra[2])
    @test rb[2].s ≈ r[2].s && rb[2].ss ≈ r[2].ss && rb[2].n == r[2].n
    @test rb[1] ≈ r[1]
    # the state as it arrives from MATLAB, where it is a structure
    st = Dict{String,Any}("s" => ra[2].s, "ss" => ra[2].ss, "n" => ra[2].n)
    @test Preproc.standardize(dat; begsample=3, endsample=4, state=st)[1] ≈ r[1]

    # non-finite samples are ignored for the estimate, but retained
    dn = copy(dat); dn[1, 2] = NaN
    rn = Preproc.standardize(dn)
    @test isnan(rn[1][1, 2]) && rn[2].n == [3.0, 4.0]
    @test Preproc.standardize(Float32.(dat))[1] isa Matrix{Float32}
end

@testset "rereference" begin
    dat = [1.0 2.0 3.0; 3.0 4.0 5.0; 5.0 6.0 7.0]
    r = Preproc.rereference(dat; refchan=1:3)
    @test r[2] ≈ [3.0 4.0 5.0]
    @test r[1] ≈ dat .- [3.0 4.0 5.0]
    @test Preproc.rereference(dat; refchan=1)[1] ≈ dat .- dat[1:1, :]
    @test Preproc.rereference(dat; refchan=[1.0 2.0], method="median")[2] ≈ [2.0 3.0 4.0]
    @test Preproc.rereference(dat; refchan=[1, 2, 3], method="median")[2] ≈ [3.0 4.0 5.0]

    # NaNs spread to all channels, unless handlenan is true
    dn = copy(dat); dn[2, 2] = NaN
    @test all(isnan, Preproc.rereference(dn; refchan=1:3)[1][:, 2])
    rh = Preproc.rereference(dn; refchan=1:3, method="avg", handlenan=true)
    @test rh[2][2] ≈ 4.0 && !any(isnan, rh[1][[1, 3], :])
    @test_throws ArgumentError Preproc.rereference(dn; refchan=1:3, method="rest", handlenan=true, leadfield=ones(3, 4))
    @test_throws ArgumentError Preproc.rereference(dat; refchan=1:3, method="foo")

    # REST gives one output, and keeps only the reference channels
    G = reshape(sin.(1:3*20), 3, 20)
    rr = Preproc.rereference(dat; refchan=1:3, method="rest", handlenan=false, leadfield=G)
    @test length(rr) == 1 && size(rr[1]) == (3, 3)
    @test_throws ArgumentError Preproc.rereference(dat; refchan=1:3, method="rest")
end

@testset "padding" begin
    dat = [1.0 2.0 3.0 4.0 5.0 6.0; 6.0 5.0 4.0 3.0 2.0 1.0]
    pad(t, a) = Preproc.padding(dat, t, a)
    pad(t, a, b) = Preproc.padding(dat, t, a; postpadlength=b)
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
    @test Preproc.padding(Float32.(dat), "mean", 1) isa Matrix{Float32}
    @test Preproc.padding(round.(Int32, dat), "mean", 1) isa Matrix{Int32}
end

@testset "medfilt1 and medianfilter" begin
    x = [1.0 5.0 2.0 8.0 3.0 9.0 4.0]
    @test Preproc.medfilt1(x, 1) == x
    @test Preproc.medfilt1(x, 3) == [1.0 2.0 5.0 3.0 8.0 4.0 4.0]  # zero padded ends
    @test Preproc.medfilt1(x, 2)[1, 2] == 3.0                       # median of x[1:2]
    @test isnan(Preproc.medfilt1([1.0 NaN 3.0 4.0 5.0], 3)[1, 1])
    @test Preproc.medfilt1(Float32.(x), 3) isa Matrix{Float32}
    @test Preproc.medianfilter(x, 3) == Preproc.padding(
        Preproc.medfilt1(Preproc.padding(x, "localmean", 2), 3), "remove", 2)
    @test Preproc.medianfilter(x, 1) == x
end

@testset "slidingrange" begin
    x = [1.0 5.0 2.0 8.0 3.0]
    @test Preproc.slidingrange(x, 1) == zeros(1, 5)
    @test Preproc.slidingrange(x, 3) == [4.0 4.0 6.0 6.0 5.0]
    @test Preproc.slidingrange(x, 3; normalize=true) ≈ [4.0 4.0 6.0 6.0 5.0] ./ sqrt(3)
    @test Preproc.slidingrange(Float32.(x), 3) isa Matrix{Float64}
    r = Preproc.slidingrange([1.0 NaN 3.0 4.0 5.0], 3)
    @test r == [0.0 2.0 1.0 2.0 1.0]
    @test isnan(Preproc.slidingrange([NaN NaN NaN], 3)[1, 1])
    @test_throws ArgumentError Preproc.slidingrange(x, 4)
end

@testset "smooth" begin
    x = reshape(collect(1.0:20.0), 1, :)
    @test Preproc.smooth(x, 1) == x
    s = Preproc.smooth(x, 3)
    @test s[2:end-1] ≈ x[2:end-1]                    # a line is not changed by a symmetric kernel
    @test size(s) == size(x)
    @test Preproc.smooth(x, [1, 1, 1]) ≈ s
    @test Preproc.smooth(Float32.(x), 3) isa Matrix{Float32}
    c = Preproc.smooth(ones(2, 30), 5)
    @test c ≈ ones(2, 30)
end

@testset "vector and scalar input" begin
    # Mex.jl passes a MATLAB row vector as a 1xN Matrix, a column vector as a Vector, a scalar as a number
    row = [1.0 -2.0 3.0 -4.0 5.0]
    col = [1.0, -2.0, 3.0]
    @test Preproc.rectify(-0.75) == 0.75
    @test Preproc.rectify(col) == abs.(col)
    @test Preproc.rectify(row) == abs.(row)
    padf = x -> Preproc.padding(x, "mean", 2)   # adds 2 samples at both ends
    for f in (x -> Preproc.derivative(x; order=1),
              x -> Preproc.detrend(x),
              x -> Preproc.baselinecorrect(x),
              x -> Preproc.polyremoval(x, 1),
              x -> Preproc.standardize(x),
              x -> Preproc.medianfilter(x, 3),
              x -> Preproc.slidingrange(x, 3),
              x -> Preproc.smooth(x, 3),
              padf)
        for x in (row, col, -0.75)
            r = f(x)
            r = r isa Vector{Any} ? r[1] : r
            @test r isa AbstractMatrix
            sz = size(Preproc._mat(x))
            @test size(r) == (f === padf ? (sz[1], sz[2] + 4) : sz)
        end
    end
    # a column vector is N channels of one sample, the same as the Nx1 matrix
    @test Preproc.derivative(col) == Preproc.derivative(reshape(col, :, 1))
    # like MATLAB's gradient(), which differentiates a column vector along its first dimension
    @test Preproc.derivative(col) == reshape([-3.0, 1.0, 5.0], 3, 1)
    @test Preproc.baselinecorrect(col)[1] == zeros(3, 1)
    @test Preproc.rereference(col; refchan=1:3, method="avg", handlenan=false)[1] ≈ reshape(col .- sum(col)/3, 3, 1) # col .- sum(col)/3
end

@testset "signal helpers" begin
    @test Preproc._round(2.5) == 3 && Preproc._round(-2.5) == -3
    @test Preproc._rat(1000 / 300) == (10, 3)
    @test Preproc._rat(4.0) == (4, 1)
    @test Preproc._rat(0.75) == (3, 4)
    @test Preproc._nearest([1.0, 2.0, 3.0], 2.5) == 2       # a tie goes to the smaller
    @test Preproc._nearest([1.0, 2.0, 3.0], 10.0) == 3
    @test Preproc._nearest([1.0, 2.0, 3.0], -10.0) == 1
    @test Preproc._nearest([3.0, 1.0, 2.0], 2.9) == 1       # unsorted
    @test Preproc._nanmean_rows([1.0 NaN 3.0; NaN NaN NaN])[1] == 2.0
    @test isnan(Preproc._nanmean_rows([NaN NaN])[1])
    # the two forms of the Kaiser window are the same
    @test Preproc._kaiser(21, 5.0, "matlab") ≈ Preproc._kaiser(21, 5.0, "compat")
    @test Preproc._kaiser(20, 5.0, "matlab") ≈ Preproc._kaiser(20, 5.0, "compat")
    # firls without a transition band is the truncated ideal lowpass filter
    h = Preproc._firls(20, [0, 0.2, 0.2, 1], [1, 1, 0, 0])
    @test h ≈ [0.2 * (k == 0 ? 1.0 : sin(0.2pi * k) / (0.2pi * k)) for k in -10:10] atol=1e-12
    # the toolbox version gives the same, and also makes odd orders (type II)
    @test Preproc._firls_toolbox(20, [0, 0.2, 0.2, 1], [1, 1, 0, 0]) ≈ h atol=1e-12
    @test Preproc._firls_toolbox(20, [0, 0.15, 0.25, 1], [1, 1, 0, 0]) ≈ Preproc._firls(20, [0, 0.15, 0.25, 1], [1, 1, 0, 0]) atol=1e-12
    h2 = Preproc._firls_toolbox(21, [0, 0.2, 0.2, 1], [1, 1, 0, 0])
    @test length(h2) == 22 && h2 ≈ reverse(h2)
    @test h2 ≈ [0.2 * sin(0.2pi * (k - 10.5)) / (0.2pi * (k - 10.5)) for k in 0:21] atol=1e-12
    # filter with a FIR filter is a convolution
    x = randn(50)
    @test Preproc._filter([0.5, 0.5], [1.0], x, [0.0]) ≈ 0.5 .* (x .+ [0; x[1:end-1]])
    # NaN: a scalar a (FIR) affects only length(b) samples, as MATLAB; a padded a spreads it
    xn = collect(1.0:200); xn[50] = NaN
    @test findall(isnan, Preproc._filter(fill(0.1, 21), [1.0], xn, zeros(20))) == collect(50:70)
    @test count(isnan, Preproc._filter(fill(0.1, 21), [1.0, 0, 0, 0], xn, zeros(20))) == 151
    # filtfilt of a constant signal is the constant times the squared DC gain, which for
    # an even-order Chebyshev filter is at the bottom of the passband ripple
    b, a = Preproc._cheby1(4, 0.05, 0.3)
    g = sum(b) / sum(a)
    @test g ≈ 10^(-0.05 / 20)
    for v in ("matlab", "compat")
        @test Preproc._filtfilt(b, a, fill(2.0, 100), v) ≈ fill(2 * g^2, 100)
    end
    # the full spectrum of real data is exactly conjugate symmetric
    for n in (8, 9)
        x = randn(2, n)
        X = Preproc._fft_real(x, 2)
        @test X ≈ Preproc.FFTW.fft(x, 2)
        @test Preproc._fft_real(permutedims(x), 1) == permutedims(X)
        @test all(X[:, k] == conj(X[:, mod(n - k + 1, n) + 1]) for k in 1:n)
    end
end

@testset "hilbert" begin
    t = (0:999) ./ 1000
    x = reshape(cos.(2pi * 5 .* t), 1, :)                    # whole periods
    @test Preproc.hilbert(x) ≈ ones(1, 1000)
    @test Preproc.hilbert(x; option="imag") ≈ reshape(sin.(2pi * 5 .* t), 1, :) atol=1e-12
    @test Preproc.hilbert(x; option="complex") ≈ reshape(cis.(2pi * 5 .* t), 1, :)
    @test Preproc.hilbert(x; option="complex") isa Matrix{ComplexF64}
    @test Preproc.hilbert(x; option="unwrap_angle") ≈ reshape(2pi * 5 .* t, 1, :) atol=1e-10
    @test Preproc.hilbert(x; option="yes") == Preproc.hilbert(x; option="abs")
    @test Preproc.hilbert(Float32.(x)) isa Matrix{Float32}
    @test_throws ArgumentError Preproc.hilbert(x; option="foo")
    # a channel with a NaN becomes all NaN, unless handlenan
    y = [x; x]
    y[2, 100] = NaN
    @test all(isnan, Preproc.hilbert(y)[2, :])
    r = Preproc.hilbert(y; option="abs", handlenan=true, padnan=0)
    @test isnan(r[2, 100]) && count(isnan, r) == 1
    r = Preproc.hilbert(y; option="abs", handlenan=true, padnan=4)
    @test findall(isnan, r[2, :]) == 98:101                  # convn(..., ones(1,4), 'same')
end

@testset "denoise" begin
    ref = randn(2, 500)
    dat = [2 .* ref[1:1, :] .- ref[2:2, :]; 0.5 .* ref[2:2, :]] .+ 3
    r = Preproc.denoise(dat, ref)
    @test r isa Vector{Any} && length(r) == 2
    @test r[2] ≈ [2 -1; 0 0.5] atol=1e-12
    @test r[1] ≈ dat .- r[2] * (ref .- mean(ref, dims = 2))
    @test std(r[1][1, :]) < 1e-10
    rh = Preproc.denoise(dat, ref; hilbertflag=true)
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
        r = Preproc.dftfilter(dat, Fs, 50.0; dftreplace=method, dftbandwidth=1.0, dftneighbourwidth=2.0)
        @test size(r) == size(dat)
        @test maximum(abs, r .- s) < 0.5
    end
    # the zero method removes a pure sine on whole periods exactly, and keeps the mean
    @test Preproc.dftfilter(line .+ 3, Fs, 50.0) ≈ fill(3.0, 1, 2000)
    # several frequencies at once
    l3 = line .+ reshape(0.5 .* sin.(2pi * 100 .* t .+ 0.2), 1, :)
    @test Preproc.dftfilter(l3, Fs, [50.0, 100.0]) ≈ zeros(1, 2000) atol=1e-10
    # the default bandwidths have three values, which are truncated
    @test size(Preproc.dftfilter(dat, Fs, 50.0; dftreplace="neighbour_fft")) == size(dat)
    # the default line frequency is 50 Hz
    @test Preproc.dftfilter(dat, Fs) == Preproc.dftfilter(dat, Fs, 50.0)
    @test Preproc.dftfilter(dat, Fs, zeros(0, 0)) == Preproc.dftfilter(dat, Fs, 50.0)
    @test_throws ArgumentError Preproc.dftfilter(dat[:, 1:1999], Fs, 50.0; dftreplace="neighbour_fft", dftbandwidth=1.0, dftneighbourwidth=2.0)
    @test_throws ArgumentError Preproc.dftfilter(dat, Fs, 50.0; dftreplace="foo")
    @test Preproc.dftfilter(Float32.(dat), Fs, 50.0) isa Matrix{Float32}
end

@testset "resample" begin
    dat = randn(3, 1000)
    for v in ("matlab", "compat")
        r = Preproc.resample(dat, 1000, 250, "downsample"; variants=v)
        @test r[1] == dat[:, 1:4:end] && r[2] == reshape(collect(1.0:4:1000), 1, :) && r[3] == 250
        r = Preproc.resample(dat, 1000, 300, "resample"; variants=v)
        @test size(r[1]) == (3, 300) && size(r[2]) == (1, 300) && r[3] ≈ 300
        @test size(Preproc.resample(dat, 1000, 250, "decimate"; variants=Dict("filtfilt" => v))[1]) == (3, 250)
    end
    # a slow signal is retained by all methods with an anti-aliasing filter
    t = (0:999) ./ 1000
    slow = reshape(sin.(2pi * 3 .* t), 1, :)
    for m in ("resample", "decimate", "fft")
        r = Preproc.resample(slow, 1000, 250, m)
        n = size(r[1], 2)
        off = m == "decimate" ? 3 / 1000 : 0.0         # decimate keeps samples 4:4:1000
        fs  = m == "fft" ? n : 250                     # fft: n samples span the same period
        ref = reshape(sin.(2pi * 3 .* ((0:n-1) ./ fs .+ off)), 1, :)
        @test maximum(abs, (r[1] .- ref)[:, 20:end-20]) < 0.02
    end
    # the fft method gives real output for real input
    @test Preproc.resample(dat, 1000, 250, "fft")[1] isa Matrix{Float64}
    @test Preproc.resample(dat, 1000, 1500, "fft")[1] isa Matrix{Float64}
    # NaN channels
    d = copy(dat); d[2, 10] = NaN
    r = Preproc.resample(d, 1000, 250, "resample")[1]
    @test all(isnan, r[2, :]) && !any(isnan, r[[1, 3], :])
    # the same sampling rate
    @test Preproc.resample(dat, 1000, 1000, "resample")[1] == dat
    @test Preproc.resample(Float32.(dat), 1000, 250, "resample")[1] isa Matrix{Float32}
    @test_throws ArgumentError Preproc.resample(dat, 1000, 250, "foo")
    @test_throws ArgumentError Preproc.resample(dat, 1000, 250, "resample"; variants="foo")
end

@testset "mexcall" begin
    P = Preproc
    @test FieldTrip.mexcall("Preproc", "rectify", Any[[-1.0 2.0]]) == Any[true, [1.0 2.0], Any[]]
    @test FieldTrip.mexcall("Preproc", "rectify", Any[[-1.0 2.0]], Any[]) == Any[true, [1.0 2.0], Any[]]
    r = FieldTrip.mexcall("Preproc", "hilbert", Any[[1.0 2.0]], Any["option" "foo"])
    @test r[1] == false && occursin("incorrect specification", r[2])
    @test FieldTrip.mexcall("Preproc", "nonexistent", Any[1.0])[1] == false
    # only the functions of the submodules can be called
    r = FieldTrip.mexcall("Shared", "_mat", Any[1.0])
    @test r[1] == false && occursin("unknown FieldTrip module Shared", r[2])
    # unknown options give an informative error
    r = FieldTrip.mexcall("Preproc", "hilbert", Any[[1.0 2.0]], Any["foo" 1.0 "bar" 2.0])
    @test r[1] == false && occursin("unsupported options for hilbert: foo, bar", r[2])
    # an empty value means the default, as with ft_getopt
    @test FieldTrip.mexcall("Preproc", "hilbert", Any[[1.0 2.0]], Any["option", zeros(0, 0)])[2] == P.hilbert([1.0 2.0])
    @test FieldTrip.mexcall("Preproc", "polyremoval", Any[[1.0 2.0 4.0], 1.0], Any["begsample", zeros(0, 0), "flag", "no"])[2][1] ≈
          P.polyremoval([1.0 2.0 4.0], 1; flag=false)[1]
    # a required argument that is empty
    r = FieldTrip.mexcall("Preproc", "polyremoval", Any[[1.0 2.0], zeros(0, 0)])
    @test r[1] == false && occursin("the order of the polynomial should be specified", r[2])
    # warnings are returned as identifier and message pairs, also with an error
    r = FieldTrip.mexcall("Preproc", "derivative", Any[[1.0 NaN 3.0]])
    @test r[1] && r[3] == Any[Any["FieldTrip:dataContainsNaN", "data contains NaN values"]]
    r = FieldTrip.mexcall("Preproc", "polyremoval", Any[[1.0 NaN 3.0], 1.5])
    @test !r[1] && length(r[3]) == 1
    @test FieldTrip.mexcall("Preproc", "derivative", Any[[1.0 2.0 3.0]])[3] == Any[]
    # a structure arrives as a Dict, and a named tuple goes back as a structure
    r = FieldTrip.mexcall("Preproc", "standardize", Any[[1.0 2.0 3.0]], Any["state" Dict{String,Any}("s" => 0.0, "ss" => 0.0, "n" => 0.0)])
    @test r[1] && r[2][2] isa NamedTuple
end

@testset "filter design helpers" begin
    P = Preproc
    @test P._poly([1.0, 2.0]) ≈ [1, -3, 2]
    @test P._poly([1im, -1im]) isa Vector{Float64}
    @test sort(real.(P._roots([1.0, -3.0, 2.0]))) ≈ [1, 2]
    @test sum(abs.(P._roots([1.0, -1.0, 0.0])) .== 0) == 1      # a trailing zero is a root at zero
    f = P._colon(0.0, 0.001, 1.0)
    @test length(f) == 1001 && f[1] == 0 && f[end] == 1 && f[501] == 0.5
    @test P._hamming(11) ≈ P._windows("hamming", 11)
    @test P._hamming(10) ≈ P._windows("hamming", 10)
    @test P._interp1([0.0, 1.0, 2.0], [0.0, 10.0, 0.0], [0.5, 1.0, 1.5, 3.0])[1:3] == [5.0, 10.0, 5.0]
    # butter(2, 0.5): b = [1 2 1]*0.2929, a = [1 0 0.1716]
    for v in ("matlab", "compat")
        b, a = P._butter(2, [0.5], "low", v)
        @test b ≈ [1, 2, 1] .* (1 / (2 + sqrt(2))) atol=1e-12
        @test a ≈ [1, 0, 3 - 2sqrt(2)] atol=1e-12
    end
    # both variants of butter give the same design
    for (Wn, t) in (([0.1], "low"), ([0.1], "high"), ([0.02, 0.3], "bandpass"), ([0.2, 0.3], "stop"))
        b1, a1 = P._butter(4, Wn, t, "matlab")
        b2, a2 = P._butter(4, Wn, t, "compat")
        @test b1 ≈ b2 rtol=1e-10
        @test a1 ≈ a2 rtol=1e-10
    end
    # windowed sinc: symmetric, unit gain at DC for a lowpass, zero for a highpass
    w = P._windows("hamming", 101)
    b = P._firws(100, [0.2], "low", w)
    @test b ≈ reverse(b) && sum(b) ≈ 1
    @test abs(sum(P._firws(100, [0.2], "high", w))) < 1e-12
    @test P._firwsord("hamming", 1000.0, 2.0, NaN) == (1650, 0.0022)
    @test P._invfirwsord("hamming", 1000.0, 1650, NaN)[1] ≈ 2.0
    @test P._kaiserbeta(0.001) ≈ 0.1102 * (60 - 8.7)
    @test P._fir_df([1.0, 35.0], 1000.0) == (2.0, 2.0)
    # fir1: unit gain at DC (lowpass) and at the centre of the band (bandpass)
    warn = Tuple{String,String}[]
    for v in ("matlab", "compat")
        @test sum(P._fir1(30, [0.2], "low", v, warn)) ≈ 1
        @test length(P._fir1(31, [0.2], "high", v, warn)) == 33          # incremented to an even order
    end
    @test length(warn) == 2
    # fftfilt is the same as filter
    x = randn(2, 300)
    @test P._fftfilt_rows(b, x) ≈ P._filter_rows(b, [1.0], x)
    # the minimum-phase version has (nearly) the same magnitude response
    bm = P._minphaserceps(b)
    H(c) = abs.(P.FFTW.fft(vcat(c, zeros(1024 - length(c)))))
    @test maximum(abs.(H(bm) .- H(b))) < 1e-3
end

@testset "lowpass, highpass, bandpass and bandstop filters" begin
    P = Preproc
    V = Dict{String,Any}("butter" => "matlab", "fir1" => "matlab", "filtfilt" => "matlab", "firls" => "matlab")
    Fs = 1000.0
    t = (0:1999) ./ Fs
    slow = reshape(sin.(2pi * 5 .* t), 1, :)
    fast = reshape(sin.(2pi * 200 .* t), 1, :)
    x = slow .+ fast .+ 3
    mid = 300:1700
    for (type, dir) in (("but", "twopass"), ("firws", "onepass-zerophase"), ("fir", "twopass"), ("firls", "twopass"), ("brickwall", "twopass"))
        tol = type == "firls" ? 0.15 : 0.01        # firls (as in NUTMEG) has a large ripple
        r = P.lowpassfilter(x, Fs, 50.0; type, dir, variants=V)
        @test maximum(abs.(r[1] .- slow .- 3)[mid]) < tol
        r = P.highpassfilter(x, Fs, 50.0; type, dir, variants=V)
        @test maximum(abs.(r[1] .- fast)[mid]) < tol                  # the mean is removed
        r = P.bandpassfilter(x, Fs, [100.0, 300.0]; type, dir, variants=V)
        @test maximum(abs.(r[1] .- fast)[mid]) < tol
        r = P.bandstopfilter(x, Fs, [100.0, 300.0]; type, dir, variants=V)
        @test maximum(abs.(r[1] .- slow .- 3)[mid]) < tol
        @test length(r) == (type == "brickwall" ? 1 : 3)                 # brickwall has no B, A
    end
    # all directions
    for dir in ("onepass", "onepass-reverse", "twopass", "twopass-reverse", "twopass-average",
                "onepass-zerophase", "onepass-reverse-zerophase", "onepass-minphase")
        r = P.lowpassfilter(x, Fs, 50.0; type="firws", dir, variants=V)
        @test size(r[1]) == size(x)
    end
    # usefftfilt gives the same result
    r1 = P.lowpassfilter(x, Fs, 50.0; type="firws", dir="onepass-zerophase", variants=V)
    r2 = P.lowpassfilter(x, Fs, 50.0; type="firws", dir="onepass-zerophase", usefftfilt=true, variants=V)
    @test r1[1] ≈ r2[1]
    # an IIR filter cannot be used for zero-phase onepass filtering
    @test_throws ArgumentError P.lowpassfilter(x, Fs, 50.0; type="but", dir="onepass-zerophase", variants=V)
    # warnings are given with _warn
    r, w = collectwarnings(() -> P.lowpassfilter(x, Fs, 50.0; order=100.0, type="firws", dir="onepass-zerophase", df=5.0, variants=V))
    @test w[1][1] == "firws:dfOverridesN"
    @test size(r[2], 1) == 1 && r[3] == ones(1, 1)
    # the defaults of the options, which are resolved in Julia
    @test P.lowpassfilter(x, Fs, 50.0; type="firws")[1] == P.lowpassfilter(x, Fs, 50.0; type="firws", dir="onepass-zerophase")[1]
    @test P.lowpassfilter(x, Fs, 50.0)[1] == P.lowpassfilter(x, Fs, 50.0; order=6, type="but", dir="twopass", variants=V)[1]
    @test P.lowpassfilter(x, Fs, 50.0; type="but", usefftfilt="no")[1] == P.lowpassfilter(x, Fs, 50.0)[1]
    @test_throws ArgumentError P.lowpassfilter(x, Fs, 50.0; plotfiltresp="yes")
    # an unstable Butterworth filter, and the instabilityfix
    @test_throws ArgumentError P.bandpassfilter(x, Fs, [0.5, 1.0]; order=8.0, type="but", dir="twopass", variants=V)
    r, w = collectwarnings(() -> P.bandpassfilter(x, Fs, [0.5, 1.0]; order=8.0, type="but", dir="twopass", instabilityfix="reduce", variants=V))
    @test size(r[1]) == size(x) && occursin("reducing", w[1][2])
    r, w = collectwarnings(() -> P.bandpassfilter(x, Fs, [0.5, 1.0]; order=8.0, type="but", dir="twopass", instabilityfix="split", variants=V))
    @test size(r[1]) == size(x) && occursin("splitting", w[1][2])
    # single precision
    @test P.lowpassfilter(Float32.(x), Fs, 50.0; type="but", dir="twopass", variants=V)[1] isa Matrix{Float32}
    @test_throws ArgumentError P.lowpassfilter(x, Fs, 50.0; type="foo", dir="twopass", variants=V)
end

@testset "complex data" begin
    zc = complex.(randn(2, 100), randn(2, 100))
    for (f, args) in ((derivative, ()), (polyremoval, (1,)), (detrend, ()), (baselinecorrect, ()),
                      (standardize, ()), (rereference, ()), (medfilt1, (3,)),
                      (medianfilter, (3,)), (slidingrange, (3,)), (smooth, (3,)), (hilbert, ()),
                      (denoise, (randn(1, 100),)), (dftfilter, (1000,)), (resample, (1000, 500, "resample")),
                      (lowpassfilter, (1000, 35)), (highpassfilter, (1000, 1)), (bandpassfilter, (1000, [1, 35])),
                      (bandstopfilter, (1000, [48, 52])))
        err = try f(zc, args...); nothing catch e; e end
        @test err isa ArgumentError && occursin("complex-valued data is not supported", err.msg)
    end
    @test_throws ArgumentError denoise(randn(2, 100), complex.(randn(1, 100), 1.0))
    @test rectify(zc) == abs.(zc)
    # padding accepts complex data
    @test padding(zc, "remove", 2) == zc[:, 3:end-2]
    @test padding(zc, "zero", 2) == hcat(zeros(2, 2), zc, zeros(2, 2))
    @test padding(ComplexF32.(zc), "mirror", 3) isa Matrix{ComplexF32}
    @test all(isnan, padding(zc, "nan", 1)[:, 1])
    @test padding(zc, "mean", 1)[:, 1] ≈ sum(zc, dims=2) ./ 100
    @test padding(1.0 + 2im, "edge", 1) == fill(1.0 + 2im, 1, 3)
end

@testset "stress test findings" begin
    # downsample with upsampling: the factor is 0, which gives no samples, as in MATLAB
    out = resample(randn(3, 20), 250, 1500, "downsample")
    @test size(out[1]) == (3, 0)
    # per-channel NaN in single data: beta is double, as in MATLAB
    x = randn(Float32, 3, 50); x[2, 10] = NaN
    r = polyremoval(x, 1)
    @test eltype(r[1]) == Float32 && eltype(r[2]) == Float64
    @test eltype(polyremoval(randn(Float32, 3, 50), 1)[2]) == Float32
    # integer data with the median reference stays integer, rounded as MATLAB
    xi = Int16[1 -4 32767; 2 -1 32766]
    r = rereference(xi; method="median")
    @test r[2] == Int16[2 -3 32767] && eltype(r[1]) == Int16
    @test r[1] == Int16[-1 -1 0; 0 2 -1]
end

# the loops that are split over threads (outside MATLAB, see threads.jl) compute every
# element as with one thread, so the result is identical; with one Julia thread (the
# default of `julia`) this only tests the serial path, run with `julia -t 4` for the
# parallel one
@testset "threads" begin
    nt = Threads.nthreads(:default)
    @test Preproc.setthreads(nt + 1) == nt
    @test Preproc.setthreads(0) == 1
    x = randn(13, 20000)                     # enough work to be split
    fs = [() -> lowpassfilter(x, 1000, 40),
          () -> lowpassfilter(x, 1000, 40; dir = "onepass"),
          () -> bandpassfilter(x, 1000, [1, 40]; type = "fir"),
          () -> bandpassfilter(x, 1000, [1, 40]; type = "firws"),
          () -> lowpassfilter(x, 1000, 40; type = "firws", dir = "onepass"),
          () -> smooth(x, 51),
          () -> resample(x, 1000, 300, "resample"),
          () -> resample(x, 300, 1000, "resample"),
          () -> hilbert(x; option = "complex")]
    for f in fs
        Preproc.setthreads(1);  a = f()
        Preproc.setthreads(nt); b = f()
        @test isequal(a, b)
    end
    # an error in a task is rethrown as is
    if nt > 1
        @test_throws ArgumentError Preproc._parallel_ranges(nt, Preproc._MINWORK) do r
            1 in r && throw(ArgumentError("in the first range"))
        end
    end
    Preproc.setthreads(1)
end
