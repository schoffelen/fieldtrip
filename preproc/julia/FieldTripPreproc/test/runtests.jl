using Test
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
