# The unit tests of the Julia package FieldTrip, run with
#   julia --project=julia/FieldTrip julia/FieldTrip/test/runtests.jl
# (with -t 4 to test the parallel loops as well)

using Test
using FieldTrip

include("preproc.jl")
include("specest.jl")
