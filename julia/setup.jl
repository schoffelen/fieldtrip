# Installs the dependencies of the Julia package FieldTrip (once per Julia version).
# Run from a terminal, in the fieldtrip folder:
#   julia julia/setup.jl
# This adds DSP, FFTW, Statistics and LinearAlgebra to FieldTrip/Project.toml
# (if they are not there yet) and writes a Manifest.toml, which is ignored by git.
# The Julia tests of the package are run with:
#   julia --project=julia/FieldTrip julia/FieldTrip/test/runtests.jl
using Pkg
Pkg.activate(joinpath(@__DIR__, "FieldTrip"))
Pkg.add(["DSP", "FFTW", "Statistics", "LinearAlgebra"])
Pkg.instantiate()
Pkg.precompile()
println("FieldTrip is ready: ", Pkg.project().path)
