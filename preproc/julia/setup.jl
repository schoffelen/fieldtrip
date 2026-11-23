# Installs the dependencies of the FieldTripPreproc package (once per Julia version).
# Run from a terminal:
#   julia preproc/julia/setup.jl
# This adds DSP, FFTW, Statistics and LinearAlgebra to FieldTripPreproc/Project.toml
# (if they are not there yet) and writes a Manifest.toml, which is ignored by git.
# The Julia tests of the package are run with:
#   julia --project=preproc/julia/FieldTripPreproc preproc/julia/FieldTripPreproc/test/runtests.jl
using Pkg
Pkg.activate(joinpath(@__DIR__, "FieldTripPreproc"))
Pkg.add(["DSP", "FFTW", "Statistics", "LinearAlgebra"])
Pkg.instantiate()
Pkg.precompile()
println("FieldTripPreproc is ready: ", Pkg.project().path)
