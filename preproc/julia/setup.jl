# Installs the dependencies of the Preproc package (once per Julia version).
# Run from a terminal:
#   julia preproc/julia/setup.jl
# This adds DSP, FFTW, Statistics and LinearAlgebra to preproc/Project.toml
# (if they are not there yet) and writes a Manifest.toml, which is ignored by git.
# The Julia tests of the package are run with:
#   julia --project=preproc/julia/preproc preproc/julia/preproc/test/runtests.jl
using Pkg
Pkg.activate(joinpath(@__DIR__, "preproc"))
Pkg.add(["DSP", "FFTW", "Statistics", "LinearAlgebra"])
Pkg.instantiate()
Pkg.precompile()
println("Preproc is ready: ", Pkg.project().path)
