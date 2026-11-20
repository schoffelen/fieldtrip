# Check the Julia side of the toolchain for the FieldTrip preproc Julia backend.
# Usage: julia check_toolchain.jl

using Pkg

println("Julia version : ", VERSION)
println("Architecture  : ", Sys.ARCH, " (", Sys.KERNEL, ")")
println("Active project: ", Base.active_project())
println()

for name in ("MATLAB", "Mex", "FFTW", "DSP")
    try
        Base.require(Main, Symbol(name))
        ver = get(Pkg.dependencies(), Base.identify_package(name).uuid, nothing)
        println(rpad(name, 8), ": OK", ver === nothing ? "" : "  (v$(ver.version))")
    catch err
        println(rpad(name, 8), ": FAILED to load")
        println("          ", first(split(sprint(showerror, err), '\n')))
    end
end

println()
println("Sanity check: sum(1:10) = ", sum(1:10))
