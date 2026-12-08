# Multithreading
#
# The number of threads is set with `setthreads`, which `ft_julia_call` calls with
# maxNumCompThreads of MATLAB. BLAS has its own threads and uses that number. The loops
# over channels or samples that are split over Julia threads (and FFTW, which uses Julia
# threads) use at most the number of Julia threads, which is fixed when Julia starts
# (JULIA_NUM_THREADS). They compute every output element in the same way as with one
# thread, so the result does not depend on the number of threads.
#
# In MATLAB, Julia runs with one thread: Mex.jl starts Julia without its signal handlers,
# which the garbage collector needs to stop other threads, so MATLAB crashes when it runs
# while Julia code runs in parallel (see ft_julia_call). The parallel loops are for Julia
# outside MATLAB.

const _NTHREADS = Ref(0)   # 0 until setthreads is called, which means all Julia threads

"""
    setthreads(n)

Sets the number of threads of BLAS to `n`, and the number of threads that the functions
of FieldTrip and FFTW use to `n`, at most the number of Julia threads. Returns the latter.
"""
function setthreads(n::Integer)
    n = max(Int(n), 1)
    if n != _NBLAS[]
        _NBLAS[] = n
        LinearAlgebra.BLAS.set_num_threads(n)
    end
    nt = min(n, Threads.nthreads(:default))
    if nt != _NTHREADS[]
        _NTHREADS[] = nt
        FFTW.set_num_threads(nt)
    end
    return nt
end
const _NBLAS = Ref(0)

# the number of threads for the parallel loops: as set by setthreads, or all Julia threads
# if it has not been called (Julia outside MATLAB, e.g. started with julia -t 4)
_nthreads() = _NTHREADS[] == 0 ? Threads.nthreads(:default) : min(_NTHREADS[], Threads.nthreads(:default))

# the rows r of x, without a copy if these are all rows
_rows(x::AbstractMatrix, r::UnitRange{Int}) = r == axes(x, 1) ? x : x[r, :]

# below this amount of work (in multiply-adds) a loop is not split over threads, since
# starting the tasks costs about 10 microseconds
const _MINWORK = 1 << 17

# f(r) for consecutive ranges r that together are 1:n, in parallel if there is enough
# work (in multiply-adds, for all of 1:n); f must write to disjoint parts of the output.
# An error in a task is rethrown as is, not as a TaskFailedException.
function _parallel_ranges(f, n::Int, work::Real)
    nt = min(_nthreads(), n)
    if nt <= 1 || work < _MINWORK
        f(1:n)
        return nothing
    end
    bounds = round.(Int, range(0, n, length = nt + 1))
    tasks = [Threads.@spawn f($(bounds[t] + 1):$(bounds[t+1])) for t in 1:nt]
    err = nothing
    for t in tasks
        try
            wait(t)
        catch e
            if err === nothing
                err = e isa TaskFailedException ? t.result : e
            end
        end
    end
    err === nothing || throw(err)
    return nothing
end
