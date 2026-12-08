"""
    FieldTrip.Shared

Helpers that the submodules of `FieldTrip` share: conversion of the arguments that
arrive from MATLAB, option handling as with `ft_getopt` and `istrue`, warnings that are
returned to MATLAB, and the number of threads. All names are exported to the submodules,
which use them with `using ..Shared`; they are not part of the user interface.
"""
module Shared

using FFTW
using LinearAlgebra

export DataIn, _int, _floattype, _restore, _pinv, _nocomplex, _mat,
       _WARNINGS, _COLLECT, _warn, _nanwarning,
       _isempty, _default, _istrue, _scalar, _vector, _transpose,
       setthreads, _nthreads, _rows, _parallel_ranges, _MINWORK

include("util.jl")
include("threads.jl")

end # module
