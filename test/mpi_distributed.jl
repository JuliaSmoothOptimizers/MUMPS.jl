# Entry point for the distributed-matrix tests on several MPI ranks.
# Launched from runtests.jl with `mpiexec -n 2`.
using Test
using LinearAlgebra
using MPI
using MUMPS
using SparseArrays

include("get_div_grad.jl")
root = 0

MPI.Init()
comm = MPI.COMM_WORLD

include("mumps_test_distributed.jl")

MPI.Barrier(comm)
MPI.Finalize()
