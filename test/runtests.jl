using Test
using LinearAlgebra
using MPI
using MUMPS
using MUMPS: get_sol!
using SparseArrays

@info("MUMPS_INSTALLATION: $(MUMPS.MUMPS_INSTALLATION)")

# include test utilities to obtain quiet ICNTL settings
include("test_utils.jl")

include("get_div_grad.jl")
root = 0

# Run the distributed-matrix tests on several ranks, so that entries are assembled across processes.
@testset "distributed matrix (2 MPI ranks): " begin
  script = joinpath(@__DIR__, "mpi_distributed.jl")
  cmd = `$(MPI.mpiexec()) -n 2 $(Base.julia_cmd()) --startup-file=no $script`
  @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
end

# Initialize MPI.
MPI.Init()
comm = MPI.COMM_WORLD

@testset "float: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test_float.jl")
    end
  end
end
@testset "test: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test.jl")
    end
  end
end
@testset "float complex: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test_float_complex.jl")
    end
  end
end
@testset " complex: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test_complex.jl")
    end
  end
end
@testset "mixed: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test_mixed.jl")
    end
  end
end
@testset "save: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test_save.jl")
    end
  end
end
@testset "user permutation: " begin
  redirect_stdout(devnull) do
    redirect_stderr(devnull) do
      include("mumps_test_user_perm.jl")
    end
  end
end
@testset "user permutation: " begin
  include("mumps_test_user_perm.jl")
end
@testset "control parameters: " begin
  include("mumps_test_icntl.jl")
end
@testset "ScaLAPACK: " begin
  include("mumps_test_scalapack.jl")
end
@testset "distributed matrix: " begin
  include("mumps_test_distributed.jl")
end

MPI.Barrier(comm)
MPI.Finalize()
