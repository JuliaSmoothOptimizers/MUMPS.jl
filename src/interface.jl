# this file provides the low-level interface with the MUMPS library
# by controlling access to the pointers contained in the Mumps object.
# Many functions are unsafe and are marked as such.
# None of these functions change the JOB parameter.

"""
    invoke_mumps_unsafe!(mumps)

Call the appropriate mumps C-library, passing to it the Mumps object `mumps`.

This is a low-level function, meaning that you have complete control over what
operations are done, based on the MUMPS manual.

Be warned, a direct call can crash Julia if `mumps` is not appropriately
initialized.

See also: [`invoke_mumps!`](@ref)
"""
function invoke_mumps_unsafe! end

for (B, fname, lname, elty, subty) in (
  (Parallel, "smumps_c", libsmumpspar, Float32, Float32),
  (Parallel, "dmumps_c", libdmumpspar, Float64, Float64),
  (Parallel, "cmumps_c", libcmumpspar, ComplexF32, Float32),
  (Parallel, "zmumps_c", libzmumpspar, ComplexF64, Float64),
  (Sequential, "smumps_c", MUMPS_seq_jll.libsmumps, Float32, Float32),
  (Sequential, "dmumps_c", MUMPS_seq_jll.libdmumps, Float64, Float64),
  (Sequential, "cmumps_c", MUMPS_seq_jll.libcmumps, ComplexF32, Float32),
  (Sequential, "zmumps_c", MUMPS_seq_jll.libzmumps, ComplexF64, Float64),
)
  @eval begin
    function invoke_mumps_unsafe!(mumps::Mumps{$elty, $subty, $B})
      $(B === Parallel) ?
      (
        MPI.Initialized() ||
        throw(MUMPSException("must call MPI.Init() exactly once before calling mumps"))
      ) : nothing
      (mumps.icntl[7] == 7 && mumps.icntl[22] > 0 && $(B === Sequential)) &&
        @warn "MUMPS.jl: using the out-of-core storage (ICNTL[22] > 0), does not work well with MUMPS_seq_jll, we encourage to either deactivate or use MUMPS_jll."
      (mumps.icntl[48] == 1 && $(B === Sequential)) && set_icntl!(mumps, 48, 0) # inctl(48) is not supported in MUMPS_seq_jll
      ccall(($fname, $lname), Cvoid, (Ref{Mumps{$elty, $subty, $B}},), mumps)
      mumps.err = mumps.infog[1]
      return mumps
    end
  end
end

"""
    invoke_mumps!(mumps)

Call the appropriate mumps C-library, passing to it the Mumps object `mumps`,
but checking to make sure `mumps` has been initialized first, so that it's safe.

This is a low-level function, meaning that you have complete control over what
operations are done, based on the MUMPS manual.

Be warned, a direct call can crash Julia if `mumps` is not appropriately
initialized.

See also: [`invoke_mumps_unsafe!`](@ref)
"""
invoke_mumps!(mumps::Mumps) = is_finalized(mumps) ? mumps : invoke_mumps_unsafe!(mumps)
# function check_finalized(mumps::Mumps)
# if mumps._finalized
# throw(MUMPSException("Mumps object already finalized"))
# end
# end

"""
    set_icntl!(mumps,i,val; [displaylevel=1])

Set the integer control parameters according to ICNTL[i]=val

See also: [`display_icntl`](@ref)
"""
function set_icntl!(mumps::Mumps, i::Integer, val::Integer; displaylevel = mumps.icntl[4] - 1)
  icntl = mumps.icntl
  mumps.icntl = (icntl[1:(i - 1)]..., convert(MUMPS_INT, val), icntl[(i + 1):end]...)
  displaylevel > 0 && display_icntl(stdout, mumps.icntl, i, val)
  return mumps
end

"""
    set_cntl!(mumps,i,val; [displaylevel=1])

Set the real/complex control parameters according to CNTL[i]=val

See also: [`display_cntl`](@ref)
"""
function set_cntl!(
  mumps::Mumps{TC, TR},
  i::Integer,
  val::AbstractFloat;
  displaylevel = mumps.icntl[4] - 1,
) where {TC, TR}
  cntl = mumps.cntl
  mumps.cntl = (cntl[1:(i - 1)]..., convert(TR, val), cntl[(i + 1):end]...)
  displaylevel > 0 && display_cntl(stdout, mumps.cntl, i, val)
  return mumps
end

"""
    set_job!(mumps,job)

Set the phase to `job`. See MUMPS manual for options.
"""
function set_job!(mumps::Mumps, job::MUMPS_JOB)
  mumps.job = job
  return mumps
end

"""
    set_job!(mumps,job::Integer)

Reverse compatible version of `set_job!` that accepts an integer job code.
"""
function set_job!(mumps::Mumps, job::Integer)
  mumps.job = MUMPS_JOB(job)
  return mumps
end

"""
    set_save_dir!(mumps,dir)

set name of directory in which to store out-of-core files.
"""
function set_save_dir!(mumps, dir::String)
  length(dir) ≤ 255 ||
    throw(MUMPSException("directory name has $(length(dir)) characters, must be ≤ 255"))
  i, N = length(dir), length(mumps.save_dir)
  # repeat avoids a type inference stack overflow, from the very long tuple
  mumps.save_dir = (Cchar.(collect(dir))..., repeat([Cchar(0)], N - i)...)
  return mumps
end

"""
    set_save_prefix!(mumps,dir)

prefix for out-of-core files.
"""
function set_save_prefix!(mumps, prefix::String)
  length(prefix) ≤ 255 ||
    throw(MUMPSException("prefix name has $(length(prefix)) characters, must be ≤ 255"))
  i, N = length(prefix), length(mumps.save_prefix)
  mumps.save_prefix = (Cchar.(collect(prefix))..., repeat([Cchar(0)], N - i)...)
  return mumps
end

"""
    associate_matrix!(mumps,A; unsafe=false)

Register the square matrix `A` to a `mumps` object. It internally converts
`A` to be consistent with the ICNTL[5] setting.

If needed, it tries to convert element type of `A` to be consistent with
type of `mumps`, throwing a warning in this case.

Note that by default this function makes a copy of `A`. If you do not want to make a copy,
pass `unsafe=true`. If the type of `A` needs to be converted, this function may copy `A`
twice - to avoid this use `unsafe=true`.

When `unsafe=true` is passed, if the type of `A` is already consistent with the type of
`mumps`, then pointers to `A`'s memory are passed directly to MUMPS, so modifying `A` will
modify the matrix in `mumps`.  If `A` is not already consistent, a copy will be made when
the type is converted. Warning: A dense, symmetric matrix will always be copied when it is
converted to MUMPS's internal representation.

If ICNTL[18]=3, the matrix is distributed: each process passes a sparse matrix of the global
size that holds only its local entries. Entries found on several processes are summed.
For symmetric instances, processes must collectively supply the global upper triangle;
lower-triangular entries are ignored.

See also: [`associate_rhs!`](@ref)
"""
function associate_matrix!(
  mumps::Mumps{T},
  A::AbstractArray{TA};
  unsafe::Bool = false,
) where {T, TA}
  if !unsafe
    A = deepcopy(A)
  end
  size(A, 1) == size(A, 2) ||
    throw(MUMPSException("input matrix must be square, but it is $(size(A,1))×$(size(A,2))"))
  T == TA || (@warn "matrix with element type $TA: will attempt conversion to Mumps type $T")
  if is_matrix_assembled(mumps)
    typeof(A) <: SparseMatrixCSC ||
      (@warn "matrix is dense, but ICNTL[5]=$(mumps.icntl[5]) indicates assembled. attempting to convert matrix to sparse")
    return _associate_matrix_assembled!(mumps, convert(SparseMatrixCSC, A))
  else
    typeof(A) <: SparseMatrixCSC &&
      (@warn "matrix is sparse, but ICNTL[5]=$(mumps.icntl[5]) indicates elemental. attempting to convert matrix to dense")
    return _associate_matrix_elemental!(mumps, convert(Matrix, A))
  end
end

function _associate_matrix_assembled!(mumps::Mumps, A::SparseMatrixCSC{T}) where {T}
  if is_matrix_distributed(mumps)
    return _associate_matrix_assembled_distributed!(mumps, A)
  end
  return _associate_matrix_assembled_centralized!(mumps, A)
end

function _associate_matrix_assembled_centralized!(mumps::Mumps{T}, A::SparseMatrixCSC) where {T}
  if is_symmetric(mumps)
    I, J, V = findnz(triu(A))
  else
    I, J, V = findnz(A)
  end
  irn = convert(Vector{MUMPS_INT}, I)
  jcn = convert(Vector{MUMPS_INT}, J)
  a = convert(Vector{T}, V)
  mumps.irn, mumps.jcn, mumps.a = pointer.((irn, jcn, a))
  mumps.n = A.n
  mumps.nnz = length(V)
  mumps._irn_gc_haven = irn
  mumps._jcn_gc_haven = jcn
  mumps._a_gc_haven = a
  return mumps
end

function _associate_matrix_assembled_distributed!(mumps::Mumps{T}, A::SparseMatrixCSC) where {T}
  mumps.icntl[18] == 3 || throw(
    MUMPSException(
      "only ICNTL[18]=3 is supported for distributed matrices, but ICNTL[18]=$(mumps.icntl[18])",
    ),
  )
  if is_symmetric(mumps)
    I, J, V = findnz(triu(A))
  else
    I, J, V = findnz(A)
  end
  irn_loc = convert(Vector{MUMPS_INT}, I)
  jcn_loc = convert(Vector{MUMPS_INT}, J)
  a_loc = convert(Vector{T}, V)
  mumps.irn_loc, mumps.jcn_loc, mumps.a_loc = pointer.((irn_loc, jcn_loc, a_loc))
  mumps.n = A.n
  mumps.nnz_loc = length(V)
  # centralized and distributed entries are never used together, so they share the same havens
  mumps._irn_gc_haven = irn_loc
  mumps._jcn_gc_haven = jcn_loc
  mumps._a_gc_haven = a_loc
  return mumps
end

function _associate_matrix_elemental!(mumps::Mumps{T}, A::Matrix) where {T}
  mumps.n = size(A, 1)
  mumps.nelt = 1
  eltptr = convert.(MUMPS_INT, [1, mumps.n + 1])
  eltvar = convert.(MUMPS_INT, collect(1:(mumps.n)))
  mumps.eltptr, mumps.eltvar = pointer.(eltptr, eltvar)
  if is_symmetric(mumps)
    a_elt = convert.(T, [A[i, j] for i ∈ 1:(mumps.n) for j ∈ 1:i])
  else
    a_elt = convert(Matrix{T}, A)
  end
  mumps.a_elt = pointer(a_elt)
  mumps._eltprt_gc_haven = eltptr
  mumps._eltvar_gc_haven = eltv
  mumps._a_elt_gc_haven = a_elt
  return mumps
end

"""
    set_user_perm!(mumps, perm; unsafe=false)

Provide a user-supplied permutation vector `perm` to the `mumps` object for reordering during analysis.
This sets ICNTL[7] = 1 to indicate that a user-provided permutation should be used.

The permutation vector `perm` should be a 1-based integer vector of length `n` (the matrix dimension)
containing a permutation of the integers 1 through `n`.

If needed, it tries to convert element type of `perm` to be consistent with
MUMPS_INT type, throwing a warning in this case.

Note that by default this function makes a copy of `perm`. If you do not want to make a copy, pass
`unsafe=true`. If the type of `perm` needs to be converted, this function may copy `perm`
twice - to avoid this use `unsafe=true`.

When `unsafe=true` is passed, if the type of `perm` is already consistent with MUMPS_INT,
then pointers to `perm`'s memory are passed directly to MUMPS, so modifying `perm` will
modify the permutation in `mumps`. If `perm` is not already consistent, a copy will be made
when the type is converted.

See also: [`associate_matrix!`](@ref), [`set_icntl!`](@ref)
"""
function set_user_perm!(mumps::Mumps, perm::AbstractVector; unsafe::Bool = false)
  if !unsafe
    perm = copy(perm)
  end

  # Convert to MUMPS_INT if needed
  perm_mumps = convert(Vector{MUMPS_INT}, perm)

  # Set the permutation pointer
  mumps.perm_in = pointer(perm_mumps)

  # Store reference to prevent garbage collection
  mumps._perm_in_gc_haven = perm_mumps

  # Set ICNTL[7] = 1 to use user-supplied permutation
  set_icntl!(mumps, 7, 1; displaylevel = 0)

  return mumps
end

"""
    associate_rhs!(mumps, rhs; unsafe=false)

Register a dense or sparse RHS matrix or vector `rhs` to a `mumps` object. It internally converts
`rhs` to be consistent with the ICNTL[20] setting, and additionally allocates
`mumps.rhs` according to the ICNTL[21] setting.

If needed, it tries to convert element type of `rhs` to be consistent with
type of `mumps`, throwing a warning in this case.

Note that this function makes a copy of `rhs`. If you do not want to make a copy, pass
`unsafe=false`. If the type of `rhs` needs to be converted, this function may copy `rhs`
twice - to avoid this use `unsafe=false`.

When `unsafe=false` is passed, if the type of `rhs` is already consistent with the type of
`mumps`, then pointers to `rhs`'s memory are passed directly to MUMPS, so modifying `rhs`
will modify the rhs in `mumps`.  If `rhs` is not already consistent, a copy will be made
when the type is converted.

See also: [`associate_matrix!`](@ref)
"""
function associate_rhs!(mumps::Mumps, rhs::AbstractMatrix; unsafe::Bool = false)
  if !unsafe
    rhs = deepcopy(rhs)
  end
  if is_rhs_dense(mumps)
    return associate_rhs_dense_unsafe!(mumps, rhs)
  end
  return associate_rhs_sparse_unsafe!(mumps, rhs)
end

function associate_rhs_sparse_unsafe!(mumps::Mumps{T}, rhs::AbstractMatrix) where {T}
  rhs = convert(SparseMatrixCSC, rhs)

  mumps.nz_rhs = length(rhs.nzval)
  mumps.nrhs = size(rhs, 2)

  rhs_sparse = convert(Vector{T}, rhs.nzval)
  irhs_sparse = convert(Vector{MUMPS_INT}, rhs.rowval)
  irhs_ptr = convert(Vector{MUMPS_INT}, rhs.colptr)

  mumps.rhs_sparse = pointer(rhs_sparse)
  mumps.irhs_sparse = pointer(irhs_sparse)
  mumps.irhs_ptr = pointer(irhs_ptr)
  if is_sol_central(mumps)
    y = fill(convert(T, NaN), prod(size(rhs)))
    mumps.rhs = pointer(y)
    mumps.lrhs = size(rhs, 1)
    mumps._y_gc_haven = y
  end
  mumps._rhs_sparse_gc_haven = rhs_sparse
  mumps._irhs_sparse_gc_haven = irhs_sparse
  mumps._irhs_ptr_gc_haven = irhs_ptr
  return mumps
end

function associate_rhs_dense_unsafe!(mumps::Mumps{T}, rhs::AbstractMatrix) where {T}
  y = convert(Matrix{T}, rhs)
  mumps.rhs = pointer(y)
  mumps.lrhs = size(rhs, 1)
  mumps.nrhs = size(rhs, 2)
  mumps._y_gc_haven = vec(y)
  return mumps
end

associate_rhs!(mumps::Mumps, rhs::AbstractVector; kwargs...) =
  associate_rhs!(mumps, reshape(rhs, length(rhs), 1); kwargs...)

"""
    get_rhs!(x,mumps)

Retrieve right hand side from `mumps`, storing it in pre-allocated `x`

See also: [`get_rhs`](@ref), [`get_sol!`](@ref), [`get_sol`](@ref)
"""
function get_rhs!(x, mumps::Mumps)
  if !is_finalized(mumps)
    if has_rhs(mumps)
      get_rhs_unsafe!(x, mumps)
    else
      @warn "no rhs registered"
    end
  end
  return x
end

function get_rhs_unsafe!(x::SparseMatrixCSC, mumps::Mumps)
  is_rhs_dense(mumps) &&
    throw(MUMPSException("rhs is dense, target is sparse. try with dense target"))
  for i ∈ LinearIndices(x.colptr)
    x.colptr[i] = unsafe_load(mumps.irhs_ptr, i)
  end
  for i ∈ LinearIndices(x.rowval)
    x.rowval[i] = unsafe_load(mumps.irhs_sparse, i)
    x.nzval[i] = unsafe_load(mumps.rhs_sparse, i)
  end
  return x
end

function get_rhs_unsafe!(x::Union{SubArray, Array}, mumps::Mumps)
  is_rhs_dense(mumps) ||
    throw(MUMPSException("rhs is sparse, target is dense. try with sparse target"))
  for i ∈ LinearIndices(x)
    x[i] = unsafe_load(mumps.rhs, i)
  end
  return x
end

"""
    get_rhs(mumps) -> y

Retrieve right hand side from `mumps`

See also: [`get_rhs!`](@ref), [`get_sol!`](@ref), [`get_sol`](@ref)
"""
function get_rhs(mumps::Mumps{T}) where {T}
  n = mumps.nrhs
  if !is_rhs_dense(mumps)
    m = mumps.n
    colptr = ones(MUMPS_INT, mumps.nrhs + 1)
    rowval = ones(MUMPS_INT, mumps.nz_rhs)
    nzval = Array{T}(undef, mumps.nz_rhs)
    x = SparseMatrixCSC(m, n, colptr, rowval, nzval)
  else
    m = mumps.lrhs
    x = Array{T}(undef, m, n)
  end
  get_rhs!(x, mumps)
end

"""
    get_sol!(x,mumps)

Retrieve solution `x` from `mumps` into pre-allocated array.

See also: [`get_rhs!`](@ref), [`get_rhs`](@ref), [`get_sol`](@ref)
"""
function get_sol!(x::Union{SubArray, Array}, mumps::Mumps)
  if !is_finalized(mumps)
    if mumps.job ∉ SOLVE_JOBS
      @error "mumps has not passed through a solution phase"
    end
    if has_rhs(mumps)
      get_sol_unsafe!(x, mumps)
    else
      @warn "no rhs registered"
    end
  end
  return x
end

function get_sol_unsafe!(x::Union{SubArray, Array}, mumps::Mumps)
  for i ∈ LinearIndices(x)
    x[i] = unsafe_load(mumps.rhs, i)
  end
  return x
end

"""
    get_sol(mumps) -> x

Retrieve solution from `mumps`

See also: [`get_rhs!`](@ref), [`get_rhs`](@ref), [`get_sol!`](@ref)
"""
function get_sol(mumps::Mumps{T}) where {T}
  x = Array{T}(undef, mumps.lrhs, mumps.nrhs)
  get_sol!(x, mumps)
end

"""
    get_schur_complement!(S,mumps)

Retrieve Schur complement matrix from `mumps` into pre-allocated `S`

See also: [`get_schur_complement`](@ref), [`mumps_schur_complement!`](@ref), [`mumps_schur_complement`](@ref)
"""
function get_schur_complement!(S, mumps::Mumps)
  has_schur(mumps) || throw(MUMPSException("schur complement not yet allocated."))
  get_schur_complement_unsafe!(S, mumps)
end

function get_schur_complement_unsafe!(S, mumps::Mumps)
  for i ∈ LinearIndices(S)
    S[i] = unsafe_load(mumps.schur, i)
  end
  return S
end

"""
    get_schur_complement(mumps) -> S

Retrieve Schur complement matrix `S` from `mumps`

See also: [`get_schur_complement!`](@ref), [`mumps_schur_complement!`](@ref), [`mumps_schur_complement`](@ref)
"""
function get_schur_complement(mumps::Mumps{T}) where {T}
  S = Array{T}(undef, mumps.size_schur, mumps.size_schur)
  get_schur_complement!(S, mumps)
end

"""
    set_schur_centralized_by_column!(mumps,schur_inds)

Set up Schur complement matrix calculation for the "centralized by column"
method suggested in the MUMPS manual

See also: [`mumps_schur_complement!`](@ref), [`mumps_schur_complement`](@ref)
"""
function set_schur_centralized_by_column!(mumps::Mumps{T}, schur_inds::AbstractArray{Int}) where {T}
  mumps.size_schur = length(schur_inds)
  listvar_schur = convert.(MUMPS_INT, schur_inds)
  mumps.listvar_schur = pointer(listvar_schur)
  mumps.nprow = 1
  mumps.npcol = 1
  mumps.mblock = 100
  mumps.nblock = 100
  mumps.schur_lld = mumps.size_schur
  schur = Array{T}(undef, mumps.size_schur^2)
  mumps.schur = pointer(schur)
  set_icntl!(mumps, 19, 3)
  mumps._listvar_schur_ptr_gc_haven = listvar_schur
  mumps._schur_gc_haven = schur
  return mumps
end

function LinearAlgebra.det(mumps::Mumps{T}) where {T}
  if !has_det(mumps)
    throw(MUMPSException("ICNTL[33]=0, determinant not computed"))
  else
    if T <: Complex
      d = complex(mumps.rinfog[12], mumps.rinfog[13]) * T(2)^mumps.infog[34]
    else
      d = mumps.rinfog[12] * T(2)^mumps.infog[34]
    end
  end
  return T(d)
end

####################################################################
### auxilliary functions
####################################################################
is_finalized(mumps::Mumps) = mumps._finalized

is_matrix_assembled(mumps::Mumps) = !(mumps.icntl[5] ∈ [1])

is_matrix_distributed(mumps::Mumps) = mumps.icntl[18] ∈ [1, 2, 3]

is_rhs_dense(mumps::Mumps) = mumps.icntl[20] ∉ [1, 2, 3]

is_sol_central(mumps::Mumps) = mumps.icntl[21] ∉ [1]

has_det(mumps::Mumps) = mumps.icntl[33] ∉ [0]

is_symmetric(mumps::Mumps) = mumps.sym ∈ [1, 2]

is_posdef(mumps::Mumps) = mumps.sym ∈ [1]

has_matrix(mumps::Mumps) = mumps.n > 0

has_rhs(mumps::Mumps) = mumps.nrhs * mumps.lrhs > 0 || mumps.nz_rhs > 0

has_schur(mumps::Mumps) = mumps.size_schur > 0

LinearAlgebra.issymmetric(mumps::Mumps) = is_symmetric(mumps)

LinearAlgebra.isposdef(mumps::Mumps) = is_posdef(mumps)
