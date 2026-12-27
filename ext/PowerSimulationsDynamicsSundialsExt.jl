module PowerSimulationsDynamicsSundialsExt

import PowerSimulationsDynamics as PSID
import PrecompileTools
import SparseArrays: SparseMatrixCSC
import Sundials
import Sundials: IDA

const DenseIDA = Union{IDA{:Dense}, IDA{:LapackDense}}

# The build of the simulation gives the advice for a dense Jacobian.
function PSID._recommend_linear_solver(::DenseIDA, J::SparseMatrixCSC)
    n = size(J, 1)
    if n >= PSID.LARGE_SYSTEM_SIZE
        @warn "The system has $n states, and `IDA` with a dense linear solver is slow at this size. Use `IDA(; linear_solver = :KLU)`."
    end
    return
end

# The start of `klu_l_common` in `klu.h`. Sundials.jl has other sizes for these fields.
struct KLUCommon
    tol::Cdouble
    memgrow::Cdouble
    initmem_amd::Cdouble
    initmem::Cdouble
    maxwork::Cdouble
    btf::Cint
    ordering::Cint
    scale::Cint
    user_order::Ptr{Cvoid}
    user_data::Ptr{Cvoid}
    halt_if_singular::Cint
    status::Cint
    nrealloc::Cint
    structural_rank::Int64
    numerical_rank::Int64
    singular_col::Int64
    noffdiag::Int64
    flops::Cdouble
    rcond::Cdouble
end

# The defaults of the fields before `status`, with the ordering that Sundials sets
const KLU_DEFAULTS = (0.001, 1.2, 1.2, 10.0, 0.0, 1, 1, 2, C_NULL, C_NULL, 1)

# The limit of Sundials for `rcond`, the smallest pivot divided by the largest one
const SMALLEST_PIVOT_RATIO = eps()^(2 / 3)

_get_common(solver) =
    unsafe_load(Ptr{KLUCommon}(Sundials.SUNLinSol_KLUGetCommon(solver)))

# Sundials keeps the pivots of an earlier matrix. It fails if one is now zero, and accepts wrong
# results if one is very small, because it uses them to find the condition number.
function _factorize!(solver::Sundials.SUNLinearSolver, matrix::Sundials.SUNMatrix)
    flag = Sundials.SUNLinSolSetup_KLU(solver, matrix)
    flag == 0 && _get_common(solver).rcond >= SMALLEST_PIVOT_RATIO && return flag
    Sundials.SUNLinSol_KLUReInit(solver, matrix, 0, Sundials.SUNKLU_REINIT_PARTIAL)
    flag = Sundials.SUNLinSolSetup_KLU(solver, matrix)
    # IDA tries a smaller step after a singular matrix, as with the dense solver.
    return flag < 0 ? Sundials.SUNLS_PACKAGE_FAIL_REC : flag
end

# The table of functions is the second field of the solver. SUNDIALS 7.9 has a pointer for Python
# before it, which is null here.
function _get_operations(solver::Sundials.SUNLinearSolver)
    fields = Ptr{Ptr{Ptr{Cvoid}}}(solver)
    second = unsafe_load(fields, 2)
    return second == C_NULL ? unsafe_load(fields, 3) : second
end

# The order of the table depends on the version, so the present function gives the place.
function _replace_factorization!(solver::Sundials.SUNLinearSolver)
    operations = _get_operations(solver)
    present = cglobal((:SUNLinSolSetup_KLU, Sundials.libsundials_sunlinsolklu))
    place = findfirst(n -> unsafe_load(operations, n) == present, 1:12)
    common = _get_common(solver)
    if isnothing(place) || ntuple(n -> getfield(common, n), 11) != KLU_DEFAULTS
        @warn "This version of Sundials has another KLU solver than expected. `IDA(; linear_solver = :KLU)` can stop, or give a wrong result, when a device enters or leaves a limit. Compare with `IDA()` or `Rodas5P()`."
        return
    end
    new = @cfunction(
        _factorize!,
        Cint,
        (Sundials.SUNLinearSolver, Sundials.SUNMatrix)
    )
    unsafe_store!(operations, new, place)
    return
end

PSID._set_up_linear_solver!(::IDA{:KLU}, integrator) =
    _replace_factorization!(integrator.LS.ptr)

# Sundials replaces methods that the package has compiled, so this run stores all the code again.
function _run_workload()
    PSID._with_workload_simulation(PSID.ResidualModel) do sim
        solver = IDA(; linear_solver = :KLU)
        status = PSID.execute!(sim, solver; enable_progress_bar = false)
        status == PSID.SIMULATION_FINALIZED || error("The example simulation does not run.")
        return PSID.read_results(sim)
    end
    return
end

# The local setting has the name of the package, which an extension does not read.
if PrecompileTools.workload_enabled(PSID)
    PrecompileTools.@compile_workload begin
        PSID._try_workload(_run_workload)
    end
end

end
