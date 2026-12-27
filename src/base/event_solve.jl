# Solution of the algebraic equations after an event

# Length, in seconds, of the step that finds the algebraic states of a model of index 2.
# In a stabilizer with a derivative of its input, the step left an error of 4e-6 in the derivative of the
# speed, and the next steps of the solver corrected it.
const INDEX_2_STEP = 1e-8

_get_history(::SystemModel{<:SimulationModel, NoDelays}, integrator) = ()
_get_history(::SystemModel{<:SimulationModel, HasDelays}, integrator) =
    (SciMLBase.get_history_function(integrator),)

"""
Right-hand side `f` of `M dx/dt = f(x)` at the time of the integrator.
"""
_evaluate_model!(f, x, model::SystemModel{MassMatrixModel}, integrator) =
    model(f, x, _get_history(model, integrator)..., integrator.p, integrator.t)

_evaluate_model!(f, x, model::SystemModel{ResidualModel}, integrator) =
    model(f, zeros(length(x)), x, integrator.p, integrator.t)

_report_new_entries(::Matrix, ::Matrix, t) = nothing
function _report_new_entries(J, structure::SparseArrays.SparseMatrixCSC, t)
    count = SparseArrays.nnz(J) - SparseArrays.nnz(structure)
    iszero(count) && return
    @warn "The network after the event at t = $t s adds $count entries to the sparse Jacobian, which the build did not know. The Jacobian is correct, but it is slower, and `IDA` with KLU stops. To avoid this, give the `NetworkSwitch` as a planned perturbation, or use the dense Jacobian." maxlog =
        1
    return
end

# Two solutions of the network differ by more than this in the sum of their voltages.
const VOLTAGE_SUM_TOLERANCE = 1e-6

"""
Solve the algebraic equations again after an event. The differential states do not change.

After a fault clears, the voltages are almost zero, and from there Newton can find the solution with a
low voltage at a constant power load. So it also starts from the `voltages_before_fault`, if there are
any, and the solution with the higher voltages stays.
"""
function _solve_algebraic_states!(
    integrator,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
    voltages_before_fault::Vector{Float64} = Float64[],
)
    ix = findall(!, get_DAE_vector(integrator.p))
    x = copy(integrator.u)
    f = similar(x)
    J = copy(jacobian.Jv)
    # The rounding error of a stiff source can exceed the tolerance, so each equation is divided by
    # the ratio of the two if it is above one.
    scale = ones(length(ix))
    function residual!(residual, algebraic_states)
        x[ix] .= algebraic_states
        _evaluate_model!(f, x, model, integrator)
        residual .= view(f, ix) ./ scale
        return
    end
    function jacobian!(J_algebraic, algebraic_states)
        x[ix] .= algebraic_states
        jacobian(J, x, _get_history(model, integrator)..., integrator.p, integrator.t)
        J_algebraic .= J[ix, ix]
        LinearAlgebra.ldiv!(LinearAlgebra.Diagonal(scale), J_algebraic)
        return
    end

    guess = integrator.u[ix]
    residual = similar(guess)
    residual!(residual, guess)
    J_algebraic = J[ix, ix]
    jacobian!(J_algebraic, guess)
    _report_new_entries(J, jacobian.Jv, integrator.t)
    if maximum(abs, residual; init = 0.0) < STRICT_NLSOLVE_F_TOLERANCE
        _solve_index_2_states!(integrator, model, jacobian, ix, J_algebraic)
        return
    end
    rounding_errors = 4 * eps() * (abs.(J[ix, :]) * abs.(x))
    scale .= max.(1.0, rounding_errors ./ STRICT_NLSOLVE_F_TOLERANCE)
    high_voltage = nothing
    # The algebraic states and the sum of the voltages, or no states without a solution
    function find_solution(start)
        for method in _get_event_methods(J_algebraic)
            result = NLsolve.nlsolve(
                NLsolve.OnceDifferentiable(
                    residual!,
                    jacobian!,
                    start,
                    residual,
                    J_algebraic,
                ),
                start;
                method = method,
                linsolve = _solve_step!,
                xtol = 0.0,
                ftol = STRICT_NLSOLVE_F_TOLERANCE,
            )
            # Newton also stops when it diverges until its step rounds to zero.
            result.f_converged || continue
            x[ix] .= result.zero
            high_voltage = _find_high_voltage(x, integrator.p)
            isnothing(high_voltage) &&
                return result.zero, _get_voltage_sum(x, integrator.p)
        end
        return Float64[], -Inf
    end
    solution, voltage_sum = find_solution(guess)
    if !isempty(voltages_before_fault)
        x_before =
            [voltages_before_fault; integrator.u[(length(voltages_before_fault) + 1):end]]
        other_solution, other_sum = find_solution(x_before[ix])
        if other_sum > voltage_sum + VOLTAGE_SUM_TOLERANCE
            solution = other_solution
        end
    end
    if !isempty(solution)
        _refine_solution!(solution, residual!, jacobian!, residual, J_algebraic)
        integrator.u[ix] .= solution
        _solve_index_2_states!(integrator, model, jacobian, ix, J_algebraic)
        return
    end
    isnothing(high_voltage) || _stop_at_high_voltage(integrator, high_voltage...)
    residual!(residual, guess)
    jacobian!(J_algebraic, guess)
    # The part of the residual that no change of the algebraic states can remove
    rest = _get_null_vectors(copy(J_algebraic'))' * residual
    if maximum(abs, rest; init = 0.0) > STRICT_NLSOLVE_F_TOLERANCE
        _stop_without_lag(integrator, ix, J_algebraic, residual)
    end
    _stop_without_solution(integrator)
    return
end

function _get_voltage_sum(x, inputs::SimulationInputs)
    n = get_bus_count(inputs)
    return sum(i -> hypot(x[i], x[i + n]), 1:n)
end

"""
Index and voltage of the bus with the highest voltage, if it is above the limit. The current of a
constant power load goes to zero at a very high voltage, which is not a solution.
"""
function _find_high_voltage(x, inputs::SimulationInputs)
    n = get_bus_count(inputs)
    voltage, bus_ix = findmax(i -> hypot(x[i], x[i + n]), 1:n)
    return voltage < MAXIMAL_EVENT_VOLTAGE ? nothing : (bus_ix, voltage)
end

"""
Take one more Newton step, which takes the error below any tolerance of the solver. Near the load
limit the matrix is almost singular, so the step stays only if it lowers the residual.
"""
function _refine_solution!(solution, residual!, jacobian!, residual, J)
    residual!(residual, solution)
    jacobian!(J, solution)
    factors = LinearAlgebra.lu(J; check = false)
    LinearAlgebra.issuccess(factors) || return
    old_error = maximum(abs, residual)
    refined = solution .- factors \ residual
    residual!(residual, refined)
    if maximum(abs, residual) < old_error
        solution .= refined
    end
    return
end

# The type of the Jacobian selects dense or sparse factors for the step at an event. The trust region
# method makes a dense matrix of a singular one, so with a sparse Jacobian it is the second choice.
_get_event_methods(::Matrix) = (:trust_region, :newton)
_get_event_methods(::SparseArrays.SparseMatrixCSC) = (:newton, :trust_region)

_solve_step!(step, J::Matrix, residual) = copyto!(step, J \ residual)
function _solve_step!(step, J::SparseArrays.SparseMatrixCSC, residual)
    factors = LinearAlgebra.lu(J; check = false)
    is_regular = LinearAlgebra.issuccess(factors)
    return copyto!(step, (is_regular ? factors : LinearAlgebra.qr(J)) \ residual)
end

_factorize_singular(J::Matrix) = LinearAlgebra.qr(J, LinearAlgebra.ColumnNorm())
_factorize_singular(J::SparseArrays.SparseMatrixCSC) = LinearAlgebra.qr(J)

"""
True if the algebraic equations give all the algebraic states.
"""
_is_index_1(J::Matrix) = isempty(J) || _estimate_condition(J) < 1 / eps()

# Condition number in the 1-norm from the factors, without the inverse. It is at most the exact one.
function _estimate_condition(A::Matrix{Float64})
    factors = LinearAlgebra.lu(A; check = false)
    LinearAlgebra.issuccess(factors) || return Inf
    norm = LinearAlgebra.opnorm(A, 1)
    return inv(LinearAlgebra.LAPACK.gecon!('1', factors.factors, norm))
end

# The sparse estimate draws random numbers, so give the generator of the user its state back. The
# start of a sparse solver can still change it, in a package outside.
function _is_index_1(J::SparseArrays.SparseMatrixCSC)
    isempty(J) && return true
    # The estimate factorizes a symmetric matrix without pivots, which can fail.
    LinearAlgebra.issymmetric(J) && return _is_index_1(Matrix(J))
    LinearAlgebra.issuccess(LinearAlgebra.lu(J; check = false)) || return false
    generator = Random.default_rng()
    state = copy(generator)
    Random.seed!(generator, 1)
    try
        return LinearAlgebra.cond(J, 1) < 1 / eps()
    finally
        copy!(generator, state)
    end
end

"""
Solve the algebraic states that do not appear in their own equations, such as the voltage of a
filter without capacitance. The derivatives of the differential states set them, so they come
from a short implicit Euler step. The differential states do not change.
"""
function _solve_index_2_states!(
    integrator,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
    ix::Vector{Int},
    J_algebraic,
)
    _is_index_1(J_algebraic) && return
    x0 = copy(integrator.u)
    mass_matrix = get_mass_matrix(integrator.p)
    function residual!(residual, x)
        _evaluate_model!(residual, x, model, integrator)
        residual .= INDEX_2_STEP .* residual .- mass_matrix * (x - x0)
        return
    end
    J = copy(jacobian.Jv)
    function jacobian!(J_step, x)
        jacobian(J, x, _get_history(model, integrator)..., integrator.p, integrator.t)
        J_step .= INDEX_2_STEP .* J .- mass_matrix
        return
    end
    J_step = copy(J)
    jacobian!(J_step, x0)
    LinearAlgebra.issuccess(LinearAlgebra.lu(J_step; check = false)) ||
        _stop_without_index_2_solution(integrator, ix, J_algebraic)
    solution = NLsolve.nlsolve(
        NLsolve.OnceDifferentiable(residual!, jacobian!, x0, similar(x0), J_step),
        x0;
        method = :newton,
        xtol = STRICT_NLSOLVE_F_TOLERANCE,
        ftol = 0.0,
    )
    # Newton also stops when it diverges until its step rounds to zero.
    (NLsolve.converged(solution) && solution.residual_norm < STRICT_NLSOLVE_F_TOLERANCE) ||
        _stop_without_index_2_solution(integrator, ix, J_algebraic)
    integrator.u[ix] .= solution.zero[ix]
    # The step moves the other algebraic states a little. A small change that solves their equations
    # again puts them back.
    f = similar(x0)
    _evaluate_model!(f, integrator.u, model, integrator)
    integrator.u[ix] .-= _factorize_singular(J[ix, ix]) \ f[ix]
    return
end
