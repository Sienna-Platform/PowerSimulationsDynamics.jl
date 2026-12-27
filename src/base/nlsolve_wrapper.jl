struct NLsolveWrapper
    zero::Vector{Float64}
    converged::Bool
end

converged(sol::NLsolveWrapper) = sol.converged

function _get_model_closure(
    model::SystemModel{MassMatrixModel, NoDelays},
    ::Vector{Float64},
    t::Float64 = REST_TIME,
)
    return (residual, x) -> model(residual, x, nothing, t)
end

function _get_model_closure(
    model::SystemModel{MassMatrixModel, HasDelays},
    x0::Vector{Float64},
    t::Float64 = REST_TIME,
)
    h(p, t; idxs = nothing) = _get_past_states(x0, idxs)
    return (residual, x) -> model(residual, x, h, nothing, t)
end

function _get_model_closure(
    model::SystemModel{ResidualModel, NoDelays},
    x0::Vector{Float64},
    t::Float64 = REST_TIME,
)
    dx0 = zeros(length(x0))
    return (residual, x) -> model(residual, dx0, x, nothing, t)
end

# Newton also stops when it diverges until its step is small.
_has_converged(solution) =
    NLsolve.converged(solution) &&
    solution.residual_norm <= MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE

function _nlsolve_call(
    initial_guess::Vector{Float64},
    f_eval::Function,
    jacobian::JacobianFunctionWrapper,
    f_tolerance::Float64,
    solver::Symbol,
    show_trace::Bool,
)
    df = NLsolve.OnceDifferentiable(
        f_eval,
        jacobian,
        initial_guess,
        similar(initial_guess),
        jacobian.Jv,
    )
    sys_solve = NLsolve.nlsolve(
        df,
        initial_guess;
        xtol = NLSOLVE_X_TOLERANCE,
        ftol = f_tolerance,
        method = solver,
        iterations = MAX_NLSOLVE_INTERATIONS,
        show_trace = show_trace,
    ) # Solve using initial guess x0
    return NLsolveWrapper(sys_solve.zero, _has_converged(sys_solve))
end

function _nlsolve_call(
    initial_guess::Vector{Float64},
    f_eval::Function,
    f_tolerance::Float64,
    solver::Symbol,
    show_trace::Bool,
)
    sys_solve = NLsolve.nlsolve(
        f_eval,
        initial_guess;
        xtol = NLSOLVE_X_TOLERANCE,
        ftol = f_tolerance,
        iterations = MAX_NLSOLVE_INTERATIONS,
        method = solver,
        show_trace = show_trace,
    ) # Solve using initial guess x0
    return NLsolveWrapper(sys_solve.zero, _has_converged(sys_solve))
end

function _convergence_check(sys_solve::NLsolveWrapper, tol::Float64, solv::Symbol)
    if converged(sys_solve)
        @info(
            "Initialization non-linear solve succeeded with a tolerance of $(tol) using solver $(solv). Saving solution."
        )
    else
        @warn(
            "Initialization non-linear solve convergence failed, initial conditions do not meet conditions for an stable equilibrium.\nAttempting again with reduced numeric tolerance and using another solver"
        )
    end
    return converged(sys_solve)
end

function _sorted_residuals(residual::Vector{Float64})
    if isapprox(sum(abs.(residual)), 0.0; atol = STRICT_NLSOLVE_F_TOLERANCE)
        @debug "Residual is zero with tolerance $(STRICT_NLSOLVE_F_TOLERANCE)"
        return
    end
    ix_sorted = sortperm(abs.(residual); rev = true)
    show_residual = min(10, length(residual))
    for i in 1:show_residual
        ix = ix_sorted[i]
        @debug ix abs(residual[ix])
    end
    return
end

function _check_residual(
    residual::Vector{Float64},
    inputs::SimulationInputs,
    tolerance::Float64,
)
    @debug _sorted_residuals(residual)
    _, ix = findmax(abs, residual)
    val = residual[ix]
    sum_residual = sum(abs.(residual))
    @info "Residual from initial guess: max = $(val) at $ix, total = $sum_residual"
    if sum_residual > tolerance
        state_map = make_global_state_map(inputs)
        for (k, val) in state_map
            inputs.global_state_map[k] = val
        end
        gen_name = ""
        state = ""
        for (gen, states) in state_map
            for (state_name, index) in states
                if index == ix
                    gen_name = gen
                    state = state_name
                end
            end
        end
        if gen_name != ""
            error("The initial residual in the state located at $ix has a value of $val.
                Generator = $gen_name, state = $state.
               Residual error is too large to continue")
        else
            bus_count = get_bus_count(inputs)
            bus_no = ix > bus_count ? ix - bus_count : ix
            component = ix > bus_count ? "imag" : "real"
            error(
                "The initial residual in the state located at $ix has a value of $val.
              Voltage at bus = $bus_no, component = $component.
              Error is too large to continue.
              A supplied power flow that does not belong to this System also gives this error.
              With `use_constant_power_loads_in_pf = false`, so does one with its loads at constant power.",
            )
        end
    end
    return
end

# Bus or device with the equation `ix`, for a message
function _describe_equation(inputs::SimulationInputs, ix::Int)
    if ix in get_bus_range(inputs)
        bus_ix = mod1(ix, get_bus_count(inputs))
        return "bus $(findfirst(==(bus_ix), get_lookup(inputs)))"
    end
    for (name, states) in make_global_state_map(inputs)
        state = findfirst(==(ix), states)
        isnothing(state) || return "$(repr(state)) of $name"
    end
    return "state $ix"
end

"""
Warn if all the states that the user gives for a unit are zero, which can be a trip. The algebraic
equations do not show it.
"""
function _warn_zero_states(sim::Simulation)
    x0 = get_initial_conditions(sim)
    is_zero(device) =
        PSY.get_n_states(device) > 0 && all(iszero, view(x0, get_ix_range(device)))
    names = [
        PSY.get_name(d) for
        d in get_dynamic_injectors(get_simulation_inputs(sim)) if is_zero(d)
    ]
    isempty(names) && return
    @warn "The given states of $(join(names, ", ")) are all zero. If the unit tripped, remove it from the System and its states from `initial_conditions`."
    return
end

"""
Warn if the states that the user gives do not satisfy the algebraic equations at the start of the run.
"""
function _warn_inconsistent_states(sim::Simulation, model::SystemModel)
    inputs = get_simulation_inputs(sim)
    x0 = get_initial_conditions(sim)
    residual = similar(x0)
    _with_start_sides(inputs, x0) do
        _get_model_closure(model, x0, first(get_tspan(sim)))(residual, x0)
    end
    residual[get_DAE_vector(inputs)] .= 0.0
    value, ix = findmax(abs, residual)
    value <= MAX_GIVEN_STATES_RESIDUAL && return
    @warn "The initial conditions do not satisfy the algebraic equations of this simulation. The largest residual is $(round(value; sigdigits = 2)), at $(_describe_equation(inputs, ix)), and the limit is $MAX_GIVEN_STATES_RESIDUAL. The solver can fail or give other results. Check that the states come from the same network, with the same voltages in the power flow. At the time of an event, use `solution(t; continuity = :right)`. The states of a run with loose tolerances or with very short lines can also give this warning."
    return
end

_report_voltage_change(::Union{Nothing, String}, ::Float64) =
    @warn "The resulting voltages in the initial conditions differ from the power flow results"

function _report_voltage_change(::PF.PowerFlowData, difference::Float64)
    throw(
        IS.ConflictingInputsError(
            "The supplied power flow does not belong to this System. Its voltages do not satisfy the network equations of the simulation, and the initial conditions differ from them by up to $difference per unit. With `use_constant_power_loads_in_pf = false`, it must also have the loads that depend on the voltage with their own models, and not at constant power.",
        ),
    )
end

function refine_initial_condition!(
    sim::Simulation,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
)
    IS.@assert_op sim.status != BUILD_INCOMPLETE

    if sim.status == SIMULATION_INITIALIZED
        @info "Simulation already initialized. Refinement not executed"
        return
    end
    converged = false
    initial_guess = get_initial_conditions(sim)
    inputs = get_simulation_inputs(sim)
    bus_range = get_bus_range(inputs)
    powerflow_solution = deepcopy(initial_guess[bus_range])
    f! = _get_model_closure(model, initial_guess)
    residual = similar(initial_guess)
    f!(residual, initial_guess)
    _check_residual(residual, inputs, MAX_INIT_RESIDUAL)
    guess_error = maximum(abs, residual)
    for tol in [STRICT_NLSOLVE_F_TOLERANCE, RELAXED_NLSOLVE_F_TOLERANCE]
        if converged
            break
        end
        for solv in [:trust_region, :newton]
            @debug "Start NLSolve System Run with $(solv) and F_tol = $tol"
            show_trace = sim.console_level <= Logging.Info
            sys_solve = _nlsolve_call(initial_guess, f!, jacobian, tol, solv, show_trace)
            converged = _convergence_check(sys_solve, tol, solv)
            @debug "Write initial guess vector using $solv with tol = $tol convergence = $converged"
            # With a constant frequency and no source the angles have no reference, so the
            # Jacobian is singular and a solve can diverge. The next one starts from the best point.
            f!(residual, sys_solve.zero)
            solve_error = maximum(abs, residual)
            if converged || solve_error < guess_error
                initial_guess .= sys_solve.zero
                guess_error = solve_error
            end
            if converged
                break
            end
        end
    end

    sim.status = check_valid_values(initial_guess, inputs)
    if sim.status == BUILD_FAILED
        error(
            "Initial conditions refinement failed to find a valid initial condition. Run show_states_initial_value on your simulation",
        )
    end

    f!(residual, initial_guess)
    if !converged || (sum(abs, residual) > MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE)
        _check_residual(residual, inputs, MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE)
        @warn("Initialization didn't found a solution to desired tolerances.\\
              Initial conditions do not meet conditions for an stable equilibrium. \\
              Simulation might fail")
    end

    pf_diff = abs.(powerflow_solution .- initial_guess[bus_range])
    if maximum(pf_diff) > MINIMAL_ACCEPTABLE_NLSOLVE_F_TOLERANCE
        _report_voltage_change(sim.power_flow, maximum(pf_diff))
    end

    return
end
