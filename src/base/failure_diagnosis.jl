# Causes of a run that stops or fails, for the error messages

function _stop_at_high_voltage(integrator, bus_ix, voltage)
    _stop_at_island(integrator, [bus_ix])
    number = _get_first_numbers(get_lookup(integrator.p))[bus_ix]
    error(
        "The network has no solution after the perturbation at time $(integrator.t) with a voltage below the limit of $MAXIMAL_EVENT_VOLTAGE per unit, so the simulation stops. The voltage of the bus $number goes to $(round(voltage; sigdigits = 4)) per unit. Give the bus a capacitance, such as the charging of a line, or keep a larger constant impedance load at it.",
    )
end

"""
Equations, with the indexes `ix`, whose `residual` no change of the algebraic states can remove.
"""
function _find_broken_equations(ix::Vector{Int}, J_algebraic, residual)
    null_vectors = _get_null_vectors(copy(J_algebraic'))
    rest = abs.(null_vectors * (null_vectors' * residual))
    return ix[rest .> 1e-6 * maximum(rest)]
end

# Buses of the voltages or current balances with the indexes `ix`. The other indexes have no bus.
_get_buses(inputs::SimulationInputs, ix::Vector{Int}) =
    unique(mod1.(filter(in(get_bus_range(inputs)), ix), get_bus_count(inputs)))

function _stop_without_lag(integrator, ix, J_algebraic, broken)
    inputs = integrator.p
    # Another unit can have states without their own equations, and no part in this jump.
    hidden = _find_hidden_states(ix, J_algebraic)
    units = filter(
        range -> any(in(range), broken),
        get_ix_range.(get_dynamic_injectors(inputs)),
    )
    # Only the network has no solution
    isempty(units) && return
    of_units = filter(state -> any(range -> state in range, units), hidden)
    isempty(of_units) || (hidden = of_units)
    parameters = [
        "$parameter of $(PSY.get_name(wrapper))" for
        wrapper in get_dynamic_injectors(inputs) for
        component in _get_modeled_components(get_device(wrapper)) for
        (state, parameter) in pairs(_lag_parameters(component)) if
        get_global_index(wrapper)[state] in hidden
    ]
    isempty(parameters) && push!(parameters, "their time constant or capacitance")
    return error(
        "The simulation stops at the perturbation at time $(integrator.t), because these states cannot follow a jump at once: $(_name_states(inputs, hidden)). Give a value above zero to $(join(unique(parameters), ", ")).",
    )
end

# Parameter that gives each state its own equation when it is above zero
_lag_parameters(::Any) = (;)
_lag_parameters(::PSY.IEEEST) = (x_p1 = "A3", x_p3 = "A1")
_lag_parameters(::PSY.DEGOV) = (x_ecb1 = "T1", x_act1 = "T5")
_lag_parameters(::PSY.DEGOV1) = (x_g1 = "T1", x_g3 = "T5")
_lag_parameters(::PSY.LCLFilter) = (vr_filter = "cf", vi_filter = "cf")

function _stop_without_solution(integrator, bus_ixs::Vector{Int} = Int[])
    _stop_at_island(integrator, bus_ixs)
    connected = get_network_islands(integrator.p).connected_buses
    cause = if isempty(connected)
        "Constant power loads near a fault are a common cause"
    else
        "The island of the $(_name_buses(_get_bus_numbers(integrator.p, connected))) connects again at this time. Its constant power loads can be too large for the connection"
    end
    return error(
        "The network has no solution after the perturbation at time $(integrator.t), so the simulation stops. $cause: see `transform_load_to_constant_impedance`.$(_name_devices_without_lag(integrator.p))",
    )
end

function _stop_without_index_2_solution(integrator, ix, J_algebraic)
    names = _name_hidden_states(integrator.p, ix, J_algebraic)
    # Only voltages have no equation, as in an island without a source.
    hidden = _find_hidden_states(ix, J_algebraic)
    isempty(names) &&
        _stop_without_solution(integrator, _get_buses(integrator.p, hidden))
    return error(
        "The simulation stops at the perturbation at time $(integrator.t), because it finds no new values for the states that do not appear in their own equations: $names. The network has a solution. Give these states their own equations, such as a time constant or a capacitance above zero.",
    )
end

"""
Algebraic states, with the indexes `ix`, that their equations do not give.
"""
function _find_hidden_states(ix::Vector{Int}, J_algebraic)
    null_vectors = _get_null_vectors(J_algebraic)
    return ix[vec(maximum(abs, null_vectors; dims = 2, init = 0.0)) .> 1e-6]
end

function _name_states(inputs::SimulationInputs, indexes::Vector{Int})
    names = [
        "$state of $device" for (device, states) in make_global_state_map(inputs) for
        (state, state_ix) in states if state_ix in indexes
    ]
    return join(sort!(names), ", ")
end

_name_hidden_states(inputs::SimulationInputs, ix::Vector{Int}, J_algebraic) =
    _name_states(inputs, _find_hidden_states(ix, J_algebraic))

_get_null_vectors(J::Matrix) = LinearAlgebra.nullspace(J)
function _get_null_vectors(J::SparseArrays.SparseMatrixCSC)
    factors = LinearAlgebra.qr(J)
    n, rank = size(J, 2), LinearAlgebra.rank(factors)
    pivots, others = 1:rank, (rank + 1):n
    vectors = zeros(n, n - rank)
    vectors[factors.pcol[others], :] = LinearAlgebra.I(n - rank)
    vectors[factors.pcol[pivots], :] =
        -(
            LinearAlgebra.UpperTriangular(factors.R[pivots, pivots]) \
            Matrix(factors.R[pivots, others])
        )
    return Matrix(LinearAlgebra.qr(vectors).Q)
end

"""
Cause of a failed run, for the message of the simulation.
"""
function _explain_failure(sim::Simulation, integrator)
    # With some options of the run, no state is saved.
    isempty(integrator.sol.u) && return ""
    cause = _explain_lost_solution(sim, integrator)
    return isempty(cause) ? _explain_index_2(sim, integrator.sol) : cause
end

# The network is close to a point without a solution where a current changes the voltages this
# many times more than after the last event. In good runs next to such a point, it is at most 50.
const LOST_SOLUTION_RATIO = 200.0

"""
The current at the buses that changes the voltages most, the change of the algebraic states for
it, the size of this change, and the sign of the determinant. The first `n` variables of the
Jacobian are voltages.
"""
function _find_weakest_direction(J, n::Int)
    current, states, change = zeros(size(J, 1)), zeros(size(J, 1)), 0.0
    all(isfinite, J) || return (; current, states, change, side = 0.0)
    factors = LinearAlgebra.lu(J; check = false)
    LinearAlgebra.issuccess(factors) || return (; current, states, change, side = 0.0)
    current[1:n] .= 1.0
    # Power iteration, which needs few steps when one direction is much larger than the others
    for _ in 1:8
        current[(n + 1):end] .= 0.0
        LinearAlgebra.normalize!(current)
        states = factors \ current
        voltage = copy(states)
        voltage[(n + 1):end] .= 0.0
        change = LinearAlgebra.norm(voltage)
        states ./= change
        current = factors' \ (voltage ./ change)
    end
    return (; current, states, change, side = last(LinearAlgebra.logabsdet(factors)))
end

# Bus of the equation `ix`, or zero if it belongs to no bus and no device
function _get_equation_bus(inputs::SimulationInputs, ix::Int)
    ix in get_bus_range(inputs) && return mod1(ix, get_bus_count(inputs))
    injectors = get_dynamic_injectors(inputs)
    k = findfirst(injector -> ix in get_ix_range(injector), injectors)
    return isnothing(k) ? 0 : get_bus_ix(injectors[k])
end

"""
Cause of a failure where the network equations have no solution for the states of the devices.
The Jacobian is close to singular there, because two solutions meet or because the voltage grows
without a limit. A bisection finds a saved state there, because the later ones can be far away. If
the solver goes past the point to another solution, the determinant has another sign. It can also
come back to the first solution, so the search looks back for a state past the point.
"""
function _explain_lost_solution(sim::Simulation, integrator)
    inputs, solution = integrator.p, integrator.sol
    ix = findall(!, get_DAE_vector(inputs))
    n = count(in(get_bus_range(inputs)), ix)
    n == 0 && return ""
    jacobian = sim.problem.f.jac
    J = copy(jacobian.Jv)
    function get_algebraic_jacobian(k, step = 0.0)
        x = copy(solution.u[k])
        x[ix] .+= step
        history = _get_history(sim.problem.f.f, integrator)
        jacobian(J, x, history..., inputs, solution.t[k])
        return J[ix, ix]
    end
    examine(k) = _find_weakest_direction(get_algebraic_jacobian(k), n)

    last_event = maximum(first, sim.event_queue.made; init = first(solution.t))
    stop = findlast(u -> all(isfinite, u), solution.u)
    isnothing(stop) && return ""
    start = min(searchsortedlast(solution.t, last_event), stop)
    before = examine(start)
    # Always singular in a model of index 2
    (iszero(before.change) || !_is_index_1(J[ix, ix])) && return ""
    limit = LOST_SOLUTION_RATIO * before.change
    last_point, steps = examine(stop), 1
    while last_point.change < limit && last_point.side == before.side
        stop - steps > start || return ""
        stop -= steps
        steps *= 2
        last_point = examine(stop)
    end
    has_passed = if last_point.change < limit
        point -> point.side != before.side
    else
        point -> point.change >= limit
    end
    while stop - start > 1
        middle = (start + stop) ÷ 2
        has_passed(examine(middle)) ? (stop = middle) : (start = middle)
    end
    point, stop = argmax(p -> first(p).change, [(examine(k), k) for k in (start, stop)])
    point.change < limit && return ""

    # Two solutions meet because of a current that is not linear, so its equation has the largest
    # change of the Jacobian in this direction. The network and the linear loads have none.
    step = 1e-5 .* point.states
    difference = get_algebraic_jacobian(stop, step) - get_algebraic_jacobian(stop, -step)
    parts = point.current .* (difference * point.states)
    equation_buses = _get_equation_bus.(Ref(inputs), ix)
    part, bus_ix = findmax(
        bus -> abs(sum(parts[equation_buses .== bus])),
        Base.OneTo(get_bus_count(inputs)),
    )
    message = ". The network equations have no solution near $(round(solution.t[stop]; digits = 6)) s, for the states of the devices at that time."
    # A state far past the point does not show the bus.
    0.0 < part < Inf || return message
    number = _get_first_numbers(get_lookup(inputs))[bus_ix]
    return "$message The bus $number has the largest part in this."
end

_explain_index_2(::Simulation{MassMatrixModel}, solution) = ""

"""
Cause of a failure of IDA in a model of index 2, for the message of the simulation.
"""
function _explain_index_2(sim::Simulation{ResidualModel}, solution)
    inputs = get_simulation_inputs(sim)
    ix = findall(!, get_DAE_vector(inputs))
    J = copy(sim.problem.f.jac.Jv)
    sim.problem.f.jac(J, last(solution.u), inputs, last(solution.t))
    J_algebraic = J[ix, ix]
    _is_index_1(J_algebraic) && return ""
    names = _name_hidden_states(inputs, ix, J_algebraic)
    isempty(names) && return ""
    return ". The likely cause is that the model has states that do not appear in their own equations ($names), and IDA can fail on them at low tolerances. Use a MassMatrixModel with a solver such as Rodas5P, or a higher tolerance."
end
