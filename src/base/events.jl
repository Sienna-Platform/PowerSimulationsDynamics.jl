"""
Times and functions of the events of a perturbation.
"""
get_events(sim::Simulation, pert::Perturbation) =
    [(pert.time, get_affect(get_simulation_inputs(sim), get_system(sim), pert))]

# The shunt goes in `total_shunts`, so the Ybus keeps its entries in single precision.
function get_events(sim::Simulation, pert::BusFault)
    inputs = get_simulation_inputs(sim)
    bus_ix =
        _get_fault_bus_ix(pert, get_lookup(inputs))
    _check_differentiated_bus(inputs, bus_ix, pert)
    y = 1.0 / complex(pert.r, pert.x)
    queue = sim.event_queue
    function start!(integrator)
        push!(queue.active_faults, pert)
        ybus_update!(get_total_shunts(integrator.p), bus_ix, y)
        return
    end
    function clear!(integrator)
        filter!(!=(pert), queue.active_faults)
        ybus_update!(get_total_shunts(integrator.p), bus_ix, -y)
        return
    end
    return [(pert.time, start!), (pert.clearing_time, clear!)]
end

_correct_saved_derivative!(integrator, ::SystemModel{MassMatrixModel}) = nothing

# At a zero inside a step, IDA saves the derivatives of the end of the step. The results between
# two steps need the ones at the zero.
function _correct_saved_derivative!(integrator, ::SystemModel{ResidualModel})
    if integrator.opts.dense
        integrator.sol.interp.du[end] .= integrator(integrator.t, Val{1})
    end
    return
end

# The model reads the signal at each evaluation, so an event only marks a jump as done.
function get_events(sim::Simulation, pert::InputSignal)
    active = _add_input_signal!(
        get_simulation_inputs(sim),
        get_initial_conditions(sim),
        pert,
        first(get_tspan(sim)),
    )
    return [
        (active.times[ix], integrator -> active.n_jumps = max(active.n_jumps, ix)) for
        ix in (active.n_jumps + 1):length(active.times)
    ]
end

_warn_after_end(time::Float64, t_end::Float64) =
    @warn "The perturbation at time $time does not act, because the simulation ends at $t_end."

# A perturbation at `time` acts at the first event time of its group.
_acts_at(time::Float64, event_time::Float64) =
    0.0 <= time - event_time <= EVENT_TIME_TOLERANCE

function _get_event_times(times::Vector{Float64}, (t_start, t_end)::NTuple{2, Float64})
    event_times = Float64[]
    for time in sort(times)
        if !(time > t_start)
            throw(
                IS.ConflictingInputsError(
                    "The time of a perturbation is $time, and it must be later than the start of the simulation at $t_start.",
                ),
            )
        elseif !isempty(event_times) && _acts_at(time, last(event_times))
            continue
        elseif time > t_end
            _warn_after_end(time, t_end)
        else
            push!(event_times, time)
        end
    end
    return event_times
end

"""
Stop if nothing gives the voltage of a bus in `buses` after an event. `buses` are those without
capacitance whose current balance contained the voltage before it, or that had no voltage.
"""
function _check_last_conductance(integrator, buses::Vector{AlgebraicBus})
    for bus in buses
        (_gives_voltage(bus, integrator.p) || _is_dead(integrator.p, bus.bus_ix)) &&
            continue
        devices = _name_devices(bus)
        remaining =
            isempty(devices) ? "" : " The current of $devices does not depend on it."
        error(
            "The perturbation at time $(integrator.t) removes the last conductance or static device of the bus $(bus.number), which has no capacitance, so nothing gives the voltage of the bus.$remaining Keep a resistive load at the bus, or give it a capacitance, such as the charging of a line.",
        )
    end
    return
end

# IDA cannot make a step that is shorter than this, so an event this close acts now.
_is_due(time::Float64, t::Float64) = abs(time - t) <= 8 * eps(t)
_is_due(queue::EventQueue, t::Float64) =
    any(change -> _is_due(first(change), t), queue.changes) ||
    any(active -> _is_due(active.time, t), queue.state_events)

"""
Times of the events that the run passed without a stop.
"""
function _get_missed_times(queue::EventQueue, t::Float64)
    times = [
        first.(queue.changes)
        [active.time for active in queue.state_events]
    ]
    return filter(<=(t), times)
end

# A stop after the end would make the simulation longer.
function _add_stop!(integrator, time::Float64, sim::Simulation)
    integrator.t < time <= last(get_tspan(sim)) && SciMLBase.add_tstop!(integrator, time)
    return
end

"""
Make the changes of this time: first the planned ones, and then those of the state events. The result
has their perturbations.
"""
function _make_changes!(integrator, sim::Simulation)
    queue = sim.event_queue
    for active in queue.state_events
        _is_due(active.time, integrator.t) && _run_action!(integrator, active, sim)
    end
    due = filter(change -> _is_due(first(change), integrator.t), queue.changes)
    filter!(change -> !_is_due(first(change), integrator.t), queue.changes)
    for change in due
        _, affect, pert = change
        affect(integrator)
        push!(queue.made, (integrator.t, pert))
        _record_change!(sim.recorder, change, integrator.t)
    end
    return last.(due)
end

# IDA cannot step to a stop that differs from the time only by rounding, and its events acted.
function _merge_stops!(integrator)
    stops = integrator.opts.tstops
    t = integrator.t
    (isempty(stops) || !_is_due(first(stops), t)) && return
    while !isempty(stops) && _is_due(first(stops), t)
        pop!(stops)
    end
    push!(stops, t)
    return
end

"""
Apply `affects` and all the events of this time, and then restart the solver. A change can make
the condition of a state event true, so it repeats until nothing more acts.
"""
function _apply_event!(integrator, affects::Vector, sim::Simulation, model, jacobian)
    _keep_values!(integrator)
    # A timer that ends now needs a condition that is still true.
    _check_conditions!(integrator, sim)
    buses = filter(
        bus -> _gives_voltage(bus, integrator.p) || _is_dead(integrator.p, bus.bus_ix),
        get_balanced_buses(integrator.p),
    )
    foreach(affect -> affect(integrator), affects)
    # Without a change, the states stay as they are. A new solution differs by the error of the
    # solver, which can take an output back over the limit that it just crossed.
    # The switched blocks turn first, so the actions see their new sides.
    has_changes =
        _correct_sides!(integrator, sim) ||
        !isempty(affects) ||
        _is_due(sim.event_queue, integrator.t)
    is_first_pass = true
    queue = sim.event_queue
    while has_changes
        faults = copy(queue.active_faults)
        isempty(faults) &&
            copy!(queue.voltages_before_fault, integrator.u[get_bus_range(integrator.p)])
        changes = _make_changes!(integrator, sim)
        # Another fault can start at the same time.
        has_cleared = !issubset(faults, queue.active_faults)
        _check_islands!(integrator, queue, changes, has_cleared, is_first_pass)
        _check_last_conductance(integrator, buses)
        is_first_pass = false
        voltages_before_fault = has_cleared ? queue.voltages_before_fault : Float64[]
        _solve_algebraic_states!(integrator, model, jacobian, voltages_before_fault)
        _check_conditions!(integrator, sim)
        has_changes =
            _correct_sides!(integrator, sim) || _is_due(sim.event_queue, integrator.t)
    end
    _correct_last_sides!(integrator, sim)
    _record_phase!(sim.recorder, integrator)
    _merge_stops!(integrator)
    _restart_solver!(integrator, model)
    return
end

"""
Callback that applies all the events of one time together, and then restarts the solver.
The solution keeps two points at this time: the state before the events and the state after them.
"""
function _get_event_callback(
    sim::Simulation,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
)
    queue = sim.event_queue
    blocks = _get_switched_blocks(get_simulation_inputs(sim))
    affect!(integrator) = _apply_event!(integrator, [], sim, model, jacobian)
    # The callbacks of the user can also take a condition over its limit.
    condition(u, t, integrator) =
        _is_due(queue, t) ||
        any(active -> _is_condition_wrong(active, u, t), queue.state_events) ||
        !isempty(_find_wrong_sides(integrator.p, u, t, blocks))
    function start!(callback, u, t, integrator)
        _check_conditions!(integrator, sim)
        has_events =
            _is_due(queue, t) || !isempty(_find_wrong_sides(integrator.p, u, t, blocks))
        SciMLBase.derivative_discontinuity!(integrator, has_events)
        has_events && affect!(integrator)
        # The start is not a step, so IDA saves the state after the events only with this mark.
        SciMLBase.derivative_discontinuity!(integrator, has_events)
        return
    end
    return SciMLBase.DiscreteCallback(condition, affect!; initialize = start!)
end

# Solvers for mass matrix models take the new state from the integrator.
_restart_solver!(integrator, ::SystemModel{MassMatrixModel}) = nothing

"""
Derivatives of the states `x` at the time `t`, for the start of IDA. They are zero for the algebraic
states, and where the equation has a residual up to `tol`.
"""
function _get_derivatives(model::SystemModel{ResidualModel}, x, t; tol = 0.0)
    f = similar(x)
    model(f, zero(x), x, model.inputs, t)
    mass = LinearAlgebra.diag(get_mass_matrix(model.inputs))
    is_moving = get_DAE_vector(model.inputs) .& (abs.(f) .> tol)
    return ifelse.(is_moving, f ./ mass, 0.0)
end

# IDA keeps its old history until it restarts, and it needs the derivatives of the new state.
function _restart_solver!(integrator, model::SystemModel{ResidualModel})
    integrator.du .= _get_derivatives(model, integrator.u, integrator.t)
    # CheckInit restarts the solver. The infinite tolerance skips its test, which fails on
    # rounding errors when the tolerance of the run is low.
    abstol = integrator.opts.abstol
    integrator.opts.abstol = abstol .* Inf
    SciMLBase.initialize_dae!(integrator, SciMLBase.CheckInit())
    integrator.opts.abstol = abstol
    # The restart clears this mark. IDA saves the state after a crossing with the mark, or because
    # it saves every step.
    SciMLBase.derivative_discontinuity!(integrator, !integrator.opts.save_everystep)
    return
end
