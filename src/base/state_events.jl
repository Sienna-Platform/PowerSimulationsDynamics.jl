# Events that act when a condition on the states becomes true

"""
The perturbations of the simulation, and in the place of each [`StateEvent`](@ref) those that its
action returns at the start.
"""
_get_possible_perturbations(sim::Simulation) = Perturbation[
    possible for pert in sim.perturbations for
    possible in _get_possible_perturbations(sim, pert)
]
_get_possible_perturbations(::Simulation, pert::Perturbation) = [pert]
_get_possible_perturbations(sim::Simulation, event::StateEvent) =
    _call_action(event, first(get_tspan(sim)), get_initial_conditions(sim))

"""
Check a [`StateEvent`](@ref) and add it to the queue. It has no planned time.
"""
function get_events(sim::Simulation, event::StateEvent)
    margin = _get_margin_function(sim, event)
    # The action must be valid at each time of the simulation.
    x0 = get_initial_conditions(sim)
    for time in get_tspan(sim), pert in _call_action(event, time, x0)
        _get_action_events(sim, pert, time)
    end
    push!(sim.event_queue.state_events, ActiveStateEvent(event, margin, Inf, false))
    return Tuple{Float64, Function}[]
end

"""
Function of the states and the time that is larger than zero while the condition is true.
"""
function _get_margin_function(sim::Simulation, event::StateEvent)
    inputs = get_simulation_inputs(sim)
    name, signal = event.output.component, event.output.signal
    output = _output_function(sim, get_initial_conditions(sim), event.output)
    device = filter(w -> PSY.get_name(w) == name, get_dynamic_injectors(inputs))
    if signal == :τm && any(w -> !isnothing(get_delays(get_device(w))), device)
        throw(
            IS.ConflictingInputsError(
                "A StateEvent cannot use the mechanical torque of $name, because its governor has a delay.",
            ),
        )
    end
    direction = event.is_above ? 1.0 : -1.0
    return function (x, t)
        # The states of a tripped device are zero, and they are not a measurement.
        any(w -> get_connection_status(w) < 1.0, device) && return -1.0
        update_input_signals!(inputs, t)
        return direction * (output(x) - event.limit)
    end
end

_check_action(::Perturbation) = nothing
_check_action(pert::Union{InputSignal, StateEvent}) = throw(
    IS.ConflictingInputsError(
        "The action of a StateEvent cannot be the perturbation $(nameof(typeof(pert))), because the build of the simulation must know it.",
    ),
)
_check_action(other) = throw(
    IS.ConflictingInputsError(
        "The action of a StateEvent must return a perturbation, and it returned a value of type $(typeof(other)).",
    ),
)

"""
Vector of the perturbations that the action of a state event returns for `time` and the state `x`.
"""
function _call_action(event::StateEvent, time::Float64, x::Vector{Float64})
    # A second argument with a default value is not the state.
    takes_time = applicable(event.action, time)
    takes_time || applicable(event.action, time, x) ||
        throw(
            IS.ConflictingInputsError(
                "The action of a StateEvent must accept the time, `t -> ...`, or the time and the state, `(t, x) -> ...`.",
            ),
        )
    perts = vcat(takes_time ? event.action(time) : event.action(time, copy(x)))
    foreach(_check_action, perts)
    return perts
end

"""
Events of a perturbation that a state event starts at `time`.
"""
function _get_action_events(sim::Simulation, pert::Perturbation, time::Float64)
    events = get_events(sim, pert)
    if any(event -> isnothing(last(event)), events)
        throw(
            IS.ConflictingInputsError(
                "The $(nameof(typeof(pert))) of a StateEvent has no effect, because its device is unavailable.",
            ),
        )
    end
    # A time `NaN` also fails this comparison.
    if !all(event -> first(event) >= time - EVENT_TIME_TOLERANCE, events)
        throw(
            IS.ConflictingInputsError(
                "The action of a StateEvent received the time $time and returned a $(nameof(typeof(pert))) at an earlier time or at the time NaN. Use the time that the action receives, such as `t -> GeneratorTrip(t, device)`.",
            ),
        )
    end
    return events
end

"""
Start or stop the timer of a state event.
"""
function _set_condition!(
    integrator,
    active::ActiveStateEvent,
    is_true::Bool,
    sim::Simulation,
)
    if active.has_acted || is_true == isfinite(active.time)
        return
    end
    active.time = is_true ? integrator.t + active.event.delay : Inf
    if is_true
        _record_timer!(sim.recorder, active, integrator.t)
        _add_stop!(integrator, active.time, sim)
    end
    return
end

# A true condition stays true within the rounding error of its crossing.
function _is_condition_wrong(active::ActiveStateEvent, u, t)
    active.has_acted && return false
    margin = active.margin(u, t)
    return isfinite(active.time) ? margin < -CONDITION_TOLERANCE : margin > 0.0
end

"""
Update the timers after a jump, which can take a condition over its limit without a crossing.
"""
function _check_conditions!(integrator, sim::Simulation)
    for active in sim.event_queue.state_events
        if _is_condition_wrong(active, integrator.u, integrator.t)
            _set_condition!(integrator, active, !isfinite(active.time), sim)
        end
    end
    return
end

"""
Add the events of the perturbations that an action returned at `time` to the queue. The result is
true if one of them acts before the end.
"""
function _add_changes!(
    integrator,
    active::ActiveStateEvent,
    perts,
    time::Float64,
    sim::Simulation,
)
    t_end = last(get_tspan(sim))
    has_changes = false
    for (ix, pert) in enumerate(perts),
        (event_time, affect) in _get_action_events(sim, pert, time)

        if event_time > t_end && !_is_due(event_time, integrator.t)
            _warn_after_end(event_time, t_end)
            continue
        end
        change_time = max(event_time, integrator.t)
        change = (change_time, affect, pert)
        push!(sim.event_queue.changes, change)
        _record_plan!(sim.recorder, change, active, ix, time)
        _add_stop!(integrator, change_time, sim)
        has_changes = true
    end
    return has_changes
end

function _run_action!(integrator, active::ActiveStateEvent, sim::Simulation)
    active.has_acted = true
    active.time = Inf
    _record_action!(sim.recorder, active)
    perts = _call_action(active.event, integrator.t, integrator.u)
    if _add_changes!(integrator, active, perts, integrator.t, sim)
        push!(sim.event_queue.acted, active.event => integrator.t)
    end
    return
end

"""
Callback that stops the solver when the output of a state event crosses its limit.
"""
function _get_crossing_callback(
    sim::Simulation,
    active::ActiveStateEvent,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
)
    function condition(u, t, integrator)
        active.has_acted && return -1.0
        margin = active.margin(u, t)
        # The solver does not see a crossing that starts at zero, so a zero keeps its side.
        iszero(margin) || return margin
        return isfinite(active.time) ? floatmin() : -floatmin()
    end
    function cross!(integrator, is_true)
        _correct_saved_derivative!(integrator, model)
        _set_condition!(integrator, active, is_true, sim)
        _apply_event!(integrator, [], sim, model, jacobian)
        return
    end
    return SciMLBase.ContinuousCallback(
        condition,
        integrator -> cross!(integrator, true),
        integrator -> cross!(integrator, false);
        # The time after the crossing, where the condition already changed.
        rootfind = SciMLBase.RightRootFind,
        abstol = CONDITION_TOLERANCE,
    )
end
