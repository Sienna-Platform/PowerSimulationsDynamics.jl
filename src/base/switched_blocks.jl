# Blocks that change their equations when a quantity passes a limit: the timer of a delayed field
# current limiter, and the output of a PSS2C. A side tells if a quantity is above its limit. During
# a run, only the events change the sides, so a trial step of a solver cannot do it.

_has_sides(::PSY.DynamicComponent) = false
_has_sides(::PSY.EX4VSA) = true
# A negative PSSON disables the switch
_has_sides(pss::PSY.PSS2C) = last(PSY.get_PSS_Hysteresis_param(pss)) >= 0.0

_get_switched_components(::PSY.DynamicInjection) = ()
_get_switched_components(generator::PSY.DynamicGenerator) = filter(
    _has_sides,
    (
        PSY.get_excitation_system_dynamics(generator),
        PSY.get_power_system_stabilizer_dynamics(generator),
    ),
)

_get_switched_blocks(inputs::SimulationInputs) = [
    (wrapper, component) for wrapper in get_dynamic_injectors(inputs) for
    component in _get_switched_components(get_device(wrapper))
]

################################## Field current limiter ##################################

# Field current above `Iflim + d`, field current above `Iflim`, and timer above zero. The first two
# change the rate of the timer, and the limiter acts while the timer is above zero.
const LimiterSides = NTuple{3, Bool}

"""
Distance of the three quantities to their limits, at the state vector `x` of the system.
"""
function _measure(wrapper::DynamicWrapper, avr::PSY.EX4VSA, inputs::SimulationInputs, x)
    device = _evaluate_device(wrapper, inputs, x)
    overcurrent = device.inner_vars[Xad_Ifd_var] - PSY.get_Iflim(avr)
    return (overcurrent - PSY.get_d(avr), overcurrent, x[get_global_index(wrapper)[:oel]])
end

_find_sides(::PSY.EX4VSA, (above_band, overcurrent, timer), _) =
    (above_band >= 0.0, overcurrent >= 0.0, timer > 0.0)
_get_margins(::PSY.EX4VSA, measured, _) = measured

# Only a run holds the sides. Without them, the states give the sides.
_get_sides(wrapper::DynamicWrapper, ::PSY.EX4VSA) =
    get(get_ext(wrapper), "limiter_sides", nothing)::Union{Nothing, LimiterSides}
_hold_sides!(wrapper::DynamicWrapper, ::PSY.EX4VSA, sides) =
    get_ext(wrapper)["limiter_sides"] = sides
_release_sides!(wrapper::DynamicWrapper, avr::PSY.EX4VSA) =
    _hold_sides!(wrapper, avr, nothing)

_get_sides(wrapper::DynamicWrapper, avr::PSY.EX4VSA, measured) =
    something(_get_sides(wrapper, avr), _find_sides(avr, measured, nothing))

# While a build looks for the steady state, the timer waits and the limiter is off
_get_idle_sides(::DynamicWrapper, ::PSY.EX4VSA) = (true, false, false)

################################### Output of a PSS2C ####################################

_is_output_on(pss::PSY.PSS2C) = PSY.get_hysteresis_binary_logic(pss) == 1

"""
Electric power of the machine in per unit of its base, as the stabilizer measures it.
"""
function _measure(wrapper::DynamicWrapper, ::PSY.PSS2C, inputs::SimulationInputs, x)
    return _evaluate_device(wrapper, inputs, x).inner_vars[Pe_var]
end

# The output turns on at PSSON and off at PSSOFF. Between them it keeps its side.
function _find_sides(pss::PSY.PSS2C, power, (is_on,))
    power_off, power_on = PSY.get_PSS_Hysteresis_param(pss)
    return (power >= power_on || (is_on && power > power_off),)
end

function _get_margins(pss::PSY.PSS2C, power, (is_on,))
    power_off, power_on = PSY.get_PSS_Hysteresis_param(pss)
    return (power - (is_on ? min(power_off, power_on) : power_on),)
end

# The component keeps the side, also after a run
_get_sides(::DynamicWrapper, pss::PSY.PSS2C) = (_is_output_on(pss),)
_hold_sides!(::DynamicWrapper, pss::PSY.PSS2C, (is_on,)) =
    PSY.set_hysteresis_binary_logic!(pss, Int(is_on))
_release_sides!(::DynamicWrapper, ::PSY.PSS2C) = nothing

# Unless the user changed the side after the run
function _return_to_start_side!(wrapper::DynamicWrapper, pss::PSY.PSS2C)
    changes = _get_side_changes(wrapper, pss)
    isempty(changes) && return
    _get_sides(wrapper, pss) == last(last(changes)) || return
    _hold_sides!(wrapper, pss, last(first(changes)))
    return
end

_get_idle_sides(wrapper::DynamicWrapper, pss::PSY.PSS2C) = _get_sides(wrapper, pss)

####################################### All blocks ########################################

_get_changes_key(component) = "sides of $(nameof(typeof(component)))"

"""
Times when the sides of a block changed, and its new sides. The first entry is the start of the
last run.
"""
_get_side_changes(wrapper::DynamicWrapper, component) =
    get(get_ext(wrapper), _get_changes_key(component), ())

function _get_start_sides(wrapper::DynamicWrapper, component)
    changes = _get_side_changes(wrapper, component)
    return isempty(changes) ? _get_sides(wrapper, component) : last(first(changes))
end

function _get_end_sides(wrapper::DynamicWrapper, component)
    changes = _get_side_changes(wrapper, component)
    return isempty(changes) ? _get_sides(wrapper, component) : last(last(changes))
end

"""
Blocks whose sides are not those of the state `x`, with the correct sides.
"""
function _find_wrong_sides(
    inputs::SimulationInputs,
    x,
    blocks = _get_switched_blocks(inputs),
)
    # The states of a tripped machine are zero, and they are not a measurement.
    connected = filter(((wrapper, _),) -> get_connection_status(wrapper) == 1.0, blocks)
    correct = map(connected) do (wrapper, component)
        measured = _measure(wrapper, component, inputs, x)
        sides = _find_sides(component, measured, _get_sides(wrapper, component))
        return (wrapper, component, sides)
    end
    return filter(
        ((wrapper, component, sides),) -> _get_sides(wrapper, component) !== sides,
        correct,
    )
end

function _turn!(integrator, wrapper::DynamicWrapper, component, sides)
    _hold_sides!(wrapper, component, sides)
    changes = _get_side_changes(wrapper, component)
    push!(changes, (integrator.t, sides))
    _check_turns(changes, integrator.t, wrapper, component)
    return
end

# More turns of one block in one second of the simulation can be a run without an end, and the option
# `maxiters` of the solvers does not count them.
const MAX_TURNS_PER_SECOND = 10_000

function _check_turns(changes, t, wrapper::DynamicWrapper, component)
    first_turn = length(changes) - MAX_TURNS_PER_SECOND
    first_turn > 0 && t - first(changes[first_turn]) <= 1.0 || return
    error(
        "The simulation stops at $(PSY.get_name(wrapper)): its $(nameof(typeof(component))) changed its equations more than $MAX_TURNS_PER_SECOND times in one second, up to the time $t s. Either the block does not settle, or the perturbations change it too often. Check its limits, gains and time constants, and the times of the perturbations.",
    )
end

"""
Give each block the sides of the present state. The result is true if one of them changed.
"""
function _correct_sides!(integrator)
    wrong = _find_wrong_sides(integrator.p, integrator.u)
    foreach(block -> _turn!(integrator, block...), wrong)
    return !isempty(wrong)
end

"""
Hold the sides of a run that starts at the state `x0`. A block that already has sides keeps them, and
the start of the run corrects them with an event.
"""
function _hold_start_sides!(inputs::SimulationInputs, x0)
    for (wrapper, component) in _get_switched_blocks(inputs)
        sides = _get_sides(wrapper, component)
        if isnothing(sides)
            sides =
                _find_sides(component, _measure(wrapper, component, inputs, x0), nothing)
            _hold_sides!(wrapper, component, sides)
        end
        get_ext(wrapper)[_get_changes_key(component)] = [(-Inf, sides)]
    end
    return
end

# A block that keeps its side after a run must go back to the first one before the next run.
_return_to_start_side!(wrapper, component) = nothing
_return_to_start_sides!(inputs::SimulationInputs) =
    foreach(block -> _return_to_start_side!(block...), _get_switched_blocks(inputs))

_release_sides!(inputs::SimulationInputs) =
    foreach(block -> _release_sides!(block...), _get_switched_blocks(inputs))

# Call `f` with the sides that `choose` gives, and then give back the present sides
function _with_sides(choose, f, inputs::SimulationInputs)
    blocks = _get_switched_blocks(inputs)
    present = map(block -> _get_sides(block...), blocks)
    try
        foreach(block -> _hold_sides!(block..., choose(block...)), blocks)
        return f()
    finally
        foreach((block, sides) -> _hold_sides!(block..., sides), blocks, present)
    end
end

_with_idle_sides(f, inputs::SimulationInputs) = _with_sides(_get_idle_sides, f, inputs)

# Call `f` with the sides at the state `x`, which `get_sides` gives where `x` does not tell them
_with_sides_at(get_sides, f, inputs::SimulationInputs, x) =
    _with_sides(f, inputs) do wrapper, component
        measured = _measure(wrapper, component, inputs, x)
        return _find_sides(component, measured, get_sides(wrapper, component))
    end

"""
Call `f` with the sides of a run that starts at the state `x`.
"""
_with_start_sides(f, inputs::SimulationInputs, x) =
    _with_sides_at(_get_start_sides, f, inputs, x)

"""
Call `f` with the sides of a run that ends at the state `x`.
"""
_with_end_sides(f, inputs::SimulationInputs, x) =
    _with_sides_at(_get_end_sides, f, inputs, x)

# Write the distances of a block to its sides. The solver sees a change of sign.
function _write_margins!(out, wrapper::DynamicWrapper, component, inputs, x)
    sides = _get_sides(wrapper, component)
    # The solver does not see a crossing that starts at zero, so a zero keeps its side. A
    # tripped machine keeps its sides too.
    out .= ifelse.(sides, floatmin(), -floatmin())
    get_connection_status(wrapper) < 1.0 && return
    measured = _measure(wrapper, component, inputs, x)
    margins = _get_margins(component, measured, sides)
    out .= ifelse.(iszero.(margins), out, margins)
    return
end

"""
Callback that stops the solver when a side of one of the blocks changes. All the blocks are in one
callback, because the solver interpolates all the states for each callback.
"""
function _get_side_callback(
    sim::Simulation,
    blocks,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
)
    lengths = [length(_get_idle_sides(block...)) for block in blocks]
    ends = cumsum(lengths)
    ranges = map((n, last) -> (last - n + 1):last, lengths, ends)
    function condition!(out, x, t, integrator)
        for (block, range) in zip(blocks, ranges)
            _write_margins!(view(out, range), block..., integrator.p, x)
        end
        return
    end
    function affect!(integrator, crossings)
        _correct_saved_derivative!(integrator, model)
        _apply_event!(integrator, [], sim, model, jacobian)
        return
    end
    return SciMLBase.VectorContinuousCallback(
        condition!,
        affect!,
        last(ends);
        # The time after the crossing, where the side already changed
        rootfind = SciMLBase.RightRootFind,
        abstol = CONDITION_TOLERANCE,
    )
end
