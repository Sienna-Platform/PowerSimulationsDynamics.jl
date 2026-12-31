# Blocks that change their equations when a quantity passes a limit, such as the timer of a field
# current limiter or a loop that stops at a low voltage. A side tells if a quantity is above its
# limit. During a run, only the events change the sides, so a trial step of a solver cannot do it.

_has_sides(::Union{PSY.DynamicInjection, PSY.DynamicComponent}) = false
_has_sides(::PSY.EX4VSA) = true
# A negative PSSON disables the switch
_has_sides(pss::PSY.PSS2C) = last(PSY.get_PSS_Hysteresis_param(pss)) >= 0.0

# Parts of a device that can have sides. A device can also have sides of its own.
_get_parts(device::PSY.DynamicInjection) = (device,)
_get_parts(generator::PSY.DynamicGenerator) = (
    PSY.get_excitation_system_dynamics(generator),
    PSY.get_power_system_stabilizer_dynamics(generator),
    generator,
)
_get_parts(inverter::PSY.DynamicInverter) = (
    PSY.get_active_power_control(inverter),
    PSY.get_reactive_power_control(inverter),
    PSY.get_inner_control(inverter),
    PSY.get_converter(inverter),
    PSY.get_reference_frame_rotation(inverter),
    inverter,
)

_get_switched_components(device::PSY.DynamicInjection) =
    filter(_has_sides, _get_parts(device))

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

################################### Stop at a low voltage ##################################

# Parts that stop below the voltage `V_frz`: an integrator of the plant control, the integrator of
# the phase-locked loop of REGC_C, and the angle of a `LimitedPLL`
const FreezingBlock = Union{
    PlantReactiveControl,
    PSY.RenewableEnergyConverterTypeC,
    PSY.LimitedPLL,
}

_has_sides(block::FreezingBlock) = PSY.get_V_frz(block) > 0.0
# Without its output, the plant control has no effect
_has_sides(control::PlantReactiveControl) =
    _uses_plant(control) && PSY.get_V_frz(control) > 0.0

# The plant control measures its bus, without a filter and without the line drop compensation.
function _measure(wrapper::DynamicWrapper, ::PlantReactiveControl, inputs, x)
    ix = get_bus_ix(wrapper)
    return hypot(x[ix], x[ix + get_bus_count(inputs)])
end

_measure(wrapper::DynamicWrapper, ::PSY.RenewableEnergyConverterTypeC, inputs, x) =
    x[get_global_index(wrapper)[:Vmeas]]

function _measure(wrapper::DynamicWrapper, ::PSY.LimitedPLL, inputs, x)
    inner_vars = _evaluate_device(wrapper, inputs, x).inner_vars
    return hypot(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var])
end

_find_sides(block::FreezingBlock, V, _) = (V < PSY.get_V_frz(block),)

_get_margins(block::FreezingBlock, V, _) = (V - PSY.get_V_frz(block),)

# The voltage V_frz itself does not stop the block.
_get_flags(::FreezingBlock, _) = (true,)

# A device can have all three, each with its own voltage
_get_freeze_key(::PlantReactiveControl) = "plant_freeze"
_get_freeze_key(::PSY.RenewableEnergyConverterTypeC) = "converter_freeze"
_get_freeze_key(::PSY.LimitedPLL) = "pll_freeze"

# Only a run holds the side. Without it, the block does not stop.
_get_sides(wrapper::DynamicWrapper, block::FreezingBlock) =
    get(get_ext(wrapper), _get_freeze_key(block), nothing)::Union{Nothing, Tuple{Bool}}
_hold_sides!(wrapper::DynamicWrapper, block::FreezingBlock, sides) =
    get_ext(wrapper)[_get_freeze_key(block)] = sides
_release_sides!(wrapper::DynamicWrapper, block::FreezingBlock) =
    _hold_sides!(wrapper, block, nothing)
_get_idle_sides(::DynamicWrapper, ::FreezingBlock) = (false,)

_is_frozen(wrapper::DynamicWrapper, block::FreezingBlock) =
    _get_sides(wrapper, block) === (true,)

################################### Steps of an event #####################################

# Methods for a block that needs them. The defaults do nothing.

# A block with a timer also gets the time `t`
_find_sides(component, measured, sides, t) = _find_sides(component, measured, sides)

# Times when these sides end without a crossing. The solver stops there, from the turn to these
# sides, so the sides at the start of a run have none.
_get_end_times(component, sides) = ()
# Parameters with the delays to these times, in the same order. A constant delay is `nothing`.
_get_delays(component) = ()

# Sides that have a margin. A block can keep a value after them, such as a held output.
_get_flags(component, sides) = sides

# Keep a value of the state `x` before the network changes
_keep_value!(wrapper, component, inputs, x) = nothing

# True if the block takes these sides only after the last solution of the network
_turns_last(component, sides) = false

# Set the states in `x` of a block that turned last. The outputs that act on the network must not
# change, because it has no new solution.
_set_states!(wrapper, component, inputs, x) = nothing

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
Blocks whose sides are not those of the state `x` at the time `t`, with the correct sides.
"""
function _find_wrong_sides(
    inputs::SimulationInputs,
    x,
    t,
    blocks = _get_switched_blocks(inputs),
)
    # The states of a tripped machine are zero, and they are not a measurement.
    connected = filter(((wrapper, _),) -> get_connection_status(wrapper) == 1.0, blocks)
    correct = map(connected) do (wrapper, component)
        measured = _measure(wrapper, component, inputs, x)
        sides = _find_sides(component, measured, _get_sides(wrapper, component), t)
        return (wrapper, component, sides)
    end
    return filter(
        ((wrapper, component, sides),) -> _get_sides(wrapper, component) !== sides,
        correct,
    )
end

function _keep_values!(integrator)
    for (wrapper, component) in _get_switched_blocks(integrator.p)
        get_connection_status(wrapper) == 1.0 || continue
        _keep_value!(wrapper, component, integrator.p, integrator.u)
    end
    return
end

function _turn!(integrator, sim::Simulation, wrapper::DynamicWrapper, component, sides)
    _record_turn!(sim.recorder, wrapper, component, sides, integrator.t)
    _hold_sides!(wrapper, component, sides)
    foreach(time -> _add_stop!(integrator, time, sim), _get_end_times(component, sides))
    changes = _get_side_changes(wrapper, component)
    push!(changes, (integrator.t, sides))
    _check_turns(changes, integrator.t, wrapper, component)
    return
end

# More turns of one block in one second of the simulation can be a run without an end, and the option
# `maxiters` of the solvers does not count them. A usual sample time of 1 ms stays far below.
const MAX_TURNS_PER_SECOND = 10_000

function _check_turns(changes, t, wrapper::DynamicWrapper, component)
    first_turn = length(changes) - MAX_TURNS_PER_SECOND
    first_turn > 0 && t - first(changes[first_turn]) <= 1.0 || return
    error(
        "The simulation stops at $(PSY.get_name(wrapper)): its $(nameof(typeof(component))) changed its equations more than $MAX_TURNS_PER_SECOND times in one second, up to the time $t s. Either the block does not settle, or the perturbations change it too often. Check its limits, gains and time constants, and the times of the perturbations.",
    )
end

"""
Give each block the sides of the present state, except those that turn last. The result is true if
one of them changed.
"""
function _correct_sides!(integrator, sim::Simulation)
    wrong = filter(
        ((_, component, sides),) -> !_turns_last(component, sides),
        _find_wrong_sides(integrator.p, integrator.u, integrator.t),
    )
    foreach(block -> _turn!(integrator, sim, block...), wrong)
    return !isempty(wrong)
end

"""
Give the blocks that turn last their sides and their states, after the last solution of the network.
The network has no new solution after it, so the current of these devices must not change.
"""
function _correct_last_sides!(integrator, sim::Simulation)
    wrong = _find_wrong_sides(integrator.p, integrator.u, integrator.t)
    for (wrapper, component, sides) in wrong
        _turn!(integrator, sim, wrapper, component, sides)
        _set_states!(wrapper, component, integrator.p, integrator.u)
    end
    return
end

"""
Hold the sides of a run that starts at the state `x0` and the time `t0`. A block that already has
sides keeps them, and the start of the run corrects them with an event.
"""
function _hold_start_sides!(inputs::SimulationInputs, x0, t0)
    for (wrapper, component) in _get_switched_blocks(inputs)
        sides = _get_sides(wrapper, component)
        if isnothing(sides)
            measured = _measure(wrapper, component, inputs, x0)
            sides = _find_sides(component, measured, nothing, t0)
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
        return _find_sides(component, measured, get_sides(wrapper, component), 0.0)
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
    flags = _get_flags(component, sides)
    # The solver does not see a crossing that starts at zero, so a zero keeps its side. A
    # tripped machine keeps its sides too.
    out .= ifelse.(flags, floatmin(), -floatmin())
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
    lengths = [length(_get_flags(block[2], _get_idle_sides(block...))) for block in blocks]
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
        _record_crossings!(sim.recorder, blocks, ranges, crossings)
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
