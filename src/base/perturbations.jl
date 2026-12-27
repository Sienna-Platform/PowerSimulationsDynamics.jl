"""
Throw an error for a perturbation that adds or cuts a current at a differentiated bus.
"""
function _check_differentiated_bus(
    inputs::SimulationInputs,
    bus_ix::Int,
    pert::Perturbation,
)
    for bus in get_differentiated_buses(inputs)
        bus.bus_ix == bus_ix && _throw_differentiated_bus(bus, pert)
    end
    return
end

_throw_differentiated_bus(bus::AlgebraicBus, pert::Perturbation) = throw(
    IS.ConflictingInputsError(
        "The $(nameof(typeof(pert))) cannot act at the bus $(bus.number). The bus has no capacitance and no conductance, so the derivatives of the currents of its dynamic branches and devices give its voltage, and the perturbation would cut or add a current at once. Use another bus, such as the other side of a transformer, or give this bus a capacitance, such as the charging of a line.",
    ),
)

"""
    BusFault(time::Float64, clearing_time::Float64, bus::Int; r::Float64 = 0.0, x::Float64 = 0.0)

A three-phase fault: a shunt of impedance `r + jx` from a bus to ground, removed at the clearing time.
Use a [`BranchTrip`](@ref) at the clearing time to clear the fault with the trip of a line.

The impedance cannot be zero, because a bolted fault has no finite admittance. An impedance of 1e-4 per unit gives almost the same currents.
A [`NetworkSwitch`](@ref) during the fault does not clear it.
The fault is an event between phasors, so its current stops at the clearing time.

# Arguments:

- `time::Float64` : Defines when the fault starts. It must be later than the start of the simulation
- `clearing_time::Float64` : Defines when the fault ends. It must be later than `time`
- `bus::Int` : Number of the bus in the `System`
- `r::Float64` : Fault resistance in per unit on the system base
- `x::Float64` : Fault reactance in per unit on the system base
"""
struct BusFault <: Perturbation
    time::Float64
    clearing_time::Float64
    bus::Int
    r::Float64
    x::Float64
    function BusFault(time, clearing_time, bus; r = 0.0, x = 0.0)
        if !(clearing_time > time)
            throw(
                IS.ConflictingInputsError(
                    "The clearing time of a BusFault must be later than its time, and they are $clearing_time and $time.",
                ),
            )
        end
        if !(0.0 <= r < Inf && 0.0 <= x < Inf)
            throw(
                IS.ConflictingInputsError(
                    "The impedance of a BusFault cannot be negative or infinite, and it is r = $r, x = $x.",
                ),
            )
        end
        if iszero(r) && iszero(x)
            throw(
                IS.ConflictingInputsError(
                    "The impedance of a BusFault cannot be zero. For a bolted fault, use a small value such as r = 1e-4.",
                ),
            )
        end
        return new(time, clearing_time, bus, r, x)
    end
end

function _get_fault_bus_ix(
    fault::BusFault,
    lookup::Dict{Int, Int},
    network_reduction_data::PNM.NetworkReductionData,
)
    haskey(lookup, fault.bus) && return lookup[fault.bus]
    buses = sort!(collect(keys(lookup)))
    kept = PNM.get_mapped_bus_number(network_reduction_data, fault.bus)
    advice = if kept == fault.bus
        ""
    else
        " A network reduction merged it into the bus $kept, so put the fault there."
    end
    throw(
        IS.ConflictingInputsError(
            "The bus $(fault.bus) of a BusFault is not in the network of the simulation, which has $(length(buses)) buses, such as $(join(first(buses, 3), ", ")).$advice",
        ),
    )
end

"""
    mutable struct ControlReferenceChange <: Perturbation
        time::Float64
        device::[`PowerSystems.DynamicInjection`](@extref)
        signal::Symbol
        ref_value::Float64
    end

A ControlReferenceChange allows to change the reference setpoint provided by a generator/inverter.

The value replaces the setpoint, and the signal of a stabilizer is added to the new `V_ref`. For a step, start from the setpoint of the initial equilibrium, such as `get_V_ref(avr) + 0.01`. [`Simulation!`](@ref) writes this setpoint in the `System`.

# Arguments:

- `time::Float64` : Defines when the Control Reference Change will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.DynamicInjection}` : Dynamic device ([`PowerSystems.DynamicInjection`](@extref))
- `signal::Symbol` : determines which reference setpoint will be modified. The accepted signals are:
    - `:P_ref`: Modifies the active power reference setpoint.
    - `:V_ref`: Modifies the voltage magnitude reference setpoint (if used).
    - `:Q_ref`: Modifies the reactive power reference setpoint (if used).
    - `:ω_ref`: Modifies the frequency setpoint (if used).
  The build gives a warning for a signal that has no effect at the start of the simulation.
- `ref_value::Float64` : New value, in per unit. A power is on the base power of the dynamic device.
"""
mutable struct ControlReferenceChange <: Perturbation
    time::Float64
    device::PSY.DynamicInjection
    signal::Symbol
    ref_value::Float64

    function ControlReferenceChange(
        time::Float64,
        device::PSY.DynamicInjection,
        signal::Symbol,
        ref_value::Float64,
    )
        if signal ∉ ACCEPTED_CONTROL_REFS
            error("Signal $signal not accepted as a control reference change")
        end
        new(time, device, signal, ref_value)
    end
end

function _is_same_device(
    device1::DynamicWrapper{T},
    device2::T,
) where {T <: PSY.DynamicInjection}
    return PSY.get_name(device1) == PSY.get_name(device2)
end

function _is_same_device(
    ::DynamicWrapper{T},
    ::U,
) where {T <: PSY.DynamicInjection, U <: PSY.DynamicInjection}
    return false
end

function _find_device_index(inputs::SimulationInputs, device::PSY.DynamicInjection)
    wrapped_devices = get_dynamic_injectors(inputs)
    wrapped_device_ixs = findall(x -> _is_same_device(x, device), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    end
    return wrapped_device_ixs[1]
end

function _is_same_device(
    device1::StaticWrapper{T},
    device2::U,
) where {T <: PSY.StaticInjection, U <: PSY.StaticInjection}
    if T != U
        return false
    end
    if PSY.get_name(device1) == PSY.get_name(device2)
        return true
    elseif PSY.get_name(device1) != PSY.get_name(device2)
        return false
    else
        error("comparison failed for $device1 and $device2")
    end
end

function _find_device_index(inputs::SimulationInputs, device::PSY.StaticInjection)
    wrapped_devices = get_static_injectors(inputs)
    wrapped_device_ixs = findall(x -> _is_same_device(x, device), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    end
    return wrapped_device_ixs[1]
end

# `warned` has the names of the devices that already have this warning, `NetworkSwitch`,
# `ReferenceBus` and the references that `_warn_reference_use` looked at.
_check_reference_change(::Perturbation, inputs, x0, warned) = nothing
function _check_reference_change(pert::ControlReferenceChange, inputs, x0, warned)
    wrapper = get_dynamic_injectors(inputs)[_find_device_index(inputs, pert.device)]
    # A device uses no reference after its trip.
    get_connection_status(wrapper) < 1.0 ||
        _with_idle_sides(inputs) do
            _warn_reference_use(wrapper, inputs, x0, pert, warned)
        end
    return _check_reference_change(pert.device, pert, warned)
end
_check_reference_change(::PSY.DynamicInjection, pert, warned) = nothing
_check_reference_change(inverter::PSY.DynamicInverter, pert, warned) =
    _check_reference_change(PSY.get_inner_control(inverter), pert, warned)
_check_reference_change(::PSY.InnerControl, pert, warned) = nothing
function _check_reference_change(::PSY.RECurrentControlB, pert, warned)
    name = PSY.get_name(pert.device)
    pert.signal == :P_ref && pert.ref_value < 0.0 && name ∉ warned || return
    push!(warned, name)
    @warn "Device $name: the ControlReferenceChange at $(pert.time) s sets `P_ref` = $(pert.ref_value), and RECurrentControlB cannot take active power from the network. The lower limit of its active current is zero."
    return
end

# A warning and not an error, because a limit that hides a reference at the start can release it.
function _warn_reference_use(wrapper, inputs, x0, pert, warned)
    name = PSY.get_name(wrapper)
    label = "$name $(repr(pert.signal))"
    label in warned && return
    push!(warned, label)
    acts(signal) = !isnothing(_first_effective_step(wrapper, inputs, x0, signal))
    acts(pert.signal) && return
    acting = filter(acts, ACCEPTED_CONTROL_REFS)
    @warn "Device $name: the ControlReferenceChange at $(pert.time) s sets $(repr(pert.signal)), which has no effect at the start of the simulation. The references that act at the start: $(isempty(acting) ? "none" : join(repr.(acting), ", "))."
    return
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::ControlReferenceChange)
    wrapped_device_ix = _find_device_index(inputs, pert.device)
    return (integrator) -> begin
        wrapped_device = get_dynamic_injectors(integrator.p)[wrapped_device_ix]
        @debug "Changing $(PSY.get_name(wrapped_device)) $(pert.signal) to $(pert.ref_value)"
        getfield(wrapped_device, pert.signal)[] = pert.ref_value
        return
    end
end

"""
    mutable struct SourceBusVoltageChange <: Perturbation
        time::Float64
        device::PSY.Source
        signal::Symbol
        ref_value::Float64
    end

A `SourceBusVoltageChange` allows to change the reference setpoint provided by a voltage source.

# Arguments:

- `time::Float64` : Defines when the Control Reference Change will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.Source}` : Voltage source device ([`PowerSystems.Source`](@extref))
- `signal::Symbol` : determines which reference setpoint will be modified. The accepted signals are:
    - :V_ref Modifies the internal voltage magnitude reference setpoint.
    - :θ_ref  Modifies the internal voltage angle reference setpoint.
- `ref_value::Float64` : User defined value for setpoint reference.
"""
mutable struct SourceBusVoltageChange <: Perturbation
    time::Float64
    device::PSY.Source
    signal::Symbol
    ref_value::Float64
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::SourceBusVoltageChange)
    wrapped_device_ix = _find_device_index(inputs, pert.device)
    if !(pert.signal in (:V_ref, :θ_ref))
        throw(
            IS.ConflictingInputsError(
                "A SourceBusVoltageChange accepts the signals :V_ref and :θ_ref, and not $(repr(pert.signal)).",
            ),
        )
    end
    return (integrator) -> begin
        wrapped_device = get_static_injectors(integrator.p)[wrapped_device_ix]
        if pert.signal == :V_ref
            set_V_ref(wrapped_device, pert.ref_value)
        else
            set_θ_ref(wrapped_device, pert.ref_value)
        end
        return
    end
end

"""
    mutable struct GeneratorTrip <: Perturbation
        time::Float64
        device::[`PowerSystems.DynamicInjection`](@extref)
    end

A `GeneratorTrip` allows to disconnect a Dynamic Generation unit from the system at a specified time.

# Arguments:

- `time::Float64` : Defines when the Generator Trip will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.DynamicInjection}` : Device to disconnect ([`PowerSystems.DynamicInjection`](@extref))
"""
mutable struct GeneratorTrip <: Perturbation
    time::Float64
    device::PSY.DynamicInjection
end

# After the trip the speed of the unit is zero, so all the phasors turn in a frame that stands still.
_warn_reference_trip(::Perturbation, ::SimulationInputs, warned) = nothing
function _warn_reference_trip(pert::GeneratorTrip, inputs::SimulationInputs, warned)
    device = get_dynamic_injectors(inputs)[_find_device_index(inputs, pert.device)]
    frame_ix = get_global_vars_update_pointers(inputs)[GLOBAL_VAR_SYS_FREQ_INDEX]
    frame_ix in get_ix_range(device) && "ReferenceBus" ∉ warned || return
    push!(warned, "ReferenceBus")
    @warn "The network frame has the speed of $(PSY.get_name(device)), which a GeneratorTrip disconnects. The results stay correct, but the solver can need some hundred times more steps after the trip. Use `frequency_reference = CenterOfInertia()` in the Simulation."
    return
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::GeneratorTrip)
    wrapped_device_ix = _find_device_index(inputs, pert.device)
    bus_ix = get_bus_ix(get_dynamic_injectors(inputs)[wrapped_device_ix])
    _check_differentiated_bus(inputs, bus_ix, pert)
    return integrator ->
        _trip_unit!(integrator, get_dynamic_injectors(integrator.p)[wrapped_device_ix])
end

function _trip_unit!(integrator, unit::DynamicWrapper)
    ix_range = get_ix_range(unit)
    @debug "Changing connection status $(PSY.get_name(unit)), setting states $ix_range to 0.0"
    integrator.u[ix_range] .= 0.0
    set_connection_status(unit, 0)
    return
end

"""
    PerturbState(time::Float64, state::Tuple{String, Symbol}, value::Float64; is_absolute = false)
    PerturbState(time::Float64, state::Int, value::Float64; is_absolute = false)

Allows the user to change the value of a differential state. An algebraic state gives an error, because the solver computes the algebraic states again after each perturbation.

# Arguments:

- `time::Float64` : Defines when the modification of the state will happen. This time should be inside the time span considered in the Simulation.
- `state` : The name of the device and the symbol of its state, such as `("generator-102-1", :ω)`, or the index of the state.
- `value::Float64` : The value to add to the state, or its new value if `is_absolute` is true.
- `is_absolute::Bool` : Default `false`.
"""
mutable struct PerturbState <: Perturbation
    time::Float64
    state::Union{Int, Tuple{String, Symbol}}
    value::Float64
    is_absolute::Bool
end

PerturbState(time, state, value; is_absolute::Bool = false) =
    PerturbState(time, state, value, is_absolute)

_get_state_index(::SimulationInputs, index::Int) = index

_get_state_index(inputs::SimulationInputs, (name, state)::Tuple{String, Symbol}) =
    get_state_index(inputs, name, state)

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::PerturbState)
    index = _get_state_index(inputs, pert.state)
    if !get(get_DAE_vector(inputs), index, false)
        throw(
            IS.ConflictingInputsError(
                "PerturbState cannot change the state $(pert.state), because it is not a differential state. The solver computes the algebraic states again after each perturbation.",
            ),
        )
    end
    return (integrator) -> begin
        @debug "Modifying state"
        integrator.u[index] =
            pert.value + (pert.is_absolute ? 0.0 : integrator.u[index])
        return
    end
end

"""
    struct InputSignal <: Perturbation
        input::ControlInput
        f::Function
        times::Vector{Float64}
    end

    InputSignal(input::ControlInput, f::Function)

Adds `f(t)` to a control signal during the whole simulation, with `t` in seconds.
[`ControlReferenceChange`](@ref) on the same signal changes the value to which `f(t)` is added.

The simulation starts from the steady state without the signal, so `f(0)` should be zero.
If `f` jumps, give the times of the jumps, so the solver stops there. A step at 1 s is
`InputSignal(input, t -> t >= 1.0 ? 0.01 : 0.0, [1.0])`.

# Arguments:

- `input::ControlInput` : Signal that changes. See [`ControlInput`](@ref) for the signals and units.
- `f::Function` : Function of time that returns the value to add
- `times::Vector{Float64}` : Default empty. Times where `f` jumps
"""
struct InputSignal <: Perturbation
    input::ControlInput
    f::Function
    times::Vector{Float64}
end

InputSignal(input::ControlInput, f::Function) = InputSignal(input, f, Float64[])

"""
    StateEvent(output::ControlOutput, action::Function; below::Float64, delay::Float64 = 0.0)
    StateEvent(output::ControlOutput, action::Function; above::Float64, delay::Float64 = 0.0)

A perturbation that acts when a condition becomes true during the simulation, such as an undervoltage trip:

```julia
StateEvent(ControlOutput("BUS 3", :Vm), t -> GeneratorTrip(t, generator); below = 0.8, delay = 0.2)
```

The condition is true while `output` is below or above the limit. It can become true in three ways: it crosses the
limit, it jumps over the limit at another perturbation, or it is true at the start of the simulation.
When it has been true for `delay` seconds without a break, the action runs. If it ends earlier, the timer goes back to zero.

A state event acts once. It does not act again if the condition ends and comes back.
The condition of a device is not true after the trip of this device.
[`get_state_event_times`](@ref) gives the events that acted and their times.
A perturbation after the end of the simulation gives a warning and does not act.

# Arguments:

- `output::ControlOutput` : Quantity of the condition. See [`ControlOutput`](@ref) for the signals and units
- `action::Function` : Function that receives the time when the event acts and returns a perturbation for this time, or a vector of them. With two arguments, `(t, x) -> ...`, it also receives the state vector before the action, in the order of the solver. See [State Events](@ref) for the index of a state. A later time models a delay of the trip, such as `t -> GeneratorTrip(t + 0.05, generator)`. A perturbation cannot be an [`InputSignal`](@ref) or a `StateEvent`. The build of the simulation also calls the function, with the initial state, so it must not change anything
- `below::Float64` or `above::Float64` : Limit of the output, in its units. Give one of them. It should not be the steady state value of the output, because rounding errors then cross it
- `delay::Float64` : Default 0. Time in seconds that the condition must hold before the action runs
"""
struct StateEvent <: Perturbation
    output::ControlOutput
    action::Function
    is_above::Bool
    limit::Float64
    delay::Float64
    function StateEvent(
        output::ControlOutput,
        action::Function;
        below = nothing,
        above = nothing,
        delay = 0.0,
    )
        if isnothing(below) == isnothing(above)
            throw(
                IS.ConflictingInputsError(
                    "A StateEvent needs one limit: give `below` or `above`, and not both.",
                ),
            )
        end
        limit = something(below, above)
        if !isfinite(limit)
            throw(
                IS.ConflictingInputsError(
                    "The limit of a StateEvent must be a finite number, and it is $limit.",
                ),
            )
        end
        if !(0.0 <= delay < Inf)
            throw(
                IS.ConflictingInputsError(
                    "The delay of a StateEvent cannot be negative or infinite, and it is $delay.",
                ),
            )
        end
        return new(output, action, !isnothing(above), limit, delay)
    end
end

StateEvent(::ControlOutput, action::Perturbation; kwargs...) = throw(
    IS.ConflictingInputsError(
        "The action of a StateEvent is a function of the time, such as `t -> $(nameof(typeof(action)))(t, ...)`, because the time is not known before the run.",
    ),
)

function _add_input_signal!(
    inputs::SimulationInputs,
    x::Vector{Float64},
    pert::InputSignal,
    t_start::Float64,
)
    signal = pert.input.signal
    offsets = get_input_offsets(_get_input_device(inputs, x, pert.input))
    if any(s -> s.offsets === offsets && s.signal == signal, inputs.input_signals)
        throw(
            IS.ConflictingInputsError(
                "Two InputSignal perturbations use $(repr(signal)) of $(pert.input.device). Add their functions into one.",
            ),
        )
    end
    times = sort(pert.times)
    active = ActiveSignal(offsets, signal, pert.f, times, count(<=(t_start), times))
    push!(inputs.input_signals, active)
    return active
end
