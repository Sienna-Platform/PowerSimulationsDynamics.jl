# Perturbations that change the loads without a dynamic model

"""
    mutable struct LoadChange <: Perturbation
        time::Float64
        device::[`PowerSystems.ElectricLoad`](@extref)
        signal::Symbol
        ref_value::Float64
    end

A LoadChange allows to change one term of the active or reactive power of a load. The other terms of a `StandardLoad` keep their value.
A change after a [`LoadTrip`](@ref) connects the load again, for all types of loads. The load has the new value of `signal`, and its other terms have the values from before the trip.

# Arguments:

- `time::Float64` : Defines when the Load Change will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.ElectricLoad}` : Load device ([`PowerSystems.ElectricLoad`](@extref))
- `signal::Symbol` : Term that the change sets. A signal that the load does not have is an error. The signals are:
    - `:P_ref_power`, `:Q_ref_power`: Constant power, for all types of loads. For an `ExponentialLoad`, they are the power of its exponential model.
    - `:P_ref_current`, `:Q_ref_current`: Constant current, only for a `StandardLoad` and an `InterruptibleStandardLoad`.
    - `:P_ref_impedance`, `:Q_ref_impedance`: Constant impedance, only for the same two types.
- `ref_value::Float64` : New value, in per unit of the base power of the load. It is the power at the reference voltage of the load: see [Loads in the power flow](@ref).
"""
mutable struct LoadChange <: Perturbation
    time::Float64
    device::PSY.ElectricLoad
    signal::Symbol
    ref_value::Float64

    function LoadChange(
        time::Float64,
        device::PSY.ElectricLoad,
        signal::Symbol,
        ref_value::Float64,
    )
        signals = keys(_get_load_signals(device))
        signal in signals || throw(
            IS.ConflictingInputsError(
                "$(typeof(device)) $(PSY.get_name(device)) does not accept the signal $(repr(signal)). Its signals are $(join(repr.(signals), ", ")).",
            ),
        )
        new(time, device, signal, ref_value)
    end
end

function _find_device_index(inputs::SimulationInputs, device::PSY.ElectricLoad)
    wrapped_devices = get_static_loads(inputs)
    wrapped_device_ixs = findall(x -> _is_same_device(x, device), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    end
    return wrapped_device_ixs[1]
end

# Term of the load model that each signal sets.
const POWER_LOAD_SIGNALS = (P_ref_power = :P_power, Q_ref_power = :Q_power)
const EXPONENTIAL_LOAD_SIGNALS = (P_ref_power = :P_exp, Q_ref_power = :Q_exp)
const STANDARD_LOAD_SIGNALS = (
    P_ref_impedance = :P_impedance,
    Q_ref_impedance = :Q_impedance,
    P_ref_power = :P_power,
    Q_ref_power = :Q_power,
    P_ref_current = :P_current,
    Q_ref_current = :Q_current,
)

_get_load_signals(::ConstantPowerLoads) = POWER_LOAD_SIGNALS
_get_load_signals(::ZIPLoads) = STANDARD_LOAD_SIGNALS
_get_load_signals(::PSY.ExponentialLoad) = EXPONENTIAL_LOAD_SIGNALS
_get_load_signals(ld::PSY.ElectricLoad) = _throw_unsupported_load(ld)

_throw_unsupported_load(ld::PSY.ElectricLoad) = throw(
    IS.ConflictingInputsError(
        "The simulation does not support a LoadChange or a LoadTrip of $(typeof(ld)) $(PSY.get_name(ld)).",
    ),
)

"""
Terms of a load at this time, in per unit on the system base.
"""
function _get_load_terms(
    inputs::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ElectricLoad,
)
    return get!(get_changed_loads(inputs), _load_key(ld)) do
        return Dict{Symbol, Float64}(pairs(_zip_load_terms(ld, get_V_ref(wrapper))))
    end
end

function _get_load_terms(
    ::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ExponentialLoad,
)
    params = get_exp_params(wrapper)[get_exp_names(wrapper)[PSY.get_name(ld)]]
    return Dict(:P_exp => params.P_exp, :Q_exp => params.Q_exp)
end

_load_key(ld::PSY.ElectricLoad) = (typeof(ld), PSY.get_name(ld))

"""
Set one term of a load, in per unit on the system base, whatever earlier perturbations did to it.
The wrapper gets the sum over all the loads at its bus. A new sum leaves no rounding error, so the
term is exactly zero after the trips of all the loads that have it.
"""
function _set_load_term!(
    inputs::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ElectricLoad,
    term::Symbol,
    value::Float64,
)
    _get_load_terms(inputs, wrapper, ld)[term] = value
    # An exponential load has none of these terms.
    total = sum(get_loads(wrapper)) do load
        return get(_get_load_terms(inputs, wrapper, load), term, 0.0)
    end
    setproperty!(wrapper, term, total)
    return
end

# The wrapper keeps each exponential load apart.
function _set_load_term!(
    ::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ExponentialLoad,
    term::Symbol,
    value::Float64,
)
    ix = get_exp_names(wrapper)[PSY.get_name(ld)]
    setproperty!(get_exp_params(wrapper)[ix], term, value)
    return
end

"""
Connect a load again after a trip, with the terms that it had before the trip.
"""
function _reconnect_load!(
    inputs::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ElectricLoad,
)
    haskey(get_tripped_loads(inputs), _load_key(ld)) || return
    for (term, value) in pop!(get_tripped_loads(inputs), _load_key(ld))
        _set_load_term!(inputs, wrapper, ld, term, value)
    end
    return
end

# Value of the term that the change sets, in per unit on the system base.
_get_new_value(pert::LoadChange, sys::PSY.System) =
    pert.ref_value * PSY.get_base_power(pert.device) / PSY.get_base_power(sys)

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::LoadChange)
    ld = pert.device
    if !PSY.get_available(ld)
        @error("Load $(PSY.get_name(ld)) is unavailable. Perturbation ignored")
        return
    end
    wrapped_device_ix = _find_zip_load_ix(inputs, ld)
    term = _get_load_signals(ld)[pert.signal]
    bus_ix = get_bus_ix(get_static_loads(inputs)[wrapped_device_ix])
    _check_differentiated_bus(inputs, bus_ix, pert)
    value = _get_new_value(pert, sys)
    return (integrator) -> begin
        wrapper = get_static_loads(integrator.p)[wrapped_device_ix]
        @debug "Changing load $(PSY.get_name(ld)) $(pert.signal) to $(pert.ref_value)"
        _reconnect_load!(integrator.p, wrapper, ld)
        _set_load_term!(integrator.p, wrapper, ld, term, value)
    end
end

"""
    mutable struct LoadTrip <: Perturbation
        time::Float64
        device::[`PowerSystems.ElectricLoad`](@extref)
    end

A `LoadTrip` allows the user to disconnect a load from the system.
A second trip of the same load changes nothing, and a [`LoadChange`](@ref) connects the load again.

# Arguments:

- `time::Float64` : Defines when the Generator Trip will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.ElectricLoad}` : Load to disconnect ([`PowerSystems.ElectricLoad`](@extref))
"""
mutable struct LoadTrip <: Perturbation
    time::Float64
    device::PSY.ElectricLoad
end

function _trip_load!(
    inputs::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ElectricLoad,
)
    haskey(get_tripped_loads(inputs), _load_key(ld)) && return
    terms = copy(_get_load_terms(inputs, wrapper, ld))
    get_tripped_loads(inputs)[_load_key(ld)] = terms
    for term in keys(terms)
        _set_load_term!(inputs, wrapper, ld, term, 0.0)
    end
    return
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::LoadTrip)
    ld = pert.device
    if !PSY.get_available(ld)
        @error("Load $(PSY.get_name(ld)) is unavailable. Perturbation ignored")
        return
    end
    wrapped_device_ix = _find_zip_load_ix(inputs, ld)
    return (integrator) -> begin
        @debug "Removing load $(PSY.get_name(ld))"
        _trip_load!(integrator.p, get_static_loads(integrator.p)[wrapped_device_ix], ld)
    end
end

_find_zip_load_ix(::SimulationInputs, device::PSY.ElectricLoad) =
    _throw_unsupported_load(device)

function _find_zip_load_ix(
    inputs::SimulationInputs,
    device::U,
) where {U <: Union{ConstantPowerLoads, ZIPLoads, PSY.ExponentialLoad}}
    # The wrapper of the bus holds only the loads without a dynamic model.
    if !isnothing(PSY.get_dynamic_injector(device))
        throw(
            IS.ConflictingInputsError(
                "$(typeof(device)) $(PSY.get_name(device)) has a dynamic model, so a LoadChange or a LoadTrip cannot change it. To disconnect it, use a GeneratorTrip of its dynamic model.",
            ),
        )
    end
    wrapped_devices = get_static_loads(inputs)
    bus_affected = PSY.get_bus(device)
    wrapped_device_ixs =
        findall(x -> PSY.get_name(x) == PSY.get_name(bus_affected), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    else
        IS.@assert_op length(wrapped_device_ixs) == 1
    end
    return wrapped_device_ixs[1]
end
