# The controls that need the frequency of their bus get it from a filter on the angle of the bus
# voltage. Its state `θ_freq` follows this angle, and the output is a first-order lag of the
# frequency of the bus in every network frame. See "Measured Frequency" in the documentation.

"""
Whether a control of the device uses the frequency of its bus.
"""
_measures_frequency(::PSY.DynamicInjection) = false
_measures_frequency(dera::PSY.AggregateDistributedGenerationA) = PSY.get_Freq_Flag(dera)
_measures_frequency(generator::PSY.DynamicGenerator) =
    _measures_frequency(PSY.get_power_system_stabilizer_dynamics(generator))
_measures_frequency(inverter::PSY.DynamicInverter) =
    _measures_frequency(PSY.get_active_power_control(inverter))
_measures_frequency(wrapper::DynamicWrapper) = _measures_frequency(get_device(wrapper))
_measures_frequency(::PSY.PowerSystemStabilizerDynamics) = false
_measures_frequency(pss::PSY.IEEEST) = PSY.get_input_code(pss) == 2
_measures_frequency(pss::Union{PSY.PSS2A, PSY.PSS2B, PSY.PSS2C}) =
    PSY.get_input_code_1(pss) == 2 || PSY.get_input_code_2(pss) == 2
_measures_frequency(::PSY.ActivePowerControl) = false
# Without a droop, the frequency has no effect.
_measures_frequency(control::PSY.ActiveRenewableControllerAB) =
    _has_plant_control(control) &&
    PSY.get_Freq_Flag(control) &&
    !(iszero(PSY.get_D_dn(control)) && iszero(PSY.get_D_up(control)))

_get_measurement_time(::PSY.DynamicInjection) = FREQUENCY_MEASUREMENT_TIME
_get_measurement_time(generator::PSY.DynamicGenerator) =
    _get_measurement_time(PSY.get_power_system_stabilizer_dynamics(generator))
_get_measurement_time(inverter::PSY.DynamicInverter) =
    _get_measurement_time(PSY.get_active_power_control(inverter))
_get_measurement_time(::PSY.PowerSystemStabilizerDynamics) = FREQUENCY_MEASUREMENT_TIME
_get_measurement_time(::PSY.ActivePowerControl) = FREQUENCY_MEASUREMENT_TIME
_get_measurement_time(pss::Union{PSY.IEEEST, PSY.PSS2A, PSY.PSS2B, PSY.PSS2C}) =
    PSY.get_T_freq(pss)
_get_measurement_time(control::PSY.ActiveRenewableControllerAB) = PSY.get_T_freq(control)
# Only a DERA without a droop can have a `Trf` of zero, and the frequency has no effect on it.
_get_measurement_time(dera::PSY.AggregateDistributedGenerationA) =
    PSY.get_Trf(dera) > 0.0 ? PSY.get_Trf(dera) : FREQUENCY_MEASUREMENT_TIME

"""
States of the device in the simulation: those of its data, those of the lag of its voltage or
fuel signal, and `θ_freq` if it measures a frequency.
"""
function _get_states(device::PSY.DynamicInjection)
    states = copy(PSY.get_states(device))
    append!(states, _get_lag_states(device))
    _measures_frequency(device) && _add_frequency_state!(states, device)
    return states
end

_add_frequency_state!(states, ::PSY.DynamicInjection) = push!(states, :θ_freq)
_add_frequency_state!(states, ::PSY.AggregateDistributedGenerationA) =
    replace!(states, :Fmeas => :θ_freq)

_get_frequency_index(::DynamicWrapper, device_states) = lastindex(device_states)
_get_frequency_index(::DynamicWrapper{PSY.AggregateDistributedGenerationA}, _) = 6

# Angle of the output per unit of frequency deviation
function _get_measurement_gain(wrapper::DynamicWrapper)
    base_speed = 2π * get_system_base_frequency(wrapper)
    return _get_measurement_time(get_device(wrapper)) * base_speed
end

# Angle of the voltage from the angle ψ, between -π and π
function _get_angle_from(ψ, V_r, V_i)
    sin_ψ, cos_ψ = sincos(ψ)
    return atan(V_i * cos_ψ - V_r * sin_ψ, V_r * cos_ψ + V_i * sin_ψ)
end

_get_filter_error(wrapper::DynamicWrapper, device_states, V_r, V_i) =
    _get_angle_from(device_states[_get_frequency_index(wrapper, device_states)], V_r, V_i)

# PowerSystems does not check `T_freq` in a part of a device.
function _check_measurement_time(device::PSY.DynamicInjection)
    _measures_frequency(device) || return
    T = _get_measurement_time(device)
    T > 0.0 || error(
        "Device $(PSY.get_name(device)): `T_freq` = $T. The measurement of the frequency needs a time constant above zero.",
    )
    return
end
# `is_valid` checks its `Trf`.
_check_measurement_time(::PSY.AggregateDistributedGenerationA) = nothing

# The angle of the filter is between -π and π, which limits the output.
function _warn_measurement_range(device::PSY.DynamicInjection, base_frequency)
    _measures_frequency(device) || return
    T = _get_measurement_time(device)
    range = 1 / (2 * T * base_frequency)
    range < SMALL_FREQUENCY_RANGE &&
        @warn "Device $(PSY.get_name(device)): the filter of the frequency measures at most $(round(range; sigdigits = 2)) per unit above or below nominal, because its time constant is $(_get_measurement_time(device)) s. Use a smaller one for larger deviations."
    return
end

"""
Frequency in per unit that the device measures at its bus. In a hold, it is the value before the hold.
"""
function _get_measured_frequency(
    wrapper::DynamicWrapper,
    device_states::AbstractArray{T},
    V_r::T,
    V_i::T,
) where {T <: ACCEPTED_REAL_TYPES}
    hold = get_frequency_hold(wrapper)
    hold.is_active && return convert(T, hold.ω)
    ε = _get_filter_error(wrapper, device_states, V_r, V_i)
    return 1.0 + ε / _get_measurement_gain(wrapper)
end

"""
Set the derivative of the filter state, if the device has one.
"""
function _mdl_frequency_ode!(
    device_states::AbstractArray{T},
    output_ode::AbstractArray{T},
    V_r::T,
    V_i::T,
    ω_sys::T,
    wrapper::DynamicWrapper,
) where {T <: ACCEPTED_REAL_TYPES}
    _measures_frequency(wrapper) || return
    ix = _get_frequency_index(wrapper, device_states)
    time_constant = _get_measurement_time(get_device(wrapper))
    hold = get_frequency_hold(wrapper)
    if _is_low(hold.is_active, hold.end_time)
        output_ode[ix] = -device_states[ix] / time_constant
        return
    end
    base_speed = 2π * get_system_base_frequency(wrapper)
    ε = _get_filter_error(wrapper, device_states, V_r, V_i)
    output_ode[ix] = ε / time_constant - base_speed * (ω_sys - 1.0)
    return
end

# The run starts at nominal frequency, so the output is 1.0 also in a hold.
function _initialize_frequency!(device_states, wrapper::DynamicWrapper, static, op)
    _measures_frequency(wrapper) || return
    V, θ = get_voltage(op, PSY.get_bus(static))
    hold = get_frequency_hold(wrapper)
    hold.is_active = V < FREQUENCY_BLOCKING_VOLTAGE
    device_states[_get_frequency_index(wrapper, device_states)] = hold.is_active ? 0.0 : θ
    return
end

# The same for a run that starts from given states `x0`
function _set_start_hold!(wrapper::DynamicWrapper, inputs, x0)
    _measures_frequency(wrapper) || return
    V = hypot(_get_bus_voltage(wrapper, inputs, x0)...)
    get_frequency_hold(wrapper).is_active = V < FREQUENCY_BLOCKING_VOLTAGE
    return
end

######################################### Hold #############################################

# A low voltage has no angle to measure, and the angle turns fast when the voltage comes back. The
# sides of the device are the hold, its frequency and the end of its delay. See `switched_blocks.jl`.

function _get_bus_voltage(wrapper::DynamicWrapper, inputs, x)
    ix = get_bus_ix(wrapper)
    return x[ix], x[ix + get_bus_count(inputs)]
end

_has_sides(device::PSY.DynamicInjection) = _measures_frequency(device)
_measure(wrapper::DynamicWrapper, ::PSY.DynamicInjection, inputs::SimulationInputs, x) =
    hypot(_get_bus_voltage(wrapper, inputs, x)...)

# The voltage starts the hold below the first limit and its delay above the second one.
_get_voltage_limit(is_held) =
    is_held ? FREQUENCY_RETURN_VOLTAGE : FREQUENCY_BLOCKING_VOLTAGE
_is_low(is_held, end_time) = is_held && end_time == Inf

function _find_sides(::PSY.DynamicInjection, V, (is_held, ω, end_time), t)
    V < _get_voltage_limit(is_held) && return (true, ω, Inf)
    _is_low(is_held, end_time) && return (true, ω, t + FREQUENCY_RETURN_DELAY)
    has_ended = t >= end_time || _is_due(end_time, t)
    return has_ended ? (false, ω, Inf) : (is_held, ω, end_time)
end
_get_margins(::PSY.DynamicInjection, V, (is_held, _, _)) =
    (_get_voltage_limit(is_held) - V,)
_get_flags(::PSY.DynamicInjection, (is_held, _, end_time)) = (_is_low(is_held, end_time),)
_get_end_times(::PSY.DynamicInjection, (_, _, end_time)) =
    isfinite(end_time) ? (end_time,) : ()

function _get_sides(wrapper::DynamicWrapper, ::PSY.DynamicInjection)
    hold = get_frequency_hold(wrapper)
    return (hold.is_active, hold.ω, hold.end_time)
end
function _hold_sides!(wrapper::DynamicWrapper, ::PSY.DynamicInjection, sides)
    hold = get_frequency_hold(wrapper)
    hold.is_active, hold.ω, hold.end_time = sides
    return
end
_release_sides!(::DynamicWrapper, ::PSY.DynamicInjection) = nothing
_get_idle_sides(wrapper::DynamicWrapper, device::PSY.DynamicInjection) =
    _get_sides(wrapper, device)

# The angle jumps at an event, so a hold needs the output before it.
function _keep_value!(
    wrapper::DynamicWrapper,
    ::PSY.DynamicInjection,
    inputs::SimulationInputs,
    x,
)
    get_frequency_hold(wrapper).ω = _get_measured_frequency(
        wrapper,
        view(x, get_ix_range(wrapper)),
        _get_bus_voltage(wrapper, inputs, x)...,
    )
    return
end

# The delay starts and ends with the last voltage of the event. The filter then starts at the held
# frequency, so it runs in the delay, and the output has no jump at its end.
_turns_last(::PSY.DynamicInjection, (is_held, _, end_time)) = !_is_low(is_held, end_time)

function _set_states!(
    wrapper::DynamicWrapper,
    ::PSY.DynamicInjection,
    inputs::SimulationInputs,
    x,
)
    V_r, V_i = _get_bus_voltage(wrapper, inputs, x)
    angle = _get_measurement_gain(wrapper) * (get_frequency_hold(wrapper).ω - 1.0)
    x[get_global_index(wrapper)[:θ_freq]] = atan(V_i, V_r) - angle
    return
end

# Without a droop, the frequency has no effect.
_measures_frequency(control::PSY.ActiveRenewableControllerAD) =
    _uses_plant(control) &&
    !(iszero(PSY.get_D_dn(control)) && iszero(PSY.get_D_up(control)))
