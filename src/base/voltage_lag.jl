# The currents of a DERA and of a REGCA as a current source follow the voltage of their bus. Without
# a delay, the equations of the network can have no solution after a fault. So these currents follow
# a first-order lag of the voltage. See "Lag of the Voltage" in the documentation.

const RegcaInverter = PSY.DynamicInverter{PSY.RenewableEnergyConverterTypeA}

# These states come directly after those of the data.
_get_lag_states(::PSY.DynamicInjection) = ()
_get_lag_states(::PSY.AggregateDistributedGenerationA) = (:θ_lag,)
_get_lag_states(::RegcaInverter) = (:Vr_lag, :Vi_lag)

"""
States of the device in the simulation: those of its data, and those of the lag of its voltage or
fuel signal.
"""
_get_states(device::PSY.DynamicInjection) =
    append!(copy(PSY.get_states(device)), _get_lag_states(device))

# Angle of the voltage from the angle ψ, between -π and π
function _get_angle_from(ψ, V_r, V_i)
    sin_ψ, cos_ψ = sincos(ψ)
    return atan(V_i * cos_ψ - V_r * sin_ψ, V_r * cos_ψ + V_i * sin_ψ)
end

# The lag of GGOV1 is one of its fuel signal
_has_voltage_lag(::PSY.DynamicInjection) = false
_has_voltage_lag(::Union{PSY.AggregateDistributedGenerationA, RegcaInverter}) = true

_read_lag_time(::PSY.DynamicInjection) = 0.0
_read_lag_time(dera::PSY.AggregateDistributedGenerationA) =
    _read_lag_time(PSY.get_ext(dera), dera)
_read_lag_time(inverter::RegcaInverter) =
    _read_lag_time(PSY.get_ext(PSY.get_converter(inverter)), inverter)

function _read_lag_time(ext::Dict{String, Any}, device)
    value = get(ext, VOLTAGE_LAG_KEY, VOLTAGE_LAG_TIME)
    T = _to_time_constant(value)
    isfinite(T) && T >= 0.0 && return T
    error(
        "Device $(PSY.get_name(device)): `$VOLTAGE_LAG_KEY` in the `ext` is $(repr(value)). It must be a time in seconds, zero or more.",
    )
end

_to_time_constant(value::Real) = Float64(value)
_to_time_constant(::Bool) = NaN
_to_time_constant(::Any) = NaN

_has_lag_time(part) = haskey(PSY.get_ext(part), VOLTAGE_LAG_KEY)

function _check_inverter_data(
    ::PSY.RenewableEnergyConverterTypeA,
    device::PSY.DynamicInverter,
)
    _has_lag_time(device) &&
        @warn "Device $(PSY.get_name(device)): `$VOLTAGE_LAG_KEY` has no effect in the `ext` of the DynamicInverter. Set it in the `ext` of its RenewableEnergyConverterTypeA."
    return
end

# The voltage of the filter capacitor sets the angle of this form.
function _check_inverter_data(
    converter::PSY.RenewableEnergyVoltageConverterTypeA,
    device::PSY.DynamicInverter,
)
    (_has_lag_time(converter) || _has_lag_time(device)) &&
        @warn "Device $(PSY.get_name(device)): `$VOLTAGE_LAG_KEY` has no effect on a RenewableEnergyVoltageConverterTypeA."
    return
end

# At an algebraic voltage and with a time constant of zero, the current of the device jumps with the
# voltage at an event, so the network can have no solution.
function _name_devices_without_lag(inputs::SimulationInputs)
    names = [
        PSY.get_name(wrapper) for wrapper in get_dynamic_injectors(inputs) if
        _has_voltage_lag(get_device(wrapper)) &&
        iszero(get_voltage_lag_time(wrapper)) &&
        !iszero(wrapper.connection_status[]) &&
        !get_DAE_vector(inputs)[get_bus_ix(wrapper)]
    ]
    isempty(names) && return ""
    return " The current of $(join(names, ", ")) follows the voltage without a delay. This can also be a cause: try `$VOLTAGE_LAG_KEY` above zero."
end

_get_lag_index(wrapper::DynamicWrapper) = PSY.get_n_states(get_device(wrapper)) + 1

_get_lagged_angle(
    wrapper::DynamicWrapper{PSY.AggregateDistributedGenerationA},
    device_states,
) = device_states[_get_lag_index(wrapper)]

function _get_lagged_voltage(wrapper::DynamicWrapper{<:RegcaInverter}, device_states)
    ix = _get_lag_index(wrapper)
    return device_states[ix], device_states[ix + 1]
end

function _mass_matrix_voltage_lag_entries!(mass_matrix, wrapper::DynamicWrapper)
    for state in _get_lag_states(get_device(wrapper))
        ix = get_global_index(wrapper)[state]
        mass_matrix[ix, ix] = get_voltage_lag_time(wrapper)
    end
    return
end

"""
Set the equations of the lag of the voltage, if the device has it. `T` is the entry
`voltage_filter_time_constant` in the `ext` of the device, 1 ms without it, and
`s = Ω_b (ω_sys - 1)` is the slip of the network frame:

  - `RenewableEnergyConverterTypeA`: `T dVr_lag/dt = V_r - Vr_lag + T s Vi_lag` and
    `T dVi_lag/dt = V_i - Vi_lag - T s Vr_lag`. They give the angle of the current and its low
    voltage gain.
  - `AggregateDistributedGenerationA`: `T dθ_lag/dt = angle((V_r + j V_i) exp(-j θ_lag)) - T s`.
    It gives the angle of the current.

With `T = 0`, these equations are algebraic and give the published REGC_A and DER_A. The network
equations can then have no solution after a fault. At a frequency off nominal by `Δf` in Hz, the
angle has an error of `2π Δf T`, 0.36 degrees for 1 Hz and 1 ms. The terms with `s` make the
results the same in all frames. See [Lag of the Voltage](@ref).
"""
_mdl_voltage_lag_ode!(device_states, output_ode, V_r, V_i, ω_sys, ::DynamicWrapper) =
    nothing

# Angle in rad that the network frame turns in one time constant of the lag, against nominal
_get_lag_slip(wrapper::DynamicWrapper, ω_sys) =
    get_voltage_lag_time(wrapper) * 2π * get_system_base_frequency(wrapper) * (ω_sys - 1.0)

function _mdl_voltage_lag_ode!(
    device_states,
    output_ode,
    V_r,
    V_i,
    ω_sys,
    wrapper::DynamicWrapper{PSY.AggregateDistributedGenerationA},
)
    ε = _get_angle_from(_get_lagged_angle(wrapper, device_states), V_r, V_i)
    output_ode[_get_lag_index(wrapper)] = ε - _get_lag_slip(wrapper, ω_sys)
    return
end

function _mdl_voltage_lag_ode!(
    device_states,
    output_ode,
    V_r,
    V_i,
    ω_sys,
    wrapper::DynamicWrapper{<:RegcaInverter},
)
    slip = _get_lag_slip(wrapper, ω_sys)
    Vr_lag, Vi_lag = _get_lagged_voltage(wrapper, device_states)
    ix = _get_lag_index(wrapper)
    output_ode[ix] = V_r - Vr_lag + slip * Vi_lag
    output_ode[ix + 1] = V_i - Vi_lag - slip * Vr_lag
    return
end

_initialize_voltage_lag!(device_states, ::DynamicWrapper, static, op) = nothing

function _initialize_voltage_lag!(
    device_states,
    wrapper::DynamicWrapper{PSY.AggregateDistributedGenerationA},
    static,
    op,
)
    _, device_states[_get_lag_index(wrapper)] = get_voltage(op, PSY.get_bus(static))
    return
end

function _initialize_voltage_lag!(
    device_states,
    wrapper::DynamicWrapper{<:RegcaInverter},
    static,
    op,
)
    V, θ = get_voltage(op, PSY.get_bus(static))
    ix = _get_lag_index(wrapper)
    device_states[ix], device_states[ix + 1] = V * cos(θ), V * sin(θ)
    return
end
