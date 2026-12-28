function _check_initial_value(device, quantity, value, limits, unit = "pu")
    tolerance = BOUNDS_TOLERANCE
    limits.min - tolerance <= value <= limits.max + tolerance && return
    throw(
        IS.ConflictingInputsError(
            "$(_label(device)) starts with $quantity = $value $unit, outside its limits ($(limits.min), $(limits.max)). Check the power flow or the parameters.",
        ),
    )
end

# The initialization has no limit in its equations, so a start must be below the band.
function _check_initial_current(device, I)
    I_start = (1 - CURRENT_LIMIT_BAND) * PSY.get_ImaxF(PSY.get_converter(device))
    (iszero(I_start) || I <= I_start) && return
    throw(
        IS.ConflictingInputsError(
            "$(_label(device)) starts with current = $I pu, above $I_start pu, which is $(1 - CURRENT_LIMIT_BAND) of `ImaxF`. Increase `ImaxF`, or decrease the power of the unit.",
        ),
    )
end

function initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:DroopInverterA},
    inner_vars::AbstractVector,
)
    active = PSY.get_active_power_control(dynamic_device)
    reactive = PSY.get_reactive_power_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    V0, I0 = _measured_phasors(filter, device_states, inner_vars, dynamic_device)
    P0, Q0 = reim(V0 * conj(I0))
    θ0 = angle(complex(inner_vars[Vr_cnv_var], inner_vars[Vi_cnv_var]))
    device = get_device(dynamic_device)
    _check_initial_value(device, "active power", P0, PSY.get_P_lim(active))
    _check_initial_value(device, "reactive power", Q0, PSY.get_Q_lim(reactive))

    Q_ref = PSY.get_QVFlag(reactive) ? 0.0 : Q0
    PSY.set_P_ref!(active, P0)
    set_P_ref(dynamic_device, P0)
    PSY.set_Q_ref!(reactive, Q_ref)
    set_Q_ref(dynamic_device, Q_ref)

    local_ix = get_local_state_ix(dynamic_device, GridFormingOuterControlA)
    device_states[local_ix] .= (θ0, P0, 0.0, 0.0, Q0, 0.0, 0.0)
    inner_vars[P_ES_var] = P0
    inner_vars[θ_oc_var] = θ0
    inner_vars[ω_oc_var] = get_ω_ref(dynamic_device)
    return
end

# Place of the measured reactive power in the states of the outer control
_reactive_power_index(::GridFormingOuterControlA) = 5
_reactive_power_index(::GridFormingOuterControlB) = 6

# Set the reference that gives the voltage command `V_cmd` at the start.
function _set_voltage_reference!(dynamic_device, outer::OuterControl, outer_states, V_cmd)
    set_V_ref(dynamic_device, V_cmd)
    PSY.set_V_ref!(get_reactive_power_control(outer), V_cmd)
    return
end

function _set_voltage_reference!(
    dynamic_device,
    outer::Union{GridFormingOuterControlA, GridFormingOuterControlB},
    outer_states,
    V_cmd,
)
    reactive = get_reactive_power_control(outer)
    q_oc = outer_states[_reactive_power_index(outer)]
    V_ref = V_cmd - PSY.get_mq(reactive) * (get_Q_ref(dynamic_device) - q_oc)
    set_V_ref(dynamic_device, V_ref)
    PSY.set_V_ref!(reactive, V_ref)
    return
end

function initialize_converter!(
    device_states,
    ::PSY.StaticInjection,
    ::OperatingPoint,
    dynamic_device::DynamicWrapper{<:GridFormingSourceInverter},
    inner_vars::AbstractVector,
)
    I0 = complex(inner_vars[Ir_cnv_var], inner_vars[Ii_cnv_var])
    _check_initial_current(get_device(dynamic_device), abs(I0))
    return
end

function initialize_inner!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:REGFMA1Inverter},
    inner_vars::AbstractVector,
)
    control = PSY.get_inner_control(dynamic_device)
    Vm = abs(complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var]))
    E0 = abs(complex(inner_vars[Vr_cnv_var], inner_vars[Vi_cnv_var]))
    _check_initial_value(
        get_device(dynamic_device),
        "internal voltage",
        E0,
        PSY.get_E_lim(control),
    )
    V_cmd = PSY.get_VFlag(control) ? Vm : E0
    outer = get_outer_control(dynamic_device)
    outer_states = view(device_states, get_local_state_ix(dynamic_device, OuterControl))
    _set_voltage_reference!(dynamic_device, outer, outer_states, V_cmd)
    inner_vars[V_oc_var] = V_cmd

    local_ix = get_local_state_ix(dynamic_device, PSY.GridFormingVoltageControllerA)
    device_states[local_ix[1]] = Vm
    if PSY.get_VFlag(control)
        device_states[local_ix[2]] = E0
    end
    return
end

function initialize_frequency_estimator!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:LimitedPLLInverter},
    inner_vars::AbstractVector,
)
    θ0 = angle(complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var]))
    device_states[get_local_state_ix(dynamic_device, PSY.LimitedPLL)] .= (0.0, θ0)
    inner_vars[ω_freq_estimator_var] = get_ω_ref(dynamic_device)
    inner_vars[θ_freq_estimator_var] = θ0
    return
end

function initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:VirtualMachineInverterB},
    inner_vars::AbstractVector,
)
    active = PSY.get_active_power_control(dynamic_device)
    reactive = PSY.get_reactive_power_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    V0, I0 = _measured_phasors(filter, device_states, inner_vars, dynamic_device)
    P0, Q0 = reim(V0 * conj(I0))
    θ0 = angle(complex(inner_vars[Vr_cnv_var], inner_vars[Vi_cnv_var]))

    Q_ref = PSY.get_VdrpFlag(reactive) || PSY.get_QVFlag(reactive) ? 0.0 : Q0
    PSY.set_P_ref!(active, P0)
    set_P_ref(dynamic_device, P0)
    PSY.set_Q_ref!(reactive, Q_ref)
    set_Q_ref(dynamic_device, Q_ref)

    local_ix = get_local_state_ix(dynamic_device, GridFormingOuterControlB)
    device_states[local_ix] .= (θ0, 1.0, P0, 0.0, 0.0, Q0)
    inner_vars[P_ES_var] = P0
    inner_vars[θ_oc_var] = θ0
    inner_vars[ω_oc_var] = 1.0
    return
end

function initialize_inner!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:REGFMB1Inverter},
    inner_vars::AbstractVector,
)
    device, control = get_device(dynamic_device), PSY.get_inner_control(dynamic_device)
    X = _reactance(dynamic_device)
    # Voltage and current in the frame of the PLL, which has the angle of the voltage
    frame = cis(-inner_vars[θ_freq_estimator_var])
    Vm = abs(complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var]))
    E0 = complex(inner_vars[Vr_cnv_var], inner_vars[Vi_cnv_var]) * frame
    Id0, Iq0 = reim(complex(inner_vars[Ir_filter_var], inner_vars[Ii_filter_var]) * frame)

    Id_max, Iq_max = _current_limits(control, X, Id0, Iq0)
    δ_top = _max_angle(control, X)
    Id_lim = (min = -PSY.get_Ke(control) * Id_max, max = Id_max)
    δ_lim = (min = PSY.get_ESFlag(control) ? -δ_top : 0.0, max = δ_top)
    E_lim = map(
        Iq -> abs(complex(Vm + Iq * X, Id0 * X)),
        (min = -Iq_max, max = Iq_max),
    )
    _check_initial_value(device, "active current", Id0, Id_lim)
    _check_initial_value(device, "angle ahead of the PLL", angle(E0), δ_lim, "rad")
    _check_initial_value(device, "internal voltage", abs(E0), E_lim)

    states = _inner_states(device_states, dynamic_device)
    states .= (Vm, abs(E0), Id0, Iq0, δ_top, -δ_top)
    # The droop is that of the start, so `V_ref` gives the measured voltage.
    set_V_ref(dynamic_device, 0.0)
    V_ref = Vm - _voltage_droop(dynamic_device, device_states)
    set_V_ref(dynamic_device, V_ref)
    PSY.set_V_ref!(PSY.get_reactive_power_control(dynamic_device), V_ref)
    inner_vars[V_oc_var] = Vm
    return
end
