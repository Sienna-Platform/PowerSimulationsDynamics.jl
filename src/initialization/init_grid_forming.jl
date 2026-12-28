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
    I_start = (1 - CURRENT_LIMIT_BAND) * _transient_current_limit(device)
    (iszero(I_start) || I <= I_start) && return
    throw(
        IS.ConflictingInputsError(
            "$(_label(device)) starts with current = $I pu, above $I_start pu, which is $(1 - CURRENT_LIMIT_BAND) of `ImaxF`. Increase `ImaxF`, or decrease the power of the unit.",
        ),
    )
end

function _set_references!(wrapper::DynamicWrapper, P_ref, V_ref, Q_ref)
    device = get_device(wrapper)
    PSY.set_P_ref!(device, P_ref)
    set_P_ref(wrapper, P_ref)
    PSY.set_V_ref!(device, V_ref)
    set_V_ref(wrapper, V_ref)
    PSY.set_Q_ref!(device, Q_ref)
    set_Q_ref(wrapper, Q_ref)
    return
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

# Set the reference that gives the voltage command `V_cmd` at the start.
function _set_voltage_reference!(dynamic_device, outer::OuterControl, outer_states, V_cmd)
    set_V_ref(dynamic_device, V_cmd)
    PSY.set_V_ref!(get_reactive_power_control(outer), V_cmd)
    return
end

function _set_voltage_reference!(
    dynamic_device,
    outer::GridFormingOuterControlA,
    outer_states,
    V_cmd,
)
    reactive = get_reactive_power_control(outer)
    V_ref = V_cmd - PSY.get_mq(reactive) * (get_Q_ref(dynamic_device) - outer_states[5])
    set_V_ref(dynamic_device, V_ref)
    PSY.set_V_ref!(reactive, V_ref)
    return
end

function initialize_converter!(
    device_states,
    ::PSY.StaticInjection,
    ::OperatingPoint,
    dynamic_device::DynamicWrapper{<:REGFMA1Inverter},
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

function initialize_dynamic_device!(
    wrapper::DynamicWrapper{PSY.REGFMB1},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    device = get_device(wrapper)
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    # Voltage and current in the frame of the PLL, which has the angle of the voltage
    I0 = complex(P0, -Q0) / Vm
    E0 = Vm + _internal_impedance(device) * I0
    Id0, Iq0 = reim(I0)

    Id_max, Iq_max = _current_limits(device, Id0, Iq0)
    δ_max = _max_angle(device)
    Id_lim = (min = -PSY.get_Ke(device) * Id_max, max = Id_max)
    δ_lim = (min = PSY.get_ESFlag(device) ? -δ_max : 0.0, max = δ_max)
    E_lim = map(
        Iq -> abs(complex(Vm + Iq * PSY.get_XL(device), Id0 * PSY.get_XL(device))),
        (min = -Iq_max, max = Iq_max),
    )
    _check_initial_value(device, "active current", Id0, Id_lim)
    _check_initial_value(device, "angle ahead of the PLL", angle(E0), δ_lim, "rad")
    _check_initial_value(device, "internal voltage", abs(E0), E_lim)
    _check_initial_current(device, abs(I0))

    if PSY.get_VdrpFlag(device)
        _set_references!(wrapper, P0, Vm - PSY.get_mq(device) * Iq0, 0.0)
    else
        Q_ref = PSY.get_QVFlag(device) ? 0.0 : Q0
        _set_references!(wrapper, P0, Vm + PSY.get_mq(device) * (Q0 - Q_ref), Q_ref)
    end
    return [
        P0,
        Id0,
        Iq0,
        Q0,
        Vm,
        0.0,
        1.0,
        0.0,
        angle(E0),
        abs(E0),
        0.0,
        θ,
        δ_max,
        -δ_max,
    ]
end
