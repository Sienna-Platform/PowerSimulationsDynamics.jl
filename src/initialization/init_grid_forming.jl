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
    I_start = (1 - CURRENT_LIMIT_BAND) * PSY.get_ImaxF(device)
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

function initialize_dynamic_device!(
    wrapper::DynamicWrapper{PSY.REGFMA1},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    device = get_device(wrapper)
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    V0 = Vm * cis(θ)
    I0 = conj(complex(P0, Q0) / V0)
    E0 = V0 + _coupling_impedance(device) * I0

    _check_initial_value(device, "active power", P0, PSY.get_P_lim(device))
    _check_initial_value(device, "reactive power", Q0, PSY.get_Q_lim(device))
    _check_initial_value(device, "internal voltage", abs(E0), PSY.get_E_lim(device))
    _check_initial_current(device, abs(I0))

    V_control = PSY.get_VFlag(device) ? Vm : abs(E0)
    Q_ref = PSY.get_QVFlag(device) ? 0.0 : Q0
    V_ref = V_control + PSY.get_mq(device) * (Q0 - Q_ref)
    _set_references!(wrapper, P0, V_ref, Q_ref)

    device_states = zeros(PSY.get_n_states(device))
    device_states[1:4] .= (P0, Q0, Vm, angle(E0))
    if PSY.get_VFlag(device)
        device_states[9] = abs(E0)
    end
    return device_states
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
