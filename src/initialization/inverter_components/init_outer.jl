function initialize_outer!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            PSY.VirtualInertia,
            PSY.ReactivePowerDroop,
            IC,
            DC,
            P,
            F,
            L,
        },
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(
        dynamic_device,
        OuterControl{PSY.VirtualInertia, PSY.ReactivePowerDroop},
    )
    Vr_filter = device_states[external_ix[1]]
    Vi_filter = device_states[external_ix[2]]
    Ir_filter = device_states[external_ix[3]]
    Ii_filter = device_states[external_ix[4]]

    Vr_cnv = inner_vars[Vr_cnv_var]
    Vi_cnv = inner_vars[Vi_cnv_var]
    θ0_oc = atan(Vi_cnv, Vr_cnv)

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Update inner_vars
    inner_vars[P_ES_var] = p_elec_out
    #Update states
    outer_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.VirtualInertia, PSY.ReactivePowerDroop},
    )
    outer_states = @view device_states[outer_ix]
    outer_states[1] = θ0_oc #θ_oc
    outer_states[2] = get_ω_ref(dynamic_device) #ω
    outer_states[3] = q_elec_out #qm

    #Update inner vars
    inner_vars[θ_oc_var] = θ0_oc
    inner_vars[ω_oc_var] = get_ω_ref(dynamic_device)
    #Update Q_ref. Initialization assumes q_ref = q_elec_out of PF solution
    set_P_ref(dynamic_device, p_elec_out)
    PSY.set_P_ref!(
        get_active_power_control(get_outer_control(dynamic_device)),
        p_elec_out,
    )
    set_Q_ref(dynamic_device, q_elec_out)
    return
end

function initialize_outer!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            PSY.ActivePowerDroop,
            PSY.ReactivePowerDroop,
            IC,
            DC,
            P,
            F,
            L,
        },
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(
        dynamic_device,
        OuterControl{PSY.ActivePowerDroop, PSY.ReactivePowerDroop},
    )
    Vr_filter = device_states[external_ix[1]]
    Vi_filter = device_states[external_ix[2]]
    Ir_filter = device_states[external_ix[3]]
    Ii_filter = device_states[external_ix[4]]

    Vr_cnv = inner_vars[Vr_cnv_var]
    Vi_cnv = inner_vars[Vi_cnv_var]
    θ0_oc = atan(Vi_cnv, Vr_cnv)

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Update inner_vars
    inner_vars[P_ES_var] = p_elec_out
    #Update states
    outer_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.ActivePowerDroop, PSY.ReactivePowerDroop},
    )
    outer_states = @view device_states[outer_ix]
    outer_states[1] = θ0_oc #θ_oc
    outer_states[2] = p_elec_out #pm
    outer_states[3] = q_elec_out #qm

    #Update inner vars
    inner_vars[θ_oc_var] = θ0_oc
    inner_vars[ω_oc_var] = get_ω_ref(dynamic_device)
    #Update Q_ref. Initialization assumes q_ref = q_elec_out of PF solution
    set_P_ref(dynamic_device, p_elec_out)
    PSY.set_P_ref!(
        get_active_power_control(get_outer_control(dynamic_device)),
        p_elec_out,
    )
    set_Q_ref(dynamic_device, q_elec_out)
end

function initialize_outer!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            PSY.ActiveVirtualOscillator,
            PSY.ReactiveVirtualOscillator,
            IC,
            DC,
            P,
            F,
            L,
        },
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(
        dynamic_device,
        OuterControl{PSY.ActiveVirtualOscillator, PSY.ReactiveVirtualOscillator},
    )
    Vr_filter = device_states[external_ix[1]]
    Vi_filter = device_states[external_ix[2]]
    Ir_filter = device_states[external_ix[3]]
    Ii_filter = device_states[external_ix[4]]

    Vr_cnv = inner_vars[Vr_cnv_var]
    Vi_cnv = inner_vars[Vi_cnv_var]
    θ0_oc = atan(Vi_cnv, Vr_cnv)

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Update inner_vars
    inner_vars[P_ES_var] = p_elec_out
    #Update states
    outer_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.ActiveVirtualOscillator, PSY.ReactiveVirtualOscillator},
    )
    outer_states = @view device_states[outer_ix]
    outer_states[1] = θ0_oc #θ_oc
    outer_states[2] = 1.0 # V_ref will be computed in the inner control

    #Update inner vars
    inner_vars[θ_oc_var] = θ0_oc
    inner_vars[ω_oc_var] = get_ω_ref(dynamic_device)
    #Update Q_ref. Initialization assumes q_ref = q_elec_out of PF solution
    set_P_ref(dynamic_device, p_elec_out)
    PSY.set_P_ref!(
        get_active_power_control(get_outer_control(dynamic_device)),
        p_elec_out,
    )
    set_Q_ref(dynamic_device, q_elec_out)
end

function initialize_outer!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            PSY.ActivePowerPI,
            PSY.ReactivePowerPI,
            IC,
            DC,
            P,
            F,
            L,
        },
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(
        dynamic_device,
        OuterControl{PSY.ActivePowerPI, PSY.ReactivePowerPI},
    )
    Vr_filter = device_states[external_ix[1]]
    Vi_filter = device_states[external_ix[2]]
    Ir_filter = device_states[external_ix[3]]
    Ii_filter = device_states[external_ix[4]]
    Ir_cnv = device_states[external_ix[5]]
    Ii_cnv = device_states[external_ix[6]]

    #Obtain additional expressions
    θ0_oc = inner_vars[θ_freq_estimator_var]
    I_dq_cnv = ri_dq(θ0_oc + pi / 2) * [Ir_cnv; Ii_cnv]
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Get Outer Controller parameters
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    Ki_p = PSY.get_Ki_p(active_power_control) #Integral Gain
    reactive_power_control = get_reactive_power_control(outer_control)
    Ki_q = PSY.get_Ki_q(reactive_power_control) #Integral Gain

    #Update inner_vars
    inner_vars[P_ES_var] = p_elec_out
    #Update states
    outer_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.ActivePowerPI, PSY.ReactivePowerPI},
    )
    outer_states = @view device_states[outer_ix]
    outer_states[1] = I_dq_cnv[d] / Ki_p #σp_oc
    outer_states[2] = p_elec_out #p_oc
    outer_states[3] = -I_dq_cnv[q] / Ki_q #σq_oc
    outer_states[4] = q_elec_out #q_oc

    #Update inner vars
    inner_vars[θ_oc_var] = θ0_oc
    inner_vars[ω_oc_var] = get_ω_ref(dynamic_device)
    inner_vars[Id_oc_var] = I_dq_cnv[d]
    inner_vars[Iq_oc_var] = I_dq_cnv[q]
    #Update Q_ref. Initialization assumes q_ref = q_elec_out from PF solution
    set_P_ref(dynamic_device, p_elec_out)
    PSY.set_P_ref!(
        get_active_power_control(get_outer_control(dynamic_device)),
        p_elec_out,
    )
    set_Q_ref(dynamic_device, q_elec_out)
    PSY.set_Q_ref!(
        get_reactive_power_control(get_outer_control(dynamic_device)),
        q_elec_out,
    )
    return
end

# States of a part of the plant control REPC_A at rest: the measured quantity `y`, the integrator
# and the lag of the output. A lead gives the part `lead` of the output.
function _set_plant_start!(states, y, output, K_i, lead = 0.0)
    states[1] = y
    states[2] = output / K_i
    states[3] = output * (1.0 - lead)
    return
end

_check_freeze_start(dynamic_device, control, inner_vars) = check_start_limits(
    dynamic_device,
    "terminal voltage of its plant control",
    hypot(inner_vars[Vr_inv_var], inner_vars[Vi_inv_var]),
    (PSY.get_V_frz(control), Inf),
)

function _check_power_factor(dynamic_device, control, P)
    abs(P) < MIN_POWER_FACTOR_POWER && error(
        "$(PSY.get_name(dynamic_device)) starts with an active power of $P pu, below $MIN_POWER_FACTOR_POWER pu, so PF_Flag = true of its $(nameof(typeof(control))) has no power factor to hold. Use PF_Flag = false.",
    )
    return
end

function initialize_outer!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            PSY.ActiveRenewableControllerAB,
            PSY.ReactiveRenewableControllerAB,
            IC,
            DC,
            P,
            F,
            L,
        },
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    _initialize_outer_AB!(device_states, dynamic_device, inner_vars)
    return
end

function _initialize_outer_AB!(device_states, dynamic_device, inner_vars)
    # Read inner vars
    Vr_filter = inner_vars[Vr_filter_var]
    Vi_filter = inner_vars[Vi_filter_var]
    Ir_filter = inner_vars[Ir_filter_var]
    Ii_filter = inner_vars[Ii_filter_var]
    V_t = sqrt(Vr_filter^2 + Vi_filter^2)

    Ir_cnv = inner_vars[Ir_cnv_var]
    Ii_cnv = inner_vars[Ii_cnv_var]
    Ir_cap = Ir_filter - Ir_cnv
    Ii_cap = Ii_filter - Ii_cnv
    Q_cap = -Ii_cap * Vr_filter + Ir_cap * Vi_filter

    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter - Q_cap

    ## Set references
    PSY.set_Q_ref!(PSY.get_converter(dynamic_device), q_elec_out)
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    reactive_power_control = get_reactive_power_control(outer_control)
    inner_control = PSY.get_inner_control(dynamic_device)
    has_plant = _uses_plant(reactive_power_control)
    q_cmd = q_elec_out
    if PSY.get_Q_Flag(inner_control) == 0
        # The current control adds its injection to the current of this reference.
        _set_start_voltage!(dynamic_device, inner_control, V_t)
        V_ref0 = _start_voltage(dynamic_device, inner_control)
        q_cmd -= V_t * _get_reactive_injection(inner_control, V_ref0, V_t)
    end
    # The plant control measures the whole reactive power.
    q_ref = has_plant ? q_elec_out : q_cmd
    set_Q_ref(dynamic_device, q_ref)
    PSY.set_Q_ref!(reactive_power_control, q_ref)
    PSY.set_P_ref!(active_power_control, p_elec_out)
    set_P_ref(dynamic_device, p_elec_out)
    # The plant controller starts at rest only with its own regulated voltage as the reference
    V_ref = has_plant ? _compensated_voltage(reactive_power_control, inner_vars) : V_t
    PSY.set_V_ref!(reactive_power_control, V_ref)
    set_V_ref(dynamic_device, V_ref)

    if PSY.get_PF_Flag(reactive_power_control)
        _check_power_factor(dynamic_device, reactive_power_control, p_elec_out)
        _set_QP_ratio!(dynamic_device, q_ref / p_elec_out)
    end

    #Set state counter for variable number of states due to flags
    state_ct = 1

    #Update inner_vars
    inner_vars[P_ES_var] = p_elec_out

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, outer_control)
    internal_states = @view device_states[local_ix]

    if _uses_plant(active_power_control)
        #Obtain Parameters
        K_ig = PSY.get_K_ig(active_power_control)
        P_lim = PSY.get_P_lim(active_power_control)
        P_lim_inner = PSY.get_P_lim_inner(active_power_control)
        check_start_limits(dynamic_device, "active power p_ext", p_elec_out, P_lim)
        check_start_limits(dynamic_device, "active power p_ord", p_elec_out, P_lim_inner)
        #Update States
        _set_plant_start!(internal_states, p_elec_out, p_elec_out, K_ig)
        internal_states[state_ct + 3] = p_elec_out #p_ord
        state_ct += 4
        #Update Inner Vars
        inner_vars[Id_oc_var] = p_elec_out / max(V_t, 0.01)
    else
        PSY.get_Plant_Flag(active_power_control) || check_start_limits(
            dynamic_device,
            "active power p_ord",
            p_elec_out,
            PSY.get_P_lim_inner(active_power_control),
        )
        #Update States
        internal_states[state_ct] = p_elec_out
        #Update Inner Vars
        inner_vars[Id_oc_var] = p_elec_out / max(V_t, 0.01)
        state_ct += 1
    end

    # Note: Monitoring power from other branch not supported.
    Ref_Flag = PSY.get_Ref_Flag(reactive_power_control)
    V_Flag = PSY.get_V_Flag(reactive_power_control)
    # The plant control gives a voltage or a reactive power.
    is_voltage = _has_voltage_reference(reactive_power_control, inner_control)
    output = is_voltage ? V_t : q_cmd
    if has_plant
        check_start_limits(
            dynamic_device,
            is_voltage ? "voltage of its plant control" : "reactive power q_oc",
            output,
            PSY.get_Q_lim(reactive_power_control),
        )
        _check_freeze_start(dynamic_device, reactive_power_control, inner_vars)
    end
    Q_lim_inner = PSY.get_Q_lim_inner(reactive_power_control)
    V_lim = PSY.get_V_lim(reactive_power_control)
    ξ_Q = V_t / PSY.get_K_qi(reactive_power_control)
    # The current control uses the output of the voltage block only with Q_Flag = 1
    if V_Flag == 1 && PSY.get_Q_Flag(inner_control) == 1
        check_start_limits(dynamic_device, "reactive power Q_ext", q_elec_out, Q_lim_inner)
        check_start_limits(dynamic_device, "voltage V_oc", V_t, V_lim)
    else
        # Outside Q_lim_inner, the unused block is steady only with its output on a limit.
        V_pi_in = clamp(q_cmd, Q_lim_inner...) - q_elec_out
        if !iszero(V_pi_in)
            V_limit = V_pi_in > 0.0 ? V_lim.max : V_lim.min
            K_qp = PSY.get_K_qp(reactive_power_control)
            ξ_Q = (V_limit - K_qp * V_pi_in) / PSY.get_K_qi(reactive_power_control)
        end
    end
    #Update states
    reactive_states = @view internal_states[state_ct:end]
    if has_plant
        _set_plant_start!(
            reactive_states,
            Ref_Flag == 1 ? V_ref : q_elec_out,
            output,
            PSY.get_K_i(reactive_power_control),
            PSY.get_T_ft(reactive_power_control) / PSY.get_T_fv(reactive_power_control),
        )
    elseif PSY.get_PF_Flag(reactive_power_control)
        reactive_states[1] = p_elec_out #pr_flt
    end
    is_voltage && check_start_limits(dynamic_device, "voltage V_oc", V_t, V_lim)
    if V_Flag == 1
        reactive_states[end] = ξ_Q
    end
    #Update Inner Vars
    inner_vars[V_oc_var] = 0.0
    inner_vars[Iq_oc_var] = q_cmd / max(V_t, 0.01)
    return
end

# Smallest active power (pu) with a power factor to hold. A battery needs it at the bus and behind
# the filter: an idle one has only the loss of its filter behind it, which has no limit of its own.
const MIN_POWER_FACTOR_POWER = 0.01

function initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:BESSInverter},
    inner_vars::AbstractVector,
)
    P0, Q0, V0 = _converter_power(inner_vars)
    outer_control = get_outer_control(dynamic_device)
    active = get_active_power_control(outer_control)
    reactive = get_reactive_power_control(outer_control)
    # The current control adds its injection to the current of this reference.
    inner_control = PSY.get_inner_control(dynamic_device)
    _set_start_voltage!(dynamic_device, inner_control, V0)
    V_ref0 = _start_voltage(dynamic_device, inner_control)
    Q_ref0 = Q0 - V0 * _get_reactive_injection(inner_control, V_ref0, V0)
    check_start_limits(dynamic_device, "active power", P0, PSY.get_P_lim(active))
    check_start_limits(dynamic_device, "reactive power", Q_ref0, PSY.get_Q_lim(reactive))
    if PSY.get_FL_Q(reactive) == 1
        P_bus =
            inner_vars[Vr_inv_var] * inner_vars[Ir_filter_var] +
            inner_vars[Vi_inv_var] * inner_vars[Ii_filter_var]
        min(abs(P_bus), abs(P0)) < MIN_POWER_FACTOR_POWER && error(
            "$(PSY.get_name(dynamic_device)) starts with an active power of $P_bus pu at the bus and $P0 pu behind the filter, below $MIN_POWER_FACTOR_POWER pu, so FL_Q = 1 has no power factor to hold. Use FL_Q = 0 or 2.",
        )
        PSY.set_QP_ratio!(reactive, Q_ref0 / P0)
    end

    PSY.set_P_ref!(active, P0)
    set_P_ref(dynamic_device, P0)
    PSY.set_Q_ref!(reactive, Q_ref0)
    set_Q_ref(dynamic_device, Q_ref0)
    PSY.set_V_ref!(reactive, V0)
    set_V_ref(dynamic_device, V0)
    PSY.set_Q_ref!(PSY.get_converter(dynamic_device), Q0)

    start = Dict(:P_rl => P0, :P_m => P0, :V_m => V0)
    names = [PSY.get_states(active); PSY.get_states(reactive)]
    local_ix = get_local_state_ix(dynamic_device, BESSOuterControl)
    device_states[local_ix] .= get.(Ref(start), names, 0.0)
    inner_vars[P_ES_var] = P0
    inner_vars[Id_oc_var] = P0 / V0
    inner_vars[Iq_oc_var] = Q_ref0 / V0
    return
end

function initialize_outer!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:RECDInverter},
    inner_vars::AbstractVector,
)
    outer = get_outer_control(dynamic_device)
    active = get_active_power_control(outer)
    reactive = get_reactive_power_control(outer)
    inner = PSY.get_inner_control(dynamic_device)
    V, I = _terminal_phasors(inner_vars)
    P0, Q0, V0 = _converter_power(inner_vars)
    PSY.set_Q_ref!(PSY.get_converter(dynamic_device), Q0)
    inner_vars[P_ES_var] = P0

    _check_start(dynamic_device, active, "power order", P0, PSY.get_P_lim_inner(active))
    I_icv = _start_reactive_current!(dynamic_device, Q0, V0)
    V_local = _local_voltage(inner, V, I)
    is_voltage = _has_voltage_reference(reactive, inner)
    u = if is_voltage
        V_local - PSY.get_V_ref1(reactive)
    else
        PSY.get_Q_Flag(inner) ? Q0 : V0 * I_icv
    end
    PSY.get_Q_Flag(inner) && _check_start(
        dynamic_device,
        reactive,
        "voltage control",
        V_local,
        PSY.get_V_lim(reactive),
    )
    _check_start(dynamic_device, reactive, "reference", u, PSY.get_Q_lim_inner(reactive))
    if PSY.get_PF_Flag(reactive)
        _check_power_factor(dynamic_device, reactive, P0)
        PSY.set_QP_ratio!(reactive, u / P0)
    end
    Q_ref, V_ref = is_voltage ? (Q0, u) : (u, V0)
    _uses_plant(reactive) &&
        ((Q_ref, V_ref) = (Q0, _compensated_voltage(reactive, inner_vars)))
    PSY.set_P_ref!(active, P0)
    set_P_ref(dynamic_device, P0)
    PSY.set_Q_ref!(reactive, Q_ref)
    set_Q_ref(dynamic_device, Q_ref)
    PSY.set_V_ref!(reactive, V_ref)
    set_V_ref(dynamic_device, V_ref)

    states = view(device_states, get_local_state_ix(dynamic_device, RECDOuterControl))
    _set_start_states!(
        states,
        outer,
        Dict(:P_ord => P0, :P_rl => P0, :ξ_Q => V_local, :P_filt => P0),
    )
    if _uses_plant(active)
        _check_start(dynamic_device, active, "plant control", P0, PSY.get_P_lim(active))
        _set_plant_start!(states, P0, P0, PSY.get_K_ig(active))
    end
    if _uses_plant(reactive)
        _check_start(dynamic_device, reactive, "plant control", u, PSY.get_Q_lim(reactive))
        _check_freeze_start(dynamic_device, reactive, inner_vars)
        plant_states = view(states, (PSY.get_n_states(active) + 1):length(states))
        y = PSY.get_Ref_Flag(reactive) ? V_ref : Q0
        lead = PSY.get_T_ft(reactive) / PSY.get_T_fv(reactive)
        _set_plant_start!(plant_states, y, u, PSY.get_K_i(reactive), lead)
    end
    return
end
