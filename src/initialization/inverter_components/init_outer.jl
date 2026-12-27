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
    has_plant = _has_plant_control(reactive_power_control)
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

    #Get Outer Controller parameters
    Freq_Flag = PSY.get_Freq_Flag(active_power_control) #Frequency Flag

    #Set state counter for variable number of states due to flags
    state_ct = 1

    #Update inner_vars
    inner_vars[P_ES_var] = p_elec_out

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, outer_control)
    internal_states = @view device_states[local_ix]

    if has_plant && Freq_Flag == 1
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
        has_plant || check_start_limits(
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
    PF_Flag = PSY.get_PF_Flag(reactive_power_control)
    V_Flag = PSY.get_V_Flag(reactive_power_control)
    Q_lim = PSY.get_Q_lim(reactive_power_control)
    has_plant &&
        check_start_limits(dynamic_device, "reactive power q_oc", q_cmd, Q_lim)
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
    PF_Flag == 0 || error("Flags for Generic Renewable Model not supported yet")
    #Update states
    reactive_states = @view internal_states[state_ct:end]
    if has_plant
        _set_plant_start!(
            reactive_states,
            Ref_Flag == 1 ? V_ref : q_elec_out,
            q_cmd,
            PSY.get_K_i(reactive_power_control),
            PSY.get_T_ft(reactive_power_control) / PSY.get_T_fv(reactive_power_control),
        )
    elseif _has_voltage_reference_AB(reactive_power_control, inner_control)
        check_start_limits(dynamic_device, "voltage V_oc", V_t, V_lim)
    end
    if V_Flag == 1
        reactive_states[end] = ξ_Q
    end
    #Update Inner Vars
    # TODO: Fix and debug V_Flag = 0 when Q_Flag = 1, with the plant control
    inner_vars[V_oc_var] = 0.0
    inner_vars[Iq_oc_var] = q_cmd / max(V_t, 0.01)
    return
end
