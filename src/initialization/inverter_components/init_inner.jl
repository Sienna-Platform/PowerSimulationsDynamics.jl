_check_limiter(::Union{Nothing, PSY.CurrentLimitation}, dynamic_device, I) = nothing
# The integrators run slower in the band of this limiter, so a start must be below it. Without a
# state for the capacitor voltage, the reference and the output are an algebraic loop, and its gain
# in the band is about 1000.
function _check_limiter(limiter::PSY.PriorityOutputCurrentLimiter, dynamic_device, I)
    filter = PSY.get_filter(dynamic_device)
    is_algebraic = iszero(get(PSY.get_ext(filter), "is_filter_differential", true))::Bool
    (is_algebraic || iszero(PSY.get_cf(filter))) && throw(
        IS.ConflictingInputsError(
            "The PriorityOutputCurrentLimiter of $(PSY.get_name(dynamic_device)) needs a filter with the capacitor voltage as a state. Use a `cf` above zero, and remove `is_filter_differential` from the `ext` of the filter or set it to 1.0.",
        ),
    )
    I_max = PSY.get_I_max(limiter)
    I_start = (1 - PRIORITY_LIMITER_BAND) * I_max
    I < I_start && return
    error(
        "The operating point of $(PSY.get_name(dynamic_device)) is outside a limit: the current reference at the PriorityOutputCurrentLimiter = $I must be below $I_start, which is $(1 - PRIORITY_LIMITER_BAND) of I_max = $I_max. Change the operating point or the limit.",
    )
end

_set_voltage_state!(outer_states, ::OuterControl, V) = nothing
_set_voltage_state!(
    outer_states,
    ::OuterControl{PSY.ActiveVirtualOscillator, PSY.ReactiveVirtualOscillator},
    V,
) = outer_states[2] = V

function initialize_inner!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.VoltageModeControl, DC, P, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.VoltageModeControl)
    Ir_filter = device_states[external_ix[1]]
    Ii_filter = device_states[external_ix[2]]
    Ir_cnv = device_states[external_ix[3]]
    Ii_cnv = device_states[external_ix[4]]
    Vr_filter = device_states[external_ix[5]]
    Vi_filter = device_states[external_ix[6]]

    # At the start, the current reference is the current of the converter.
    limiter = PSY.get_current_limitation(dynamic_device)
    _check_limiter(limiter, dynamic_device, hypot(Ir_cnv, Ii_cnv))

    #Obtain inner variables for component
    ω_oc = get_ω_ref(dynamic_device)
    Vdc = inner_vars[Vdc_var]

    #Obtain output of converter
    Vr_cnv0 = inner_vars[Vr_cnv_var]
    Vi_cnv0 = inner_vars[Vi_cnv_var]

    #Get Voltage Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    kiv = PSY.get_kiv(inner_control)
    kffi = PSY.get_kffi(inner_control)
    cf = PSY.get_cf(filter)
    rv = PSY.get_rv(inner_control)
    lv = PSY.get_lv(inner_control)

    #Get Current Controller parameters
    kic = PSY.get_kic(inner_control)
    kffv = PSY.get_kffv(inner_control)
    lf = PSY.get_lf(filter)

    # The reference is the voltage behind the virtual impedance
    V_oc =
        complex(Vr_filter, Vi_filter) +
        (rv + ω_oc * lv * 1im) * complex(Ir_filter, Ii_filter)
    θ_oc = angle(V_oc)
    v_refr = abs(V_oc)
    #Reference Frame Transformations
    I_dq_filter = ri_dq(θ_oc + pi / 2) * [Ir_filter; Ii_filter]
    I_dq_cnv = ri_dq(θ_oc + pi / 2) * [Ir_cnv; Ii_cnv]
    V_dq_filter = ri_dq(θ_oc + pi / 2) * [Vr_filter; Vi_filter]
    V_dq_cnv0 = ri_dq(θ_oc + pi / 2) * [Vr_cnv0; Vi_cnv0]
    #Outputs of the integrators of the voltage and current controllers
    ξ_d = I_dq_cnv[d] + cf * ω_oc * V_dq_filter[q] - kffi * I_dq_filter[d]
    ξ_q = I_dq_cnv[q] - cf * ω_oc * V_dq_filter[d] - kffi * I_dq_filter[q]
    γ_d = V_dq_cnv0[d] + ω_oc * lf * I_dq_cnv[q] - kffv * V_dq_filter[d]
    γ_q = V_dq_cnv0[q] - ω_oc * lf * I_dq_cnv[d] - kffv * V_dq_filter[q]
    #Update angle:
    inner_vars[θ_oc_var] = θ_oc
    outer_ix = get_local_state_ix(dynamic_device, OuterControl)
    outer_states = @view device_states[outer_ix]
    #Assumes that angle is in second position
    outer_states[1] = θ_oc
    inner_vars[θ_oc_var] = θ_oc
    outer_control = get_outer_control(dynamic_device)
    _set_voltage_reference!(dynamic_device, outer_control, outer_states, v_refr)
    inner_vars[V_oc_var] = v_refr
    # Update state if OuterControl is VOC
    _set_voltage_state!(outer_states, get_outer_control(dynamic_device), v_refr)
    #Update Converter modulation
    m0_dq = (ri_dq(θ_oc + pi / 2) * [Vr_cnv0; Vi_cnv0]) ./ Vdc
    inner_vars[md_var] = m0_dq[d]
    inner_vars[mq_var] = m0_dq[q]
    #Update states
    inner_ix = get_local_state_ix(dynamic_device, PSY.VoltageModeControl)
    inner_states = @view device_states[inner_ix]
    inner_states[1] = _integrator_start(dynamic_device, "kiv", ξ_d, kiv) #ξ_d
    inner_states[2] = _integrator_start(dynamic_device, "kiv", ξ_q, kiv) #ξ_q
    inner_states[3] = _integrator_start(dynamic_device, "kic", γ_d, kic) #γ_d
    inner_states[4] = _integrator_start(dynamic_device, "kic", γ_q, kic) #γ_q
    inner_states[5] = V_dq_filter[d] #ϕ_d
    inner_states[6] = V_dq_filter[q] #ϕ_q
    return
end

function initialize_inner!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.CurrentModeControl, DC, P, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.CurrentModeControl)

    Ir_cnv = device_states[external_ix[3]]
    Ii_cnv = device_states[external_ix[4]]
    Vr_filter = device_states[external_ix[5]]
    Vi_filter = device_states[external_ix[6]]

    #Obtain inner variables for component
    ω_oc = get_ω_ref(dynamic_device)
    θ0_oc = inner_vars[θ_freq_estimator_var]
    Vdc = inner_vars[Vdc_var]
    Id_cnv_ref = inner_vars[Id_oc_var]
    Iq_cnv_ref = inner_vars[Iq_oc_var]

    #Obtain output of converter
    Vr_cnv0 = inner_vars[Vr_cnv_var]
    Vi_cnv0 = inner_vars[Vi_cnv_var]

    #Get Current Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    kpc = PSY.get_kpc(inner_control)
    kic = PSY.get_kic(inner_control)
    kffv = PSY.get_kffv(inner_control)
    lf = PSY.get_lf(filter)

    #Reference Frame Transformations
    I_dq_cnv = ri_dq(θ0_oc + pi / 2) * [Ir_cnv; Ii_cnv]
    V_dq_filter = ri_dq(θ0_oc + pi / 2) * [Vr_filter; Vi_filter]
    V_dq_cnv0 = ri_dq(θ0_oc + pi / 2) * [Vr_cnv0; Vi_cnv0]
    #Outputs of the integrators of the current controller
    γ_d = (
        V_dq_cnv0[d] - kpc * (Id_cnv_ref - I_dq_cnv[d]) + ω_oc * lf * I_dq_cnv[q] -
        kffv * V_dq_filter[d]
    )
    γ_q = (
        V_dq_cnv0[q] - kpc * (Iq_cnv_ref - I_dq_cnv[q]) - ω_oc * lf * I_dq_cnv[d] -
        kffv * V_dq_filter[q]
    )
    #Update Converter modulation
    m0_dq = (ri_dq(θ0_oc + pi / 2) * [Vr_cnv0; Vi_cnv0]) ./ Vdc
    inner_vars[md_var] = m0_dq[d]
    inner_vars[mq_var] = m0_dq[q]
    #Update states
    inner_ix = get_local_state_ix(dynamic_device, PSY.CurrentModeControl)
    inner_states = @view device_states[inner_ix]
    inner_states[1] = _integrator_start(dynamic_device, "kic", γ_d, kic) #γ_d
    inner_states[2] = _integrator_start(dynamic_device, "kic", γ_q, kic) #γ_q
    return
end

function initialize_inner!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.RECurrentControlB, DC, P, F, L},
    },
    inner_vars::AbstractVector,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    # Obtain inner variables for component
    Vr_filter = inner_vars[Vr_filter_var]
    Vi_filter = inner_vars[Vi_filter_var]
    V_t = sqrt(Vr_filter^2 + Vi_filter^2)
    Iq_cmd = inner_vars[Iq_ic_var]
    Ip_oc = inner_vars[Id_oc_var]
    Iq_oc = inner_vars[Iq_oc_var]

    #Get Current Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    Q_Flag = PSY.get_Q_Flag(inner_control)
    PQ_Flag = PSY.get_PQ_Flag(inner_control)
    _set_start_voltage!(dynamic_device, inner_control, V_t)

    Ip_min, Ip_max, Iq_min, Iq_max =
        current_limit_logic(inner_control, Val(PQ_Flag), V_t, Ip_oc, Iq_cmd)

    check_start_limits(
        dynamic_device,
        "terminal voltage V_t",
        V_t,
        PSY.get_Vdip_lim(inner_control),
    )
    check_start_limits(dynamic_device, "active current Ip", Ip_oc, (Ip_min, Ip_max))
    # The limit acts on the sum of the command and the reactive injection
    check_start_limits(dynamic_device, "reactive current Iq", Iq_cmd, (Iq_min, Iq_max))

    if Q_Flag == 0
        local_ix = get_local_state_ix(dynamic_device, PSY.RECurrentControlB)
        #Define internal states for Inner Control
        internal_states = @view device_states[local_ix]
        internal_states[1] = V_t
        internal_states[2] = Iq_oc
    else
        local_ix = get_local_state_ix(dynamic_device, PSY.RECurrentControlB)
        K_vi = PSY.get_K_vi(inner_control)
        V_ref0 = _start_voltage(dynamic_device, inner_control)
        Iq_inj = _get_reactive_injection(inner_control, V_ref0, V_t)
        check_start_limits(
            dynamic_device,
            "reactive current without the injection",
            Iq_cmd - Iq_inj,
            (Iq_min, Iq_max),
        )
        #Define internal states for Inner Control
        internal_states = @view device_states[local_ix]
        internal_states[1] = V_t
        internal_states[2] = (Iq_cmd - Iq_inj) / K_vi
    end
    return
end

# Reactive current before the injection at the start, which also sets the reference of the injection
function _start_reactive_current!(dynamic_device, Q0, V0)
    control = PSY.get_inner_control(dynamic_device)
    _set_start_voltage!(dynamic_device, control, V0)
    V_ref0 = _start_voltage(dynamic_device, control)
    return Q0 / V0 - _get_reactive_injection(control, V_ref0, V0)
end

_check_start(dynamic_device, control, name, value, limits) = check_start_limits(
    dynamic_device,
    "$name of its $(nameof(typeof(control)))",
    value,
    limits,
)

# Set the states of `control` that `start` has
_set_start_states!(states, control, start) =
    states .= get.(Ref(start), PSY.get_states(control), 0.0)

function initialize_inner!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{<:RECDInverter},
    inner_vars::AbstractVector,
)
    control = PSY.get_inner_control(dynamic_device)
    V, I = _terminal_phasors(inner_vars)
    P0, Q0, V0 = _converter_power(inner_vars)
    check(name, value, limits) = _check_start(dynamic_device, control, name, value, limits)
    check("terminal voltage", V0, PSY.get_Vdip_lim(control))
    check("terminal voltage for a block", V0, PSY.get_V_blk_lim(control))

    I_icv = _start_reactive_current!(dynamic_device, Q0, V0)
    commands =
        _limit_commands(control, VoltageLogic(), V0, P0 / V0, (I_min, I_max) -> Q0 / V0)
    check("active current", P0 / V0, commands.Ip_lim)
    check("reactive current", Q0 / V0, commands.Iq_lim)
    PSY.get_Q_Flag(control) &&
        check("reactive current without the injection", I_icv, commands.Iq_lim)

    _set_start_states!(
        view(device_states, get_local_state_ix(dynamic_device, PSY.RECurrentControlD)),
        control,
        Dict(
            :Vt_filt => V0,
            :V_cmp => _local_voltage(control, V, I),
            :ξ_icv => I_icv,
            :I_icv => I_icv,
        ),
    )
    inner_vars[Id_ic_var] = P0 / V0
    inner_vars[Iq_ic_var] = Q0 / V0
    return
end
