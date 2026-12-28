function mass_matrix_outer_entries!(
    mass_matrix,
    outer_control::O,
    global_index::Base.ImmutableDict{Symbol, Int64},
) where {O <: OuterControl}
    @debug "Using default mass matrix entries $O"
end

#####################################################
### Auxiliary ODE calculations via Flags dispatch ###
#####################################################

### Plant control REPC_A ###
# Whether the output of the plant control acts. A power factor replaces its reactive part.
_uses_plant(control::PlantActiveControl) =
    PSY.get_Plant_Flag(control) && PSY.get_Freq_Flag(control)
_uses_plant(control::PlantReactiveControl) =
    PSY.get_Plant_Flag(control) && !PSY.get_PF_Flag(control)

# Below V_frz, the integrator of the reactive power or of the voltage stops. The voltage is that of
# the bus, without a filter and without the line drop compensation.
_has_sides(control::PlantReactiveControl) =
    _uses_plant(control) && PSY.get_V_frz(control) > 0.0

function _measure(wrapper::DynamicWrapper, ::PlantReactiveControl, inputs, x)
    ix = get_bus_ix(wrapper)
    return hypot(x[ix], x[ix + get_bus_count(inputs)])
end

_find_sides(control::PlantReactiveControl, V, _) = (V < PSY.get_V_frz(control),)

_get_margins(control::PlantReactiveControl, V, _) = (V - PSY.get_V_frz(control),)

# The voltage V_frz itself does not stop the integrator.
_get_flags(::PlantReactiveControl, _) = (true,)

# Only a run holds the side. Without it, the integrator does not stop.
_get_sides(wrapper::DynamicWrapper, ::PlantReactiveControl) =
    get(get_ext(wrapper), "plant_freeze", nothing)::Union{Nothing, Tuple{Bool}}
_hold_sides!(wrapper::DynamicWrapper, ::PlantReactiveControl, sides) =
    get_ext(wrapper)["plant_freeze"] = sides
_release_sides!(wrapper::DynamicWrapper, control::PlantReactiveControl) =
    _hold_sides!(wrapper, control, nothing)
_get_idle_sides(::DynamicWrapper, ::PlantReactiveControl) = (false,)

_is_frozen(wrapper::DynamicWrapper, control::PlantReactiveControl) =
    _get_sides(wrapper, control) === (true,)

# It gives the references of the electrical control, and its states are the first ones of the
# active and of the reactive control.

function _mdl_ode_plant_active_control!(
    active_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    active_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    p_elec_out::ACCEPTED_REAL_TYPES,
    ω_plant::ACCEPTED_REAL_TYPES,
    active_power_control::PSY.ActivePowerControl,
    dynamic_device::DynamicWrapper,
)
    #Obtain external parameters
    p_ref = get_P_ref(dynamic_device)
    ω_ref = get_ω_ref(dynamic_device)

    #Obtain additional Active Power Controller parameters
    K_pg = PSY.get_K_pg(active_power_control)
    K_ig = PSY.get_K_ig(active_power_control)
    T_p = PSY.get_T_p(active_power_control)
    fdbd1, fdbd2 = PSY.get_fdbd_pnts(active_power_control)
    fe_min, fe_max = PSY.get_fe_lim(active_power_control)
    P_min, P_max = PSY.get_P_lim(active_power_control)
    T_g = PSY.get_T_g(active_power_control)
    D_dn = PSY.get_D_dn(active_power_control)
    D_up = PSY.get_D_up(active_power_control)

    #Define internal states of the plant control
    p_flt = active_controller_states[1]
    ξ_P = active_controller_states[2]
    p_ext = active_controller_states[3]

    #Compute additional terms
    p_droop = droop_function(ω_ref - ω_plant, fdbd1, fdbd2, D_dn, D_up)
    p_err = clamp(p_ref + p_droop - p_flt, fe_min, fe_max)

    #Compute block derivatives
    _, dpflt_dt = low_pass(p_elec_out, p_flt, 1.0, T_p)
    P_pi, dξP_dt = pi_block_nonwindup(p_err, ξ_P, K_pg, K_ig, P_min, P_max)
    _, dpext_dt = low_pass(P_pi, p_ext, 1.0, T_g)

    #Update ODEs
    active_controller_ode[1] = dpflt_dt
    active_controller_ode[2] = dξP_dt
    active_controller_ode[3] = dpext_dt
    return p_ext
end

# Without a measurement, the frequency has no effect.
function _get_plant_frequency(dynamic_device, device_states, inner_vars, ω_sys)
    _measures_frequency(dynamic_device) || return ω_sys
    V_R, V_I = inner_vars[Vr_inv_var], inner_vars[Vi_inv_var]
    return _get_measured_frequency(dynamic_device, device_states, V_R, V_I)
end

# Voltage that the plant controller REPCA regulates, from the voltage and the current at the
# terminal: |V - (R_c + jX_c) I| with line drop compensation, or |V| + K_c * Q without it
function _compensated_voltage(
    reactive_power_control::PSY.ReactivePowerControl,
    inner_vars::AbstractVector,
)
    V_R = inner_vars[Vr_inv_var]
    V_I = inner_vars[Vi_inv_var]
    I_R = inner_vars[Ir_inv_var]
    I_I = inner_vars[Ii_inv_var]
    if PSY.get_VC_Flag(reactive_power_control) == 0
        q = V_I * I_R - V_R * I_I
        return sqrt(V_R^2 + V_I^2) + PSY.get_K_c(reactive_power_control) * q
    end
    R_c = PSY.get_R_c(reactive_power_control)
    X_c = PSY.get_X_c(reactive_power_control)
    return sqrt((V_R - R_c * I_R + X_c * I_I)^2 + (V_I - R_c * I_I - X_c * I_R)^2)
end

# Quantity that the plant control regulates and its reference: the voltage with Ref_Flag = 1,
# otherwise the reactive power. The voltage is that of the bus of the plant with K_c = 0
# (VC_Flag = 0) or with Rc = Xc = 0 (VC_Flag = 1).
_get_plant_signals(::Val{true}, reactive_power_control, _, dynamic_device, inner_vars) =
    (_compensated_voltage(reactive_power_control, inner_vars), get_V_ref(dynamic_device))
_get_plant_signals(::Val{false}, _, q_elec_out, dynamic_device, _) =
    (q_elec_out, get_Q_ref(dynamic_device))

function _mdl_ode_plant_reactive_control!(
    reactive_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    reactive_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    q_elec_out::ACCEPTED_REAL_TYPES,
    Ref_Flag::Val,
    reactive_power_control::PSY.ReactivePowerControl,
    dynamic_device::DynamicWrapper,
    inner_vars::AbstractVector,
)
    # Get Reactive Controller parameters
    T_fltr = PSY.get_T_fltr(reactive_power_control)
    K_p = PSY.get_K_p(reactive_power_control)
    K_i = PSY.get_K_i(reactive_power_control)
    T_ft = PSY.get_T_ft(reactive_power_control)
    T_fv = PSY.get_T_fv(reactive_power_control)
    e_min, e_max = PSY.get_e_lim(reactive_power_control)
    dbd1, dbd2 = PSY.get_dbd_pnts(reactive_power_control)
    Q_min, Q_max = PSY.get_Q_lim(reactive_power_control)

    #Define internal states of the plant control
    y_flt = reactive_controller_states[1] #q_flt or V_cflt
    ξq_oc = reactive_controller_states[2]
    q_LL = reactive_controller_states[3]

    #Compute additional variables
    y, y_ref = _get_plant_signals(
        Ref_Flag,
        reactive_power_control,
        q_elec_out,
        dynamic_device,
        inner_vars,
    )
    q_err = clamp(deadband_function(y_ref - y_flt, dbd1, dbd2), e_min, e_max)

    #Compute block derivatives
    _, dyflt_dt = low_pass(y, y_flt, 1.0, T_fltr)
    Q_pi_sat, dξqoc_dt = pi_block_nonwindup(q_err, ξq_oc, K_p, K_i, Q_min, Q_max)
    Q_ext, dqLL_dt = lead_lag(Q_pi_sat, q_LL, 1.0, T_ft, T_fv)

    #Update ODEs
    reactive_controller_ode[1] = dyflt_dt
    reactive_controller_ode[2] =
        _is_frozen(dynamic_device, reactive_power_control) ? zero(dξqoc_dt) : dξqoc_dt
    reactive_controller_ode[3] = dqLL_dt
    return Q_ext
end

### Active Controllers ###

# Power order of REECB from the reference `p_ref`, with the state `n`
function _mdl_ode_power_order_AB!(ode, states, n, p_ref, active_power_control)
    p_ord_sat, ode[n] = low_pass_nonwindup_ramp_limits(
        p_ref,
        states[n],
        1.0,
        PSY.get_T_pord(active_power_control),
        PSY.get_P_lim_inner(active_power_control)...,
        PSY.get_dP_lim(active_power_control)...,
    )
    return p_ord_sat
end

# Order of Flags are:
# plant control, Freq_Flag

#Freq_Flag = 1
function _mdl_ode_RE_active_controller_AB!(
    active_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    active_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    p_elec_out::ACCEPTED_REAL_TYPES,
    ω_plant::ACCEPTED_REAL_TYPES,
    ::Val{true},
    ::Val{true},
    active_power_control::PSY.ActivePowerControl,
    dynamic_device::DynamicWrapper,
)
    p_ext = _mdl_ode_plant_active_control!(
        active_controller_ode,
        active_controller_states,
        p_elec_out,
        ω_plant,
        active_power_control,
        dynamic_device,
    )
    return _mdl_ode_power_order_AB!(
        active_controller_ode,
        active_controller_states,
        4,
        p_ext,
        active_power_control,
    )
end

#Freq_Flag = 0
function _mdl_ode_RE_active_controller_AB!(
    active_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    active_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    p_elec_out::ACCEPTED_REAL_TYPES,
    ω_plant::ACCEPTED_REAL_TYPES,
    ::Val{true},
    ::Val{false},
    active_power_control::PSY.ActivePowerControl,
    dynamic_device::DynamicWrapper,
)
    T_pord = PSY.get_T_pord(active_power_control)
    p_ord, active_controller_ode[1] =
        low_pass(get_P_ref(dynamic_device), active_controller_states[1], 1.0, T_pord)
    return p_ord
end

# Without the plant control
_mdl_ode_RE_active_controller_AB!(
    active_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    active_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::ACCEPTED_REAL_TYPES,
    ::ACCEPTED_REAL_TYPES,
    ::Val{false},
    ::Val,
    active_power_control::PSY.ActivePowerControl,
    dynamic_device::DynamicWrapper,
) = _mdl_ode_power_order_AB!(
    active_controller_ode,
    active_controller_states,
    1,
    get_P_ref(dynamic_device),
    active_power_control,
)

### Reactive Controllers ###

# V_Flag == 1: PI control of the reactive power
# Compliant, except plant Q (Ref_Flag = 0) with Q_Flag = 0 of the inner control
function _mdl_ode_RE_reactive_controller_AB!(
    reactive_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    reactive_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    q_elec_out::ACCEPTED_REAL_TYPES,
    Q_ext::ACCEPTED_REAL_TYPES,
    ::Val{true},
    reactive_power_control::PSY.ReactivePowerControl,
)
    Q_min_inner, Q_max_inner = PSY.get_Q_lim_inner(reactive_power_control)
    V_pi_in = clamp(Q_ext, Q_min_inner, Q_max_inner) - q_elec_out
    V_pi_sat, reactive_controller_ode[end] = pi_block_nonwindup(
        V_pi_in,
        reactive_controller_states[end],
        PSY.get_K_qp(reactive_power_control),
        PSY.get_K_qi(reactive_power_control),
        PSY.get_V_lim(reactive_power_control)...,
    )
    return V_pi_sat
end

# V_Flag == 0: the reference is the voltage. Without the plant control, it is V_ref.
# With Q_Flag = 0, plant Q (Ref_Flag = 0) does not meet the CAISO requirements, and plant V does.
_mdl_ode_RE_reactive_controller_AB!(
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::ACCEPTED_REAL_TYPES,
    Q_ext::ACCEPTED_REAL_TYPES,
    ::Val{false},
    reactive_power_control::PSY.ReactivePowerControl,
) = clamp(Q_ext, PSY.get_V_lim(reactive_power_control)...)

# The reference of the electrical control is a voltage.
_has_voltage_reference(
    control::PlantReactiveControl,
    inner::Union{PSY.RECurrentControlB, PSY.RECurrentControlD},
) = PSY.get_Q_Flag(inner) && !PSY.get_V_Flag(control)

# Reactive power for each pu of active power, which the start sets with PF_Flag = 1
_set_QP_ratio!(wrapper::DynamicWrapper, ratio::Float64) =
    get_ext(wrapper)["QP_ratio"] = ratio
_get_QP_ratio(wrapper::DynamicWrapper) = get(get_ext(wrapper), "QP_ratio", 0.0)::Float64

mass_matrix_outer_entries!(
    mass_matrix,
    outer::OuterControl{PSY.ActiveRenewableControllerAB, PSY.ReactiveRenewableControllerAB},
    global_index::Base.ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :pr_flt => PSY.get_T_p(get_reactive_power_control(outer)),
)

############################################
### ODE calculations via device dispatch ###
############################################

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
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
    h,
    t,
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

    #Obtain inner variables for component
    ω_pll = inner_vars[ω_freq_estimator_var]

    #Get Active Power Controller parameters
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    Ta = PSY.get_Ta(active_power_control) #VSM Inertia constant
    kd = PSY.get_kd(active_power_control) #VSM damping constant
    kω = PSY.get_k_frequency(active_power_control) #Frequency droop gain
    f0 = get_system_base_frequency(dynamic_device)
    ωb = 2 * pi * f0 #Rated angular frequency

    #Get Reactive Power Controller parameters
    reactive_power_control = get_reactive_power_control(outer_control)
    kq = PSY.get_kq(reactive_power_control) #Reactive power droop gain
    ωf = 2 * π * PSY.get_reactive_power_filter_frequency(reactive_power_control) #Reactive power filter cutoff frequency

    #Obtain external parameters
    p_ref = get_P_ref(dynamic_device)
    ω_ref = get_ω_ref(dynamic_device)
    V_ref = get_V_ref(dynamic_device)
    q_ref = get_Q_ref(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.VirtualInertia, PSY.ReactivePowerDroop},
    )

    #Define internal states for Outer Control
    internal_states = @view device_states[local_ix]
    θ_oc = internal_states[1]
    ω_oc = internal_states[2]
    qm = internal_states[3]

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Compute block derivatives
    _, dqm_dt = low_pass(q_elec_out, qm, 1.0, 1.0 / ωf)

    #Compute 3 states ODEs
    output_ode[local_ix[1]] = ωb * (ω_oc - ω_sys)
    output_ode[local_ix[2]] =
        (p_ref / Ta - p_elec_out / Ta - kd * (ω_oc - ω_pll) / Ta - kω * (ω_oc - ω_ref) / Ta)
    output_ode[local_ix[3]] = dqm_dt

    #Update inner vars
    inner_vars[θ_oc_var] = θ_oc
    inner_vars[ω_oc_var] = ω_oc
    inner_vars[V_oc_var] = V_ref + kq * (q_ref - qm)
    return
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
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
    h,
    t,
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

    #Get Active Power Controller parameters
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    Rp = PSY.get_Rp(active_power_control) #Droop Gain
    ωz = 2 * π * PSY.get_active_power_filter_frequency(active_power_control) #Frequency cutoff frequency
    f0 = get_system_base_frequency(dynamic_device)
    ωb = 2 * pi * f0 #Rated angular frequency

    #Get Reactive Power Controller parameters
    reactive_power_control = get_reactive_power_control(outer_control)
    kq = PSY.get_kq(reactive_power_control) #Reactive power droop gain
    ωf = 2 * π * PSY.get_reactive_power_filter_frequency(reactive_power_control) #Reactive power filter cutoff frequency

    #Obtain external parameters
    p_ref = get_P_ref(dynamic_device)
    ω_ref = get_ω_ref(dynamic_device)
    V_ref = get_V_ref(dynamic_device)
    q_ref = get_Q_ref(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.ActivePowerDroop, PSY.ReactivePowerDroop},
    )

    #Define internal states for frequency estimator
    internal_states = @view device_states[local_ix]
    θ_oc = internal_states[1]
    pm = internal_states[2]
    qm = internal_states[3]

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Compute Frequency from Droop
    ω_oc = ω_ref + Rp * (p_ref - pm)

    #Compute block derivatives
    _, dpm_dt = low_pass(p_elec_out, pm, 1.0, 1.0 / ωz)
    _, dqm_dt = low_pass(q_elec_out, qm, 1.0, 1.0 / ωf)

    #Compute 3 states ODEs
    output_ode[local_ix[1]] = ωb * (ω_oc - ω_sys)
    output_ode[local_ix[2]] = dpm_dt
    output_ode[local_ix[3]] = dqm_dt

    #Update inner vars
    inner_vars[θ_oc_var] = θ_oc
    inner_vars[ω_oc_var] = ω_oc
    inner_vars[V_oc_var] = V_ref + kq * (q_ref - qm)
    return
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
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
    h,
    t,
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

    #Get Active Power Controller parameters
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    k1 = PSY.get_k1(active_power_control)
    ψ = PSY.get_psi(active_power_control)
    f0 = get_system_base_frequency(dynamic_device)
    ωb = 2 * pi * f0 #Rated angular frequency

    #Get Reactive Power Controller parameters
    reactive_power_control = get_reactive_power_control(outer_control)
    k2 = PSY.get_k2(reactive_power_control)

    #Obtain external parameters
    p_ref = get_P_ref(dynamic_device)
    ω_ref = get_ω_ref(dynamic_device)
    V_ref = get_V_ref(dynamic_device)
    q_ref = get_Q_ref(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.ActiveVirtualOscillator, PSY.ReactiveVirtualOscillator},
    )

    #Define internal states for frequency estimator
    internal_states = @view device_states[local_ix]
    θ_oc = internal_states[1]
    E_oc = internal_states[2]

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Compute Frequency from VOC
    γ = ψ - pi / 2
    ω_oc =
        ω_ref +
        (k1 / E_oc^2) * (cos(γ) * (p_ref - p_elec_out) + sin(γ) * (q_ref - q_elec_out))

    #Compute voltage derivatives
    dEoc_dt =
        ωb * (
            (k1 / E_oc) * (-sin(γ) * (p_ref - p_elec_out) + cos(γ) * (q_ref - q_elec_out)) +
            k2 * (V_ref^2 - E_oc^2) * E_oc
        )

    #Compute 2 states ODEs
    output_ode[local_ix[1]] = ωb * (ω_oc - ω_sys)
    output_ode[local_ix[2]] = dEoc_dt

    #Update inner vars
    inner_vars[θ_oc_var] = θ_oc
    inner_vars[ω_oc_var] = ω_oc
    inner_vars[V_oc_var] = E_oc
    return
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::ACCEPTED_REAL_TYPES,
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
    h,
    t,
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

    #Obtain inner variables for component
    θ_pll = inner_vars[θ_freq_estimator_var]
    ω_pll = inner_vars[ω_freq_estimator_var]

    #Get Active Power Controller parameters
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    Kp_p = PSY.get_Kp_p(active_power_control) #Proportional Gain
    Ki_p = PSY.get_Ki_p(active_power_control) #Integral Gain
    ωz = 2 * π * PSY.get_active_power_filter_frequency(active_power_control) #Frequency cutoff frequency

    #Get Reactive Power Controller parameters
    reactive_power_control = get_reactive_power_control(outer_control)
    Kp_q = PSY.get_Kp_q(reactive_power_control) #Proportional Gain
    Ki_q = PSY.get_Ki_q(reactive_power_control) #Integral Gain
    ωf = 2 * π * PSY.get_reactive_power_filter_frequency(reactive_power_control) #Reactive power filter cutoff frequency

    #Obtain external parameters
    p_ref = get_P_ref(dynamic_device)
    q_ref = get_Q_ref(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(
        dynamic_device,
        OuterControl{PSY.ActivePowerPI, PSY.ReactivePowerPI},
    )

    #Define internal states for outer control
    internal_states = @view device_states[local_ix]
    σp_oc = internal_states[1]
    p_oc = internal_states[2]
    σq_oc = internal_states[3]
    q_oc = internal_states[4]

    #Obtain additional expressions
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter

    #Compute block derivatives
    Id_pi, dσpoc_dt = pi_block(p_ref - p_oc, σp_oc, Kp_p, Ki_p)
    _, dpoc_dt = low_pass(p_elec_out, p_oc, 1.0, 1.0 / ωz)
    Iq_pi, dσqoc_dt = pi_block(q_ref - q_oc, σq_oc, Kp_q, Ki_q)
    _, dqoc_dt = low_pass(q_elec_out, q_oc, 1.0, 1.0 / ωf)

    #Compute 4 states ODEs
    output_ode[local_ix[1]] = dσpoc_dt
    output_ode[local_ix[2]] = dpoc_dt
    output_ode[local_ix[3]] = dσqoc_dt
    output_ode[local_ix[4]] = dqoc_dt

    #Update inner vars
    inner_vars[θ_oc_var] = θ_pll
    inner_vars[ω_oc_var] = ω_pll
    inner_vars[Id_oc_var] = Id_pi
    # The PLL drives v_q to zero, so q_elec_out = -v_d * i_q: the q-axis gain is negative
    inner_vars[Iq_oc_var] = -Iq_pi
    return
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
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
    h,
    t,
) where {
    C <: PSY.Converter,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    _mdl_outer_ode_AB!(device_states, output_ode, inner_vars, ω_sys, dynamic_device)
    return
end

# Plant control REPC_A and the outer part of the electrical control REEC_B
function _mdl_outer_ode_AB!(device_states, output_ode, inner_vars, ω_sys, dynamic_device)
    inner_ctrl = PSY.get_inner_control(dynamic_device)
    inner_ctrl_ix = get_local_state_ix(dynamic_device, typeof(inner_ctrl))
    inner_ctrl_states = @view device_states[inner_ctrl_ix]
    Vt_filt = inner_ctrl_states[1]
    is_dip = _is_dip(dynamic_device, inner_ctrl)

    #Monitoring power from other branch not supported.
    Vr_filter = inner_vars[Vr_filter_var]
    Vi_filter = inner_vars[Vi_filter_var]
    Ir_filter = inner_vars[Ir_filter_var]
    Ii_filter = inner_vars[Ii_filter_var]
    p_elec_out = Ir_filter * Vr_filter + Ii_filter * Vi_filter

    Ir_cnv = inner_vars[Ir_cnv_var]
    Ii_cnv = inner_vars[Ii_cnv_var]
    Ir_cap = Ir_filter - Ir_cnv
    Ii_cap = Ii_filter - Ii_cnv
    Q_cap = -Ii_cap * Vr_filter + Ir_cap * Vi_filter
    q_elec_out = -Ii_filter * Vr_filter + Ir_filter * Vi_filter - Q_cap

    #Get Active Power Controller parameters
    outer_control = get_outer_control(dynamic_device)
    active_power_control = get_active_power_control(outer_control)
    #Note: Monitoring power from other branch not supported.
    Freq_Flag = PSY.get_Freq_Flag(active_power_control) #Frequency Flag

    #Get Reactive Power Controller parameters
    reactive_power_control = get_reactive_power_control(outer_control)
    #Note: Monitoring power from other branch not supported.
    Ref_Flag = PSY.get_Ref_Flag(reactive_power_control)
    PF_Flag = PSY.get_PF_Flag(reactive_power_control)
    V_Flag = PSY.get_V_Flag(reactive_power_control)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, outer_control)
    internal_states = @view device_states[local_ix]
    internal_ode = @view output_ode[local_ix]
    active_n_states = PSY.get_n_states(active_power_control)
    reactive_n_states = PSY.get_n_states(reactive_power_control)
    active_ix_range = 1:active_n_states
    reactive_ix_range = (active_n_states + 1):(active_n_states + reactive_n_states)
    active_states = @view internal_states[active_ix_range]
    reactive_states = @view internal_states[reactive_ix_range]
    active_ode = @view internal_ode[active_ix_range]
    reactive_ode = @view internal_ode[reactive_ix_range]

    ω_plant = _get_plant_frequency(dynamic_device, device_states, inner_vars, ω_sys)

    #Dispatch active power controller
    V_div = max(Vt_filt, VOLTAGE_DIVISION_LOWER_BOUND)
    p_ord = _mdl_ode_RE_active_controller_AB!(
        active_ode,
        active_states,
        p_elec_out,
        ω_plant,
        Val(PSY.get_Plant_Flag(active_power_control)),
        Val(Freq_Flag),
        active_power_control,
        dynamic_device,
    )
    is_dip && (active_ode[end] = zero(p_ord))
    inner_vars[Id_oc_var] = p_ord / V_div

    #Dispatch reactive power controller
    Q_ext = if PF_Flag
        P_filt = reactive_states[1]
        T_p = PSY.get_T_p(reactive_power_control)
        reactive_ode[1] = low_pass_mass_matrix(p_elec_out, P_filt, 1.0, T_p)[2]
        _get_QP_ratio(dynamic_device) * P_filt
    elseif _uses_plant(reactive_power_control)
        _mdl_ode_plant_reactive_control!(
            reactive_ode,
            reactive_states,
            q_elec_out,
            Val(Ref_Flag),
            reactive_power_control,
            dynamic_device,
            inner_vars,
        )
    elseif _has_voltage_reference(reactive_power_control, inner_ctrl)
        oftype(q_elec_out, get_V_ref(dynamic_device))
    else
        oftype(q_elec_out, get_Q_ref(dynamic_device))
    end
    V_oc = _mdl_ode_RE_reactive_controller_AB!(
        reactive_ode,
        reactive_states,
        q_elec_out,
        Q_ext,
        Val(V_Flag),
        reactive_power_control,
    )
    is_dip && V_Flag && (reactive_ode[end] = zero(V_oc))
    inner_vars[V_oc_var] = V_oc - Vt_filt
    inner_vars[Iq_oc_var] = Q_ext / V_div
    return
end

const _Damping = Union{Val{1}, Val{3}}

const _Regulation = Union{Val{2}, Val{3}}

# Damping branch of Figure 3, with the states x_w, x_l and x_lg
_damping_power!(output_ode, states, Δf, active, ::Val) = zero(Δf)

function _damping_power!(output_ode, states, Δf, active, ::_Damping)
    T_w = PSY.get_T_w(active)
    K = PSY.get_K_osc(active) * PSY.get_K_w(active) * T_w
    y_w, output_ode[1] = high_pass_mass_matrix(Δf, states[1], K, T_w)
    y_l, output_ode[2] = lead_lag_mass_matrix(
        y_w,
        states[2],
        1.0,
        PSY.get_T_l1(active),
        PSY.get_T_l2(active),
    )
    y_lg, output_ode[3] = lead_lag_mass_matrix(
        y_l,
        states[3],
        1.0,
        PSY.get_T_lg1(active),
        PSY.get_T_lg2(active),
    )
    return _clamp(y_lg, PSY.get_P_lim(active)...)
end

# Frequency regulation of Figure 3. The PI control has the state x_i, the last one.
_regulation_power!(output_ode, states, Δf, active, ::Val) = zero(Δf)

function _regulation_power!(output_ode, states, Δf, active, ::_Regulation)
    P_min, P_max = PSY.get_P_lim(active)
    K_d = PSY.get_K_d(active)
    if !iszero(K_d)
        db = PSY.get_db_p(active)
        return _clamp(K_d * deadband_function(-Δf, -db, db), P_min, P_max)
    end
    y = -PSY.get_K_pf(active) * Δf + states[end]
    ΔP = _clamp(y, P_min, P_max)
    output_ode[end] = -PSY.get_K_if(active) * Δf + PSY.get_K_wd(active) * (ΔP - y)
    return ΔP
end

# Measured frequency deviation. Without a use for it, there is no state.
_frequency_deviation!(output_ode, states, deviation, active, ::Val{0}) = zero(deviation)

function _frequency_deviation!(output_ode, states, deviation, active, ::Val)
    output_ode[1] = deviation - states[1]
    return states[1]
end

# Figure 3: reference of the active power
function _bess_active_power!(output_ode, states, active, deviation, P_ref)
    mode = Val(PSY.get_FL_P(active))
    dP_lim = PSY.get_dP_lim(active)
    n = _has_ramp_limit(dP_lim) ? 1 : 0
    frequency_range = (n + 1):length(states)
    dx, x = view(output_ode, frequency_range), view(states, frequency_range)
    Δf = _frequency_deviation!(dx, x, deviation, active, mode)
    damping_range = 2:length(x)
    P_pod =
        _damping_power!(view(dx, damping_range), view(x, damping_range), Δf, active, mode)
    P = P_ref + _regulation_power!(dx, x, Δf, active, mode)
    if n == 1
        output_ode[1] = _rate_limit(P, states[1], dP_lim...)
        P = states[1]
    end
    return _clamp(P - P_pod, PSY.get_P_lim(active)...)
end

# Figure 4 before its limits. The second state depends on the mode.
_bess_reactive_power!(output_ode, states, reactive, P, V_ref, Q_ref, ::Val{0}) = Q_ref

function _bess_reactive_power!(output_ode, states, reactive, P, V_ref, Q_ref, ::Val{1})
    output_ode[2] = P - states[2]
    return PSY.get_QP_ratio(reactive) * states[2]
end

function _bess_reactive_power!(output_ode, states, reactive, P, V_ref, Q_ref, ::Val{2})
    db = PSY.get_db_q(reactive)
    error = deadband_function(V_ref - states[1], -db, db)
    Q, output_ode[2] =
        pi_block(error, states[2], PSY.get_Kp_vr(reactive), PSY.get_Ki_vr(reactive))
    return Q_ref + Q
end

function mass_matrix_outer_entries!(
    mass_matrix,
    outer_control::BESSOuterControl,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    active = get_active_power_control(outer_control)
    reactive = get_reactive_power_control(outer_control)
    for (state, T) in (
        (:Δf_m, PSY.get_T_rf(active)),
        (:x_w, PSY.get_T_w(active)),
        (:x_l, PSY.get_T_l2(active)),
        (:x_lg, PSY.get_T_lg2(active)),
        (:V_m, PSY.get_T_rv(reactive)),
        (:P_m, PSY.get_T_p(reactive)),
    )
        haskey(global_index, state) || continue
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:BESSInverter},
    h,
    t,
)
    outer_control = get_outer_control(dynamic_device)
    active = get_active_power_control(outer_control)
    reactive = get_reactive_power_control(outer_control)
    local_ix = get_local_state_ix(dynamic_device, BESSOuterControl)
    n_active = PSY.get_n_states(active)
    active_ix = view(local_ix, 1:n_active)
    reactive_ix = view(local_ix, (n_active + 1):length(local_ix))

    # The frequency estimator runs before the outer control.
    P_ref = _bess_active_power!(
        view(output_ode, active_ix),
        view(device_states, active_ix),
        active,
        inner_vars[ω_freq_estimator_var] - get_ω_ref(dynamic_device),
        get_P_ref(dynamic_device),
    )

    P, _, V = _converter_power(inner_vars)
    reactive_ode = view(output_ode, reactive_ix)
    reactive_states = view(device_states, reactive_ix)
    reactive_ode[1] = V - reactive_states[1]
    Q_ref = _bess_reactive_power!(
        reactive_ode,
        reactive_states,
        reactive,
        P,
        get_V_ref(dynamic_device),
        get_Q_ref(dynamic_device),
        Val(PSY.get_FL_Q(reactive)),
    )

    # Equation (15) of the paper, with the sign of the reactive current of RECurrentControlB
    V_m = max(reactive_states[1], VOLTAGE_DIVISION_LOWER_BOUND)
    inner_vars[Id_oc_var] = P_ref / V_m
    inner_vars[Iq_oc_var] = _clamp(Q_ref, PSY.get_Q_lim(reactive)...) / V_m
    return
end

# The states of the plant control are the first ones.
_count_plant_states(control) = _uses_plant(control) ? 3 : 0

# Voltage reference of the reactive power control, or `u` itself if it is a voltage. `u` is the
# reference after its limits.
function _voltage_reference!(ode, states, control, inner, inner_states, u, Q, Ip, logic)
    V_lim = PSY.get_V_lim(control)
    PSY.get_V_Flag(control) || return clamp(u + PSY.get_V_ref1(control), V_lim...)
    n = _count_plant_states(control) + 1
    V_ref, dξ_Q_dt = _limited_pi(
        u - Q,
        states[n],
        PSY.get_K_qp(control),
        PSY.get_K_qi(control),
        V_lim...,
    )
    bounds = _reference_rate_bounds(inner, logic, inner_states, V_ref, Ip)
    ode[n] = logic.is_dip ? zero(dξ_Q_dt) : _clamp(dξ_Q_dt, bounds...)
    return V_ref
end

# Reference of the reactive power or of the voltage, before its limits
function _reactive_reference!(ode, states, control, inner, dynamic_device, inner_vars, S)
    if PSY.get_PF_Flag(control)
        P, P_filt = real(S), states[end]
        ode[end] = low_pass_mass_matrix(P, P_filt, 1.0, PSY.get_T_p(control))[2]
        return PSY.get_QP_ratio(control) * P_filt
    elseif _uses_plant(control)
        return _mdl_ode_plant_reactive_control!(
            ode,
            states,
            imag(S),
            Val(PSY.get_Ref_Flag(control)),
            control,
            dynamic_device,
            inner_vars,
        )
    end
    _has_voltage_reference(control, inner) &&
        return oftype(real(S), get_V_ref(dynamic_device))
    return oftype(real(S), get_Q_ref(dynamic_device))
end

function _active_reference!(ode, states, control, P_ref)
    dP_lim = PSY.get_dP_lim(control)
    _has_ramp_limit(dP_lim) || return P_ref
    ode[end] = _rate_limit(P_ref, states[end], dP_lim...)
    return states[end]
end

# Reference of the electrical control
function _plant_active_reference!(ode, states, control, dynamic_device, P, ω_plant)
    _uses_plant(control) || return oftype(P, get_P_ref(dynamic_device))
    return _mdl_ode_plant_active_control!(
        ode,
        states,
        P,
        ω_plant,
        control,
        dynamic_device,
    )
end

# Power order divided by the voltage
function _active_current!(ode, states, control, P_ref, Vt_filt, logic)
    n = _count_plant_states(control) + 1
    P_ord, T_pord = states[n], PSY.get_T_pord(control)
    P_ord_sat, dP_ord_dt = low_pass_nonwindup_mass_matrix(
        _active_reference!(ode, states, control, P_ref),
        P_ord,
        1.0,
        T_pord,
        PSY.get_P_lim_inner(control)...,
    )
    ode[n] = logic.is_dip ? _frozen_rate(T_pord, logic.P_ord, P_ord) : dP_ord_dt
    return P_ord_sat / max(Vt_filt, VOLTAGE_DIVISION_LOWER_BOUND)
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:RECDInverter},
    h,
    t,
)
    outer = get_outer_control(dynamic_device)
    active = get_active_power_control(outer)
    reactive = get_reactive_power_control(outer)
    inner = PSY.get_inner_control(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, RECDOuterControl)
    states, ode = view(device_states, local_ix), view(output_ode, local_ix)
    n = PSY.get_n_states(active)
    active_ix, reactive_ix = 1:n, (n + 1):length(local_ix)
    inner_states =
        view(device_states, get_local_state_ix(dynamic_device, PSY.RECurrentControlD))
    Vt_filt = inner_states[1]
    logic = _voltage_logic(dynamic_device)
    V, I = _terminal_phasors(inner_vars)
    S = V * conj(I)

    active_ode, active_states = view(ode, active_ix), view(states, active_ix)
    ω_plant = _get_plant_frequency(dynamic_device, device_states, inner_vars, ω_sys)
    P_ref = _plant_active_reference!(
        active_ode,
        active_states,
        active,
        dynamic_device,
        real(S),
        ω_plant,
    )
    Ip = _active_current!(active_ode, active_states, active, P_ref, Vt_filt, logic)
    inner_vars[Id_oc_var] = Ip

    reactive_ode, reactive_states = view(ode, reactive_ix), view(states, reactive_ix)
    u = clamp(
        _reactive_reference!(
            reactive_ode,
            reactive_states,
            reactive,
            inner,
            dynamic_device,
            inner_vars,
            S,
        ),
        PSY.get_Q_lim_inner(reactive)...,
    )
    if PSY.get_Q_Flag(inner)
        inner_vars[V_oc_var] = _voltage_reference!(
            reactive_ode,
            reactive_states,
            reactive,
            inner,
            inner_states,
            u,
            imag(S),
            Ip,
            logic,
        )
    else
        inner_vars[Iq_oc_var] = u / max(Vt_filt, VOLTAGE_DIVISION_LOWER_BOUND)
    end
    return
end

function _set_masses!(mass_matrix, global_index, masses...)
    for (state, T) in masses
        haskey(global_index, state) || continue
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

mass_matrix_outer_entries!(
    mass_matrix,
    outer::RECDOuterControl,
    global_index::Base.ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :P_ord => PSY.get_T_pord(get_active_power_control(outer)),
    :P_filt => PSY.get_T_p(get_reactive_power_control(outer)),
)
