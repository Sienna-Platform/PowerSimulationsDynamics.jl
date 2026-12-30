function mass_matrix_inner_entries!(
    mass_matrix,
    inner_control::IC,
    global_index::Base.ImmutableDict{Symbol, Int64},
) where {IC <: PSY.InnerControl}
    @debug "Using default mass matrix entries $IC"
    return
end

function mass_matrix_inner_entries!(
    mass_matrix,
    inner_control::PSY.RECurrentControlB,
    global_index::ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vt_filt], global_index[:Vt_filt]] =
        PSY.get_T_rv(inner_control)
    if PSY.get_Q_Flag(inner_control) == 0
        mass_matrix[global_index[:I_icv], global_index[:I_icv]] =
            PSY.get_T_iq(inner_control)
    end
    return
end

#####################################################
### Auxiliary ODE calculations via Flags dispatch ###
#####################################################

### Inner Controllers ###

#Q_Flag = 0
# As in PSS/E, a V_ref0 of zero in the data means the voltage at the start of the simulation.
_start_voltage(dynamic_device::DynamicWrapper, inner_control::PSY.InnerControl) =
    get(get_ext(dynamic_device), "V_ref0", PSY.get_V_ref0(inner_control))::Float64

# Reactive current that the error of the terminal voltage adds
function _get_reactive_injection(inner_control::PSY.InnerControl, V_ref0, Vt_filt)
    V_err = deadband_function(V_ref0 - Vt_filt, PSY.get_dbd_pnts(inner_control)...)
    return clamp(PSY.get_K_qv(inner_control) * V_err, PSY.get_Iqinj_lim(inner_control)...)
end

function _set_start_voltage!(
    dynamic_device::DynamicWrapper,
    inner_control::PSY.InnerControl,
    V_t::Float64,
)
    iszero(PSY.get_V_ref0(inner_control)) && (get_ext(dynamic_device)["V_ref0"] = V_t)
    return
end

"""
Set the values of `device` that the data leaves to the start, from the initial conditions `x0`.
"""
_set_start_values!(::DynamicWrapper, inputs, x0) = nothing
_set_start_values!(device::DynamicWrapper{<:PSY.DynamicInverter}, inputs, x0) =
    _set_start_values!(device, PSY.get_inner_control(device), inputs, x0)
_set_start_values!(device::DynamicWrapper{<:PSY.DynamicGenerator}, inputs, x0) =
    _set_start_values!(device, PSY.get_excitation_system_dynamics(device), inputs, x0)
_set_start_values!(::DynamicWrapper, ::PSY.DynamicComponent, inputs, x0) = nothing
function _set_start_values!(
    device::DynamicWrapper,
    control::PSY.RECurrentControlB,
    inputs,
    x0,
)
    _set_start_voltage!(device, control, x0[get_global_index(device)[:Vt_filt]])
    # The references of the data are those of the start that gave the states.
    _set_QP_ratio!(device, get_Q_ref(device) / get_P_ref(device))
    return
end
function _set_start_values!(
    device::DynamicWrapper{PSY.AggregateDistributedGenerationA},
    inputs,
    x0,
)
    V_data = PSY.get_V_ref(get_device(device))
    V_start = get_V_ref(device)
    iszero(V_data) ||
        V_data == V_start ||
        @warn "Device $(PSY.get_name(device)): `V_ref` = $V_data of the data is outside the dead band at the start, so the simulation uses `V_ref` = $(round(V_start; sigdigits = 6))."
    return
end

function _mdl_ode_RE_inner_controller_B!(
    inner_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::Val{false},
    inner_control::PSY.RECurrentControlB,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.RECurrentControlB, DC, P, F, L},
    },
    inner_vars::AbstractVector,
    h,
    t,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Obtain inner variables for component
    V_t = sqrt(inner_vars[Vr_filter_var]^2 + inner_vars[Vi_filter_var]^2)
    Ip_oc = inner_vars[Id_oc_var]
    Iq_oc = inner_vars[Iq_oc_var]

    #Get Current Controller parameters
    PQ_Flag = PSY.get_PQ_Flag(inner_control)
    V_ref0 = _start_voltage(dynamic_device, inner_control)
    T_rv = PSY.get_T_rv(inner_control)
    T_iq = PSY.get_T_iq(inner_control)

    #Read local states
    Vt_filt = inner_controller_states[1]
    I_icv = inner_controller_states[2]

    #Compute additional states
    Iq_inj = _get_reactive_injection(inner_control, V_ref0, Vt_filt)
    Iq_cmd = I_icv + Iq_inj
    Ip_min, Ip_max, Iq_min, Iq_max =
        current_limit_logic(inner_control, Val(PQ_Flag), Vt_filt, Ip_oc, Iq_cmd)
    Iq_cmd = _clamp(Iq_cmd, Iq_min, Iq_max)
    Ip_cmd = _clamp(Ip_oc, Ip_min, Ip_max)

    #ODE update
    inner_controller_ode[1] = low_pass_mass_matrix(V_t, Vt_filt, 1.0, T_rv)[2]
    inner_controller_ode[2] = low_pass_mass_matrix(Iq_oc, I_icv, 1.0, T_iq)[2]

    #Update Inner Vars
    inner_vars[Id_ic_var] = Ip_cmd
    inner_vars[Iq_ic_var] = Iq_cmd
    return
end

#Q_Flag = 1
function _mdl_ode_RE_inner_controller_B!(
    inner_controller_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_controller_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::Val{true},
    inner_control::PSY.RECurrentControlB,
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.RECurrentControlB, DC, P, F, L},
    },
    inner_vars::AbstractVector,
    h,
    t,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Obtain inner variables for component
    V_t = sqrt(inner_vars[Vr_filter_var]^2 + inner_vars[Vi_filter_var]^2)
    Ip_oc = inner_vars[Id_oc_var]
    V_oc = inner_vars[V_oc_var]

    #Get Current Controller parameters
    PQ_Flag = PSY.get_PQ_Flag(inner_control)
    K_vp = PSY.get_K_vp(inner_control)
    K_vi = PSY.get_K_vi(inner_control)
    V_ref0 = _start_voltage(dynamic_device, inner_control)
    T_rv = PSY.get_T_rv(inner_control)

    #Read local states
    Vt_filt = inner_controller_states[1]
    ξ_icv = inner_controller_states[2]

    #Compute additional states
    Iq_inj = _get_reactive_injection(inner_control, V_ref0, Vt_filt)

    #Compute block derivatives
    _, dVtfilt_dt = low_pass_mass_matrix(V_t, Vt_filt, 1.0, T_rv)
    # The limits of the reactive current do not depend on the reactive current. They limit the PI
    # control, and then the sum with the injection.
    _, _, Iq_min, Iq_max =
        current_limit_logic(inner_control, Val(PQ_Flag), Vt_filt, Ip_oc, Iq_inj)
    I_icv, dξicv_dt = pi_block_nonwindup(V_oc, ξ_icv, K_vp, K_vi, Iq_min, Iq_max)
    Iq_cmd = _clamp(I_icv + Iq_inj, Iq_min, Iq_max)
    Ip_min, Ip_max, _, _ =
        current_limit_logic(inner_control, Val(PQ_Flag), Vt_filt, Ip_oc, Iq_cmd)
    Ip_cmd = _clamp(Ip_oc, Ip_min, Ip_max)

    #ODE update
    inner_controller_ode[1] = dVtfilt_dt
    inner_controller_ode[2] = dξicv_dt

    #Update Inner Vars
    inner_vars[Id_ic_var] = Ip_cmd
    inner_vars[Iq_ic_var] = Iq_cmd
    return
end

############################################
### ODE calculations via device dispatch ###
############################################

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            AP,
            RP,
            PSY.VoltageModeControl,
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

    #Obtain inner variables for component
    ω_oc = inner_vars[ω_oc_var]
    θ_oc = inner_vars[θ_oc_var]
    v_refr = inner_vars[V_oc_var]
    Vdc = inner_vars[Vdc_var]

    #Get Voltage Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    kpv = PSY.get_kpv(inner_control)
    kiv = PSY.get_kiv(inner_control)
    kffi = PSY.get_kffi(inner_control)
    cf = PSY.get_cf(filter)
    rv = PSY.get_rv(inner_control)
    lv = PSY.get_lv(inner_control)

    #Get Current Controller parameters
    kpc = PSY.get_kpc(inner_control)
    kic = PSY.get_kic(inner_control)
    kffv = PSY.get_kffv(inner_control)
    lf = PSY.get_lf(filter)
    ωad = 2 * π * PSY.get_active_damping_filter_frequency(inner_control)
    kad = PSY.get_kad(inner_control)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.VoltageModeControl)

    #Define internal states for frequency estimator
    internal_states = @view device_states[local_ix]
    ξ_d = internal_states[1]
    ξ_q = internal_states[2]
    γ_d = internal_states[3]
    γ_q = internal_states[4]
    ϕ_d = internal_states[5]
    ϕ_q = internal_states[6]

    #Transformations to dq frame
    I_dq_filter = ri_dq(θ_oc + pi / 2) * [Ir_filter; Ii_filter]
    I_dq_cnv = ri_dq(θ_oc + pi / 2) * [Ir_cnv; Ii_cnv]
    V_dq_filter = ri_dq(θ_oc + pi / 2) * [Vr_filter; Vi_filter]

    ### Compute 6 states ODEs (D'Arco EPSR122 Model) ###
    ## SRF Voltage Control w/ Virtual Impedance ##
    #Virtual Impedance
    Vd_filter_ref = (v_refr - rv * I_dq_filter[d] + ω_oc * lv * I_dq_filter[q])
    Vq_filter_ref = (-rv * I_dq_filter[q] - ω_oc * lv * I_dq_filter[d])

    #Voltage Control PI Blocks
    Id_pi, dξd_dt = pi_block(Vd_filter_ref - V_dq_filter[d], ξ_d, kpv, kiv)
    Iq_pi, dξq_dt = pi_block(Vq_filter_ref - V_dq_filter[q], ξ_q, kpv, kiv)

    #Compensate output Control Signal - Links to SRF Current Controller
    Id_cnv_ref = Id_pi - cf * ω_oc * V_dq_filter[q] + kffi * I_dq_filter[d]
    Iq_cnv_ref = Iq_pi + cf * ω_oc * V_dq_filter[d] + kffi * I_dq_filter[q]

    #Get limiter and apply output current limiting
    limiter = PSY.get_current_limitation(dynamic_device)
    Id_cnv_ref2, Iq_cnv_ref2 = limit_output_current(limiter, Id_cnv_ref, Iq_cnv_ref)

    #PI Integrator (internal state)
    integrator_share = 1 - _limited_share(limiter, Id_cnv_ref, Iq_cnv_ref)
    output_ode[local_ix[1]] = integrator_share * dξd_dt
    output_ode[local_ix[2]] = integrator_share * dξq_dt

    ## SRF Current Control ##
    #Current Control PI Blocks
    Vd_pi, dγd_dt = pi_block(Id_cnv_ref2 - I_dq_cnv[d], γ_d, kpc, kic)
    Vq_pi, dγq_dt = pi_block(Iq_cnv_ref2 - I_dq_cnv[q], γ_q, kpc, kic)
    #PI Integrator (internal state)
    output_ode[local_ix[3]] = dγd_dt
    output_ode[local_ix[4]] = dγq_dt

    #Compensate References for Converter Output Voltage
    Vd_cnv_ref =
        Vd_pi - ω_oc * lf * I_dq_cnv[q] + kffv * V_dq_filter[d] -
        kad * (V_dq_filter[d] - ϕ_d)
    Vq_cnv_ref =
        Vq_pi + ω_oc * lf * I_dq_cnv[d] + kffv * V_dq_filter[q] -
        kad * (V_dq_filter[q] - ϕ_q)

    #Active Damping LPF (internal state)
    output_ode[local_ix[5]] = low_pass(V_dq_filter[d], ϕ_d, 1.0, 1.0 / ωad)[2]
    output_ode[local_ix[6]] = low_pass(V_dq_filter[q], ϕ_q, 1.0, 1.0 / ωad)[2]

    #Update inner_vars
    #Modulation Commands to Converter
    inner_vars[md_var] = Vd_cnv_ref / Vdc
    inner_vars[mq_var] = Vq_cnv_ref / Vdc
    return
end

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            C,
            AP,
            RP,
            PSY.VoltageModeControl,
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
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{PSY.HybridOutputCurrentLimiter, PSY.SaturationOutputCurrentLimiter},
}

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.VoltageModeControl)
    Ir_filter = device_states[external_ix[1]]
    Ii_filter = device_states[external_ix[2]]
    Ir_cnv = device_states[external_ix[3]]
    Ii_cnv = device_states[external_ix[4]]
    Vr_filter = device_states[external_ix[5]]
    Vi_filter = device_states[external_ix[6]]

    #Obtain inner variables for component
    ω_oc = inner_vars[ω_oc_var]
    θ_oc = inner_vars[θ_oc_var]
    v_refr = inner_vars[V_oc_var]
    Vdc = inner_vars[Vdc_var]

    #Get Voltage Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    kpv = PSY.get_kpv(inner_control)
    kiv = PSY.get_kiv(inner_control)
    kffi = PSY.get_kffi(inner_control)
    cf = PSY.get_cf(filter)
    rv = PSY.get_rv(inner_control)
    lv = PSY.get_lv(inner_control)

    #Get Current Controller parameters
    kpc = PSY.get_kpc(inner_control)
    kic = PSY.get_kic(inner_control)
    kffv = PSY.get_kffv(inner_control)
    lf = PSY.get_lf(filter)
    ωad = 2 * π * PSY.get_active_damping_filter_frequency(inner_control)
    kad = PSY.get_kad(inner_control)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.VoltageModeControl)

    #Define internal states for frequency estimator
    internal_states = @view device_states[local_ix]
    ξ_d = internal_states[1]
    ξ_q = internal_states[2]
    γ_d = internal_states[3]
    γ_q = internal_states[4]
    ϕ_d = internal_states[5]
    ϕ_q = internal_states[6]

    #Transformations to dq frame
    I_dq_filter = ri_dq(θ_oc + pi / 2) * [Ir_filter; Ii_filter]
    I_dq_cnv = ri_dq(θ_oc + pi / 2) * [Ir_cnv; Ii_cnv]
    V_dq_filter = ri_dq(θ_oc + pi / 2) * [Vr_filter; Vi_filter]

    ### Compute 6 states ODEs (D'Arco EPSR122 Model) ###
    ## SRF Voltage Control w/ Virtual Impedance ##
    #Virtual Impedance
    Vd_filter_ref = (v_refr - rv * I_dq_filter[d] + ω_oc * lv * I_dq_filter[q])
    Vq_filter_ref = (-rv * I_dq_filter[q] - ω_oc * lv * I_dq_filter[d])

    #Voltage Control PI Blocks
    Prop_d = kpv * (Vd_filter_ref - V_dq_filter[d])
    Prop_q = kpv * (Vq_filter_ref - V_dq_filter[q])
    Integral_d = ξ_d
    Integral_q = ξ_q

    #Compensate output Control Signal - Links to SRF Current Controller
    Id_cnv_ref =
        Prop_d + (kiv * Integral_d) - cf * ω_oc * V_dq_filter[q] + kffi * I_dq_filter[d]
    Iq_cnv_ref =
        Prop_q + (kiv * Integral_q) + cf * ω_oc * V_dq_filter[d] + kffi * I_dq_filter[q]

    #Get limiter and apply output current limiting
    limiter = PSY.get_current_limitation(dynamic_device)
    Id_cnv_ref2, Iq_cnv_ref2, Del_Vv_d, Del_Vv_q =
        limit_output_current(limiter, Id_cnv_ref, Iq_cnv_ref, ω_oc)

    # Limiter anti- windup 
    dξd_dt = (Vd_filter_ref - V_dq_filter[d]) - Del_Vv_d
    dξq_dt = (Vq_filter_ref - V_dq_filter[q]) - Del_Vv_q

    #PI Integrator (internal state) 
    output_ode[local_ix[1]] = dξd_dt
    output_ode[local_ix[2]] = dξq_dt

    ## SRF Current Control ##
    #Current Control PI Blocks
    Vd_pi, dγd_dt = pi_block(Id_cnv_ref2 - I_dq_cnv[d], γ_d, kpc, kic)
    Vq_pi, dγq_dt = pi_block(Iq_cnv_ref2 - I_dq_cnv[q], γ_q, kpc, kic)
    #PI Integrator (internal state)
    output_ode[local_ix[3]] = dγd_dt
    output_ode[local_ix[4]] = dγq_dt

    #Compensate References for Converter Output Voltage
    Vd_cnv_ref =
        Vd_pi - ω_oc * lf * I_dq_cnv[q] + kffv * V_dq_filter[d] -
        kad * (V_dq_filter[d] - ϕ_d)
    Vq_cnv_ref =
        Vq_pi + ω_oc * lf * I_dq_cnv[d] + kffv * V_dq_filter[q] -
        kad * (V_dq_filter[q] - ϕ_q)

    #Active Damping LPF (internal state)
    output_ode[local_ix[5]] = low_pass(V_dq_filter[d], ϕ_d, 1.0, 1.0 / ωad)[2]
    output_ode[local_ix[6]] = low_pass(V_dq_filter[q], ϕ_q, 1.0, 1.0 / ωad)[2]

    #Update inner_vars
    #Modulation Commands to Converter
    inner_vars[md_var] = Vd_cnv_ref / Vdc
    inner_vars[mq_var] = Vq_cnv_ref / Vdc
    return
end

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.CurrentModeControl, DC, P, F, L},
    },
    h,
    t,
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
    # Ir_filter = device_states[external_ix[1]]
    # Ii_filter = device_states[external_ix[2]]
    Ir_cnv = device_states[external_ix[3]]
    Ii_cnv = device_states[external_ix[4]]
    Vr_filter = device_states[external_ix[5]]
    Vi_filter = device_states[external_ix[6]]

    #Obtain inner variables for component
    ω_oc = inner_vars[ω_oc_var]
    θ_oc = inner_vars[θ_oc_var]
    Vdc = inner_vars[Vdc_var]

    #Get Current Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    filter = PSY.get_filter(dynamic_device)
    kpc = PSY.get_kpc(inner_control)
    kic = PSY.get_kic(inner_control)
    kffv = PSY.get_kffv(inner_control)
    lf = PSY.get_lf(filter)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.CurrentModeControl)

    #Define internal states for frequency estimator
    internal_states = @view device_states[local_ix]
    γ_d = internal_states[1]
    γ_q = internal_states[2]

    #Transformations to dq frame
    I_dq_cnv = ri_dq(θ_oc + pi / 2) * [Ir_cnv; Ii_cnv]
    V_dq_filter = ri_dq(θ_oc + pi / 2) * [Vr_filter; Vi_filter]

    #Input Control Signal - Links to SRF Current Controller
    Id_cnv_ref = inner_vars[Id_oc_var]
    Iq_cnv_ref = inner_vars[Iq_oc_var]

    #Current Control PI Blocks
    Vd_pi, dγd_dt = pi_block(Id_cnv_ref - I_dq_cnv[d], γ_d, kpc, kic)
    Vq_pi, dγq_dt = pi_block(Iq_cnv_ref - I_dq_cnv[q], γ_q, kpc, kic)
    #PI Integrator (internal state)
    output_ode[local_ix[1]] = dγd_dt
    output_ode[local_ix[2]] = dγq_dt

    #Compensate references for Converter Output Voltage
    Vd_cnv_ref = Vd_pi - ω_oc * lf * I_dq_cnv[q] + kffv * V_dq_filter[d]
    Vq_cnv_ref = Vq_pi + ω_oc * lf * I_dq_cnv[d] + kffv * V_dq_filter[q]

    #Update inner_vars
    #Modulation Commands to Converter
    inner_vars[md_var] = Vd_cnv_ref / Vdc
    inner_vars[mq_var] = Vq_cnv_ref / Vdc
    return
end

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{C, AP, RP, PSY.RECurrentControlB, DC, P, F, L},
    },
    h,
    t,
) where {
    C <: PSY.Converter,
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Get Current Controller parameters
    inner_control = PSY.get_inner_control(dynamic_device)
    Q_Flag = PSY.get_Q_Flag(inner_control)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.RECurrentControlB)
    #Define internal states for Inner Control
    internal_states = @view device_states[local_ix]
    internal_ode = @view output_ode[local_ix]

    #Dispatch inner controller ODE calculation
    _mdl_ode_RE_inner_controller_B!(
        internal_ode,
        internal_states,
        Val(Q_Flag),
        inner_control,
        dynamic_device,
        inner_vars,
        h,
        t,
    )
    _is_dip(dynamic_device, inner_control) &&
        _freeze!(internal_ode, internal_states, inner_control, dynamic_device)
    return
end

"""
Side of the voltage dip logic of REEC_B, and the reactive current that a dip holds.
"""
Base.@kwdef struct VoltageDip
    is_dip::Bool = false
    I_icv::Float64 = 0.0
end

# Only a run holds the side. Without it, the logic does not act.
_get_sides(wrapper::DynamicWrapper, ::PSY.RECurrentControlB) =
    get(get_ext(wrapper), "voltage_dip", nothing)::Union{Nothing, VoltageDip}

_hold_sides!(wrapper::DynamicWrapper, ::PSY.RECurrentControlB, sides) =
    get_ext(wrapper)["voltage_dip"] = sides

_release_sides!(wrapper::DynamicWrapper, control::PSY.RECurrentControlB) =
    _hold_sides!(wrapper, control, nothing)

_get_idle_sides(::DynamicWrapper, ::PSY.RECurrentControlB) = VoltageDip()

_get_dip(wrapper::DynamicWrapper, control::PSY.RECurrentControlB) =
    something(_get_sides(wrapper, control), VoltageDip())

_is_dip(wrapper::DynamicWrapper, control::PSY.RECurrentControlB) =
    _get_dip(wrapper, control).is_dip

_has_sides(control::PSY.RECurrentControlB) = _is_enabled(PSY.get_Vdip_lim(control))

# REEC_B compares the voltage before its filter, and REEC_D the one after it.
function _measure(wrapper::DynamicWrapper, control::PSY.RECurrentControlB, inputs, x)
    inner_vars = _evaluate_device(wrapper, inputs, x).inner_vars
    V = hypot(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var])
    I_icv = PSY.get_Q_Flag(control) ? 0.0 : x[get_global_index(wrapper)[:I_icv]]
    return (; V, I_icv)
end

function _find_sides(control::PSY.RECurrentControlB, (; V, I_icv), sides)
    V_min, V_max = PSY.get_Vdip_lim(control)
    V_min <= V <= V_max && return VoltageDip()
    was_dip = !isnothing(sides) && sides.is_dip
    return was_dip ? sides : VoltageDip(true, I_icv)
end

_get_margins(control::PSY.RECurrentControlB, (; V), _) =
    (V - PSY.get_Vdip_lim(control).min, V - PSY.get_Vdip_lim(control).max)

# A voltage at a limit is no dip.
_get_flags(::PSY.RECurrentControlB, _) = (true, false)

function _freeze!(ode, states, control::PSY.RECurrentControlB, dynamic_device)
    ode[2] = if PSY.get_Q_Flag(control)
        zero(states[2])
    else
        I_icv = _get_dip(dynamic_device, control).I_icv
        _frozen_rate(PSY.get_T_iq(control), I_icv, states[2])
    end
    return
end

"""
Sides of the voltage dip logic and of the block, with the ends of the timers and the held values.
A time is `Inf` if its timer does not run.
"""
Base.@kwdef struct VoltageLogic
    is_dip::Bool = false
    is_blocked::Bool = false
    holds_Iq::Bool = false
    holds_Ip::Bool = false
    block_end::Float64 = Inf
    Iq_end::Float64 = Inf
    Ip_end::Float64 = Inf
    # Held commands, and the states that a dip holds
    Iq_bl::Float64 = 0.0
    Ip_cmd::Float64 = 0.0
    Ip_max::Float64 = 0.0
    I_icv::Float64 = 0.0
    P_ord::Float64 = 0.0
end

_change(logic::VoltageLogic; changes...) = VoltageLogic(;
    (field => getfield(logic, field) for field in fieldnames(VoltageLogic))...,
    changes...,
)

# Only a run holds the logic. Without it, no part of it acts.
_get_sides(wrapper::DynamicWrapper, ::PSY.RECurrentControlD) =
    get(get_ext(wrapper), "voltage_logic", nothing)::Union{Nothing, VoltageLogic}

_hold_sides!(wrapper::DynamicWrapper, ::PSY.RECurrentControlD, logic) =
    get_ext(wrapper)["voltage_logic"] = logic

_release_sides!(wrapper::DynamicWrapper, control::PSY.RECurrentControlD) =
    _hold_sides!(wrapper, control, nothing)

_get_idle_sides(::DynamicWrapper, ::PSY.RECurrentControlD) = VoltageLogic()

_voltage_logic(wrapper::DynamicWrapper) =
    something(_get_sides(wrapper, PSY.get_inner_control(wrapper)), VoltageLogic())

_is_blocked(::PSY.RECurrentControlD, wrapper::DynamicWrapper) =
    _voltage_logic(wrapper).is_blocked

# The limits -1 and 2 disable a part.
_is_enabled(limits) = limits.min > 0.0 || limits.max < 2.0

_has_sides(control::PSY.RECurrentControlD) =
    _is_enabled(PSY.get_Vdip_lim(control)) || _is_enabled(PSY.get_V_blk_lim(control))

function _find_voltage_sides(control::PSY.RECurrentControlD, V)
    dip, block = PSY.get_Vdip_lim(control), PSY.get_V_blk_lim(control)
    return (
        is_dip = _is_enabled(dip) && (V < dip.min || V > dip.max),
        is_out = _is_enabled(block) && (V <= block.min || V >= block.max),
    )
end

function _get_margins(control::PSY.RECurrentControlD, (; V), _)
    dip, block = PSY.get_Vdip_lim(control), PSY.get_V_blk_lim(control)
    return (V - dip.min, V - dip.max, V - block.min, V - block.max)
end

# A voltage at a limit of the dip is no dip, and at a limit of the block it is outside.
_get_flags(::PSY.RECurrentControlD, ::VoltageLogic) = (true, false, false, true)

_get_end_times(::PSY.RECurrentControlD, logic::VoltageLogic) =
    (logic.block_end, logic.Iq_end, logic.Ip_end)
_get_delays(::PSY.RECurrentControlD) = (:T_blk, :T_hld, :T_hld2)

# Only a change of the logic needs the commands.
_measure(wrapper::DynamicWrapper, ::PSY.RECurrentControlD, inputs, x) = (
    V = x[get_global_index(wrapper)[:Vt_filt]],
    get_commands = () -> _get_commands(wrapper, inputs, x),
)

_has_ended(time, t) = t >= time || _is_due(time, t)

_find_sides(control::PSY.RECurrentControlD, measured, ::Nothing, t) =
    _find_sides(control, measured, VoltageLogic(), t)

function _find_sides(
    control::PSY.RECurrentControlD,
    (; V, get_commands),
    logic::VoltageLogic,
    t,
)
    is_dip, is_out = _find_voltage_sides(control, V)
    if is_dip && !logic.is_dip
        (; I_icv, P_ord) = get_commands()
        # The hold of `Iq_frz` goes on.
        Iq_end = PSY.get_T_hld(control) < 0.0 ? logic.Iq_end : t
        logic = _change(logic; is_dip, Iq_end, Ip_end = t, I_icv, P_ord)
    elseif !is_dip && logic.is_dip
        (; Iq_bl, Ip_cmd, Ip_max) = get_commands()
        T_hld, T_hld2 = PSY.get_T_hld(control), PSY.get_T_hld2(control)
        logic = _change(
            logic;
            is_dip,
            holds_Iq = !iszero(T_hld),
            holds_Ip = !iszero(T_hld2),
            Iq_end = t + abs(T_hld),
            Ip_end = t + T_hld2,
            Iq_bl = T_hld > 0.0 ? Iq_bl : PSY.get_Iq_frz(control),
            Ip_cmd,
            Ip_max,
        )
    end
    if is_out
        logic = _change(logic; is_blocked = true, block_end = Inf)
    elseif logic.is_blocked && logic.block_end == Inf
        logic = _change(logic; block_end = t + PSY.get_T_blk(control))
    end
    _has_ended(logic.block_end, t) &&
        (logic = _change(logic; is_blocked = false, block_end = Inf))
    _has_ended(logic.Iq_end, t) && (logic = _change(logic; holds_Iq = false, Iq_end = Inf))
    _has_ended(logic.Ip_end, t) && (logic = _change(logic; holds_Ip = false, Ip_end = Inf))
    return logic
end

function _get_commands(wrapper::DynamicWrapper, inputs, x)
    inner_vars = _evaluate_device(wrapper, inputs, x).inner_vars
    local_ix = get_local_state_ix(wrapper, PSY.RECurrentControlD)
    states = x[get_ix_range(wrapper)[local_ix]]
    commands = _electrical_control!(zero(states), states, inner_vars, wrapper)
    P_ord = x[get_global_index(wrapper)[:P_ord]]
    return (; commands..., I_icv = states[2], P_ord)
end

# Value of a table of current limits at the voltage `V`
function _table_limit(table::Vector{IS.XY_COORDS}, V)
    isempty(table) && return oftype(V, Inf)
    V <= first(table).x && return oftype(V, first(table).y)
    for k in 2:length(table)
        a, b = table[k - 1], table[k]
        V <= b.x && return a.y + (b.y - a.y) * (V - a.x) / (b.x - a.x)
    end
    return oftype(V, last(table).y)
end

# Commands of the two currents and their limits. The axis with priority is first, so there is no
# loop. `Iq` gives the reactive current before its limits, and gets these limits.
function _limit_commands(
    control::PSY.RECurrentControlD,
    logic::VoltageLogic,
    Vt_filt,
    Ip,
    Iq::F,
) where {F}
    I_max, Ke = PSY.get_I_max(control), PSY.get_Ke(control)
    Iq_max = _clamp(_table_limit(PSY.get_VDL_q(control), Vt_filt), -Inf, I_max)
    Ip_max = _clamp(_table_limit(PSY.get_VDL_p(control), Vt_filt), -Inf, I_max)
    if logic.holds_Ip
        Ip, Ip_max = oftype(Ip, logic.Ip_cmd), oftype(Ip_max, logic.Ip_max)
    end
    if logic.is_blocked
        Iq_max, Ip_max = zero(Iq_max), zero(Ip_max)
    end
    if PSY.get_PQ_Flag(control)
        Ip_cmd = _clamp(Ip, -Ke * Ip_max, Ip_max)
        Iq_max = _clamp(Iq_max, -Inf, _remaining_current(I_max, Ip_cmd))
        Iq_bl = Iq(-abs(Iq_max), Iq_max)
        Iq_cmd = _clamp(Iq_bl, -abs(Iq_max), Iq_max)
    else
        Iq_bl = Iq(-abs(Iq_max), Iq_max)
        Iq_cmd = _clamp(Iq_bl, -abs(Iq_max), Iq_max)
        logic.holds_Ip ||
            (Ip_max = _clamp(Ip_max, -Inf, _remaining_current(I_max, Iq_cmd)))
        Ip_cmd = _clamp(Ip, -Ke * Ip_max, Ip_max)
    end
    return (;
        Ip_cmd,
        Iq_cmd,
        Iq_bl,
        Ip_max,
        Ip_lim = (-Ke * Ip_max, Ip_max),
        Iq_lim = (-abs(Iq_max), Iq_max),
    )
end

# Voltage that the control holds, from the phasors at the terminal
function _local_voltage(control::PSY.RECurrentControlD, V, I)
    PSY.get_VC_Flag(control) &&
        return _magnitude(V - complex(PSY.get_R_c(control), PSY.get_X_c(control)) * I)
    return _magnitude(V) + PSY.get_K_c(control) * imag(V * conj(I))
end

# Bounds of the rate of the reactive power integrator. While the voltage integrator `x` is held at
# a limit, the other one does not push it further.
function _link_bounds(error, x, ki, x_min, x_max)
    iszero(ki) && return (oftype(x, -Inf), oftype(x, Inf))
    T = INTEGRATOR_APPROACH_TIME
    low = ((x_min - x) / (T * ki) - error) / T
    high = ((x_max - x) / (T * ki) - error) / T
    return _clamp(low, -Inf, 0.0), _clamp(high, 0.0, Inf)
end

# Bounds that the voltage integrator gives to the rate of the integrator that makes `V_ref`. They
# need only states and the active current, so the outer control uses them in the same evaluation.
function _reference_rate_bounds(control::PSY.RECurrentControlD, logic, states, V_ref, Ip)
    Vt_filt, V_cmp, ξ_icv = states
    (; Iq_lim) = _limit_commands(control, logic, Vt_filt, Ip, (I_min, I_max) -> I_max)
    return _link_bounds(V_ref - V_cmp, ξ_icv, PSY.get_K_vi(control), Iq_lim...)
end

# In a voltage dip. A state without a time constant is an equation, so it needs its held value.
_frozen_rate(T, held, x) = iszero(T) ? held - x : zero(x)

# Reactive current before the injection
function _reactive_current!(ode, states, control, inner_vars, V_local, limits)
    if !PSY.get_Q_Flag(control)
        I_icv = states[2]
        Iq_oc = inner_vars[Iq_oc_var]
        ode[2] = low_pass_mass_matrix(Iq_oc, I_icv, 1.0, PSY.get_T_iq(control))[2]
        return I_icv
    end
    V_cmp, ξ_icv = states[2], states[3]
    ode[2] = low_pass_mass_matrix(V_local, V_cmp, 1.0, PSY.get_T_r1(control))[2]
    I_icv, ode[3] = _limited_pi(
        inner_vars[V_oc_var] - V_cmp,
        ξ_icv,
        PSY.get_K_vp(control),
        PSY.get_K_vi(control),
        limits...,
    )
    return I_icv
end

mass_matrix_inner_entries!(
    mass_matrix,
    control::PSY.RECurrentControlD,
    global_index::Base.ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :Vt_filt => PSY.get_T_rv(control),
    :V_cmp => PSY.get_T_r1(control),
    :I_icv => PSY.get_T_iq(control),
)

function _freeze!(ode, states, control::PSY.RECurrentControlD, logic::VoltageLogic)
    if PSY.get_Q_Flag(control)
        ode[3] = zero(states[3])
    else
        ode[2] = _frozen_rate(PSY.get_T_iq(control), logic.I_icv, states[2])
    end
    return
end

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:RECDInverter},
    h,
    t,
)
    control = PSY.get_inner_control(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.RECurrentControlD)
    commands = _electrical_control!(
        view(output_ode, local_ix),
        view(device_states, local_ix),
        inner_vars,
        dynamic_device,
    )
    inner_vars[Id_ic_var] = commands.Ip_cmd
    inner_vars[Iq_ic_var] = commands.Iq_cmd
    return
end

# Rates of the states, and the commands with their limits
function _electrical_control!(ode, states, inner_vars, dynamic_device)
    control = PSY.get_inner_control(dynamic_device)
    logic = _voltage_logic(dynamic_device)
    Vt_filt = states[1]
    V, I = _terminal_phasors(inner_vars)
    ode[1] =
        low_pass_mass_matrix(_magnitude(V), Vt_filt, 1.0, PSY.get_T_rv(control))[2]
    Iq_inj =
        _get_reactive_injection(
            control,
            _start_voltage(dynamic_device, control),
            Vt_filt,
        )
    V_local = _local_voltage(control, V, I)
    function Iq(limits...)
        iq = _reactive_current!(ode, states, control, inner_vars, V_local, limits) + Iq_inj
        return logic.holds_Iq ? oftype(iq, logic.Iq_bl) : iq
    end
    commands = _limit_commands(control, logic, Vt_filt, inner_vars[Id_oc_var], Iq)
    logic.is_dip && _freeze!(ode, states, control, logic)
    return commands
end

function _set_start_values!(
    device::DynamicWrapper,
    control::PSY.RECurrentControlD,
    inputs,
    x0,
)
    V = x0[get_global_index(device)[:Vt_filt]]
    iszero(PSY.get_V_ref0(control)) &&
        _find_voltage_sides(control, V).is_dip &&
        @warn "Device $(PSY.get_name(device)) starts in a voltage dip, at $(round(V; sigdigits = 4)) pu. V_ref0 = 0 of its RECurrentControlD takes this voltage as the reference. Set V_ref0 to the voltage before the dip."
    _set_start_voltage!(device, control, V)
    return
end
