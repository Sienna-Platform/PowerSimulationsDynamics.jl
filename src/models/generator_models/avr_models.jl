##################################
###### Mass Matrix Entries #######
##################################

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::T,
    global_index::Base.ImmutableDict{Symbol, Int64},
) where {T <: PSY.ExcitationSystemDynamics}
    @debug "Using default mass matrix entries $T"
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.SEXS,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vf], global_index[:Vf]] = PSY.get_Te(avr)
    mass_matrix[global_index[:Vr], global_index[:Vr]] = PSY.get_Tb(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.SCRX,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Tb(avr) # left hand side
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Te(avr) #
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.EXST1,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vrll], global_index[:Vrll]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr], global_index[:Vr]] = PSY.get_Ta(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::Union{PSY.ESAC1A, PSY.EXAC1, PSY.EXAC1A, PSY.EXAC2},
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Ta(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ESST1A,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Tb1(avr)
    mass_matrix[global_index[:Va], global_index[:Va]] = PSY.get_Ta(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ST6B,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:x_d], global_index[:x_d]] = PSY.get_T_da(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ST8C,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:x_a3], global_index[:x_a3]] = PSY.get_T_a(avr)
    mass_matrix[global_index[:x_a4], global_index[:x_a4]] = PSY.get_T_f(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.IEEET1,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vt], global_index[:Vt]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Ta(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::Union{PSY.ESDC1A, PSY.ESDC2A},
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vt], global_index[:Vt]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Ta(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ESAC6A,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Ta(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr3], global_index[:Vr3]] = PSY.get_Th(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ESAC8B,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:x_d], global_index[:x_d]] = PSY.get_Td(avr)
    mass_matrix[global_index[:Vr], global_index[:Vr]] = PSY.get_Ta(avr)
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ESST4B,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vt], global_index[:Vt]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Ta(avr)
    return
end

# One of the two lags of the filter of EXPIC1 is zero, because the data type has one state for it
_filter_time_constant(avr::PSY.EXPIC1) = max(PSY.get_Ta_2(avr), PSY.get_Ta_4(avr))

# Time constants of the lag and of the washout in the rate feedback of EXPIC1. The two can change
# places, and the washout cannot have the zero.
function _rate_feedback_time_constants(avr::PSY.EXPIC1)
    Tf_1, Tf_2 = PSY.get_Tf_1(avr), PSY.get_Tf_2(avr)
    return iszero(Tf_2) && PSY.get_Kf(avr) > 0.0 ? (Tf_2, Tf_1) : (Tf_1, Tf_2)
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.EXPIC1,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    T_lag, T_washout = _rate_feedback_time_constants(avr)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = _filter_time_constant(avr)
    mass_matrix[global_index[:Vf], global_index[:Vf]] = iszero(PSY.get_Te(avr)) ? 0.0 : 1.0
    mass_matrix[global_index[:Vr3], global_index[:Vr3]] = T_lag
    mass_matrix[global_index[:Vr4], global_index[:Vr4]] = T_washout
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.EX4VSA,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vll], global_index[:Vll]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vex], global_index[:Vex]] = PSY.get_Te(avr)
    return
end

##################################
##### Differential Equations #####
##################################

function mdl_avr_ode!(
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRFixed, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Update Vf voltage on inner vars. In AVRFixed, Vf = V_ref
    inner_vars[Vf_var] = get_V_ref(dynamic_device)

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRSimple, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.AVRSimple)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vf = internal_states[1]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get Parameters
    Kv = PSY.get_Kv(PSY.get_excitation_system_dynamics(dynamic_device))

    #Compute ODEs
    output_ode[local_ix[1]] = Kv * (V_ref - V_th)

    #Update inner_vars
    inner_vars[Vf_var] = Vf

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRTypeI, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V0_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.AVRTypeI)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vf = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Vm = internal_states[4]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ka = PSY.get_Ka(avr)
    Ke = PSY.get_Ke(avr)
    Kf = PSY.get_Kf(avr)
    Ta = PSY.get_Ta(avr)
    Te = PSY.get_Te(avr)
    Tf = PSY.get_Tf(avr)
    Tr = PSY.get_Tr(avr)
    Ae = PSY.get_Ae(avr)
    Be = PSY.get_Be(avr)

    #Compute auxiliary parameters
    Se_Vf = Ae * exp(Be * abs(Vf)) #16.13
    V_ref = V0_ref + Vs

    # Compute block derivatives
    _, dVm_dt = low_pass(V_th, Vm, 1.0, Tr)
    y_hp, dVr2_dt = high_pass(Vf, Vr2, Kf, Tf)
    _, dVr1_dt = low_pass(V_ref - Vm - y_hp, Vr1, Ka, Ta)
    _, dVf_dt = low_pass_modified(Vr1, Vf, 1.0, Ke + Se_Vf, Te)

    #Compute 4 States AVR ODE:
    output_ode[local_ix[1]] = dVf_dt #16.12c
    output_ode[local_ix[2]] = dVr1_dt #16.12a
    output_ode[local_ix[3]] = dVr2_dt #16.12b
    output_ode[local_ix[4]] = dVm_dt #16.11

    #Update inner_vars
    inner_vars[Vf_var] = Vf

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRTypeII, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V0_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.AVRTypeII)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vf = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Vm = internal_states[4]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    K0 = PSY.get_K0(avr)
    T1 = PSY.get_T1(avr)
    T2 = PSY.get_T2(avr)
    T3 = PSY.get_T3(avr)
    T4 = PSY.get_T4(avr)
    Te = PSY.get_Te(avr)
    Tr = PSY.get_Tr(avr)
    Ae = PSY.get_Ae(avr)
    Be = PSY.get_Be(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)

    #Compute auxiliary parameters
    Se_Vf = Ae * exp(Be * abs(Vf)) #16.13
    V_ref = V0_ref + Vs

    # Compute block derivatives
    _, dVm_dt = low_pass(V_th, Vm, 1.0, Tr)
    y_ll1, dVr1_dt = lead_lag(V_ref - Vm, Vr1, K0, T2, T1)
    y_ll2, dVr2_dt = lead_lag(y_ll1, K0 * Vr2, 1.0, K0 * T4, K0 * T3)
    Vr = clamp(y_ll2, Va_min, Va_max)
    _, dVf_dt = low_pass_modified(Vr, Vf, 1.0, 1.0 + Se_Vf, Te)

    #Compute 4 States AVR ODE:
    output_ode[local_ix[1]] = dVf_dt #16.18
    output_ode[local_ix[2]] = dVr1_dt #16.14
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVm_dt #16.11

    #Update inner_vars
    inner_vars[Vf_var] = Vf

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESAC1A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain avr
    avr = PSY.get_excitation_system_dynamics(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, typeof(avr))

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Ve = internal_states[4]
    Vr3 = internal_states[5]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]
    Xad_Ifd = inner_vars[Xad_Ifd_var]

    #Get parameters
    Tr = PSY.get_Tr(avr)
    Ta = PSY.get_Ta(avr)
    Tb = PSY.get_Tb(avr)
    Tc = PSY.get_Tc(avr)
    Ka = PSY.get_Ka(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr) #Not used without UEL or OEL
    Te = PSY.get_Te(avr) # Te > 0
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr) # Te > 0
    Kc = PSY.get_Kc(avr)
    Kd = PSY.get_Kd(avr)
    Ke = PSY.get_Ke(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    #Obtain saturation
    Se = saturation_function(avr, Ve)

    #Compute auxiliary parameters
    I_N = Kc * Xad_Ifd / Ve
    V_FE = Kd * Xad_Ifd + Ke * Ve + Se * Ve
    Vf = Ve * rectifier_function(I_N)

    # Compute blocks
    _, dVm_dt = low_pass_mass_matrix(V_th, Vm, 1.0, Tr)
    V_F, dVr3_dt = high_pass(V_FE, Vr3, Kf, Tf)
    V_in = V_ref + Vs - Vm - V_F
    y_ll, dVr1_dt = lead_lag_mass_matrix(V_in, Vr1, 1.0, Tc, Tb)
    Vr2_sat, dVr2_dt = low_pass_nonwindup_mass_matrix(y_ll, Vr2, Ka, Ta, Va_min, Va_max)

    #Set clamping for Vr2.
    V_R = clamp(Vr2_sat, Vr_min, Vr_max)

    #Compute 4 States AVR ODE:
    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dVr1_dt #dVr1/dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = (1.0 / Te) * (V_R - V_FE) #dVe/dt
    output_ode[local_ix[5]] = dVr3_dt

    #Update inner_vars
    inner_vars[Vf_var] = Vf

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.SEXS, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain references
    V0_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.SEXS)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vf = internal_states[1]
    Vr = internal_states[2]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ta_Tb = PSY.get_Ta_Tb(avr)
    Tb = PSY.get_Tb(avr)
    Ta = Tb * Ta_Tb
    Te = PSY.get_Te(avr)
    K = PSY.get_K(avr)
    V_min, V_max = PSY.get_V_lim(avr)

    #Compute auxiliary parameters
    V_in = V0_ref + Vs - V_th
    V_LL, dVr_dt = lead_lag_mass_matrix(V_in, Vr, 1.0, Ta, Tb)
    _, dVf_dt = low_pass_nonwindup_mass_matrix(V_LL, Vf, K, Te, V_min, V_max)

    #Compute 2 States AVR ODE:
    output_ode[local_ix[1]] = dVf_dt
    output_ode[local_ix[2]] = dVr_dt

    #Update inner_vars
    inner_vars[Vf_var] = Vf

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.SCRX, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V0_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.SCRX) #

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vr1 = internal_states[1]
    Vr2 = internal_states[2]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2) # real and imaginary >> Ec
    Vs = inner_vars[V_pss_var] #Vs, PSS output
    Ifd = inner_vars[Xad_Ifd_var] # read Lad Ifd

    #Get parameters << keep
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ta_Tb = PSY.get_Ta_Tb(avr) # Ta/Tb
    Tb = PSY.get_Tb(avr)
    Ta = Tb * Ta_Tb
    Te = PSY.get_Te(avr)
    K = PSY.get_K(avr)
    V_min, V_max = PSY.get_Efd_lim(avr) #Efd_lim (V_lim)
    switch = PSY.get_switch(avr) # reads switch parameters
    rc_rfd = PSY.get_rc_rfd(avr)

    #Compute auxiliary parameters << keep
    V_in = V0_ref + Vs - V_th #sum of V
    V_LL, dVr1_dt = lead_lag_mass_matrix(V_in, Vr1, 1.0, Ta, Tb) # 1st block
    Vr2_sat, dVr2_dt = low_pass_nonwindup_mass_matrix(V_LL, Vr2, K, Te, V_min, V_max) # gain K , 2nd block

    # Switch multiplier
    mult = switch == 0 ? V_th : one(typeof(V_th))
    V_ex = mult * Vr2_sat

    #Negative current logic
    if rc_rfd == 0.0 # a float
        E_fd = V_ex
    else
        E_fd = Ifd > 0.0 ? V_ex : -Ifd * rc_rfd
    end

    #Compute 2 States AVR ODE: << move this after? (final computation)
    output_ode[local_ix[1]] = dVr1_dt
    output_ode[local_ix[2]] = dVr2_dt

    #Update inner_vars << do this after
    inner_vars[Vf_var] = E_fd # field voltage from rc_rfd

    return
end

function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EXST1, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V0_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.EXST1)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    Vrll = internal_states[2]
    Vr = internal_states[3]
    Vfb = internal_states[4]

    #Define external states for device
    Vt = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2) # machine's terminal voltage
    Vs = inner_vars[V_pss_var] # PSS output 
    Ifd = inner_vars[Xad_Ifd_var] # machine's field current in exciter base 

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Tr = PSY.get_Tr(avr)
    Vi_min, Vi_max = PSY.get_Vi_lim(avr)
    Tc = PSY.get_Tc(avr)
    Tb = PSY.get_Tb(avr)
    Ka = PSY.get_Ka(avr)
    Ta = PSY.get_Ta(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Kc = PSY.get_Kc(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)

    #Compute auxiliary parameters
    V_ref = V0_ref + Vs

    # Compute block derivatives
    _, dVm_dt = low_pass_mass_matrix(Vt, Vm, 1.0, Tr)
    y_hp, dVfb_dt = high_pass(Vr, Vfb, Kf, Tf)
    y_ll, dVrll_dt =
        lead_lag_mass_matrix(clamp(V_ref - Vm - y_hp, Vi_min, Vi_max), Vrll, 1.0, Tc, Tb)
    _, dVr_dt = low_pass_mass_matrix(y_ll, Vr, Ka, Ta)

    #Compute 4 States AVR ODE:
    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dVrll_dt
    output_ode[local_ix[3]] = dVr_dt
    output_ode[local_ix[4]] = dVfb_dt

    #Update inner_vars
    Vf = _clamp(Vr, Vt * Vr_min - Kc * Ifd, Vt * Vr_max - Kc * Ifd)
    inner_vars[Vf_var] = Vf
    return
end

# The EXAC exciters differ in the limits of the amplifier, the path from the amplifier to the
# exciter, and the signal of the rate feedback.
_amplifier_limits(avr::PSY.EXAC1) = PSY.get_Vr_lim(avr)
_amplifier_limits(avr::Union{PSY.EXAC1A, PSY.EXAC2}) = PSY.get_Va_lim(avr)

# Regulator output for the amplifier output `Va` and the exciter field current `V_FE`
_regulator_output(::PSY.EXAC1, Va, V_FE) = Va
_regulator_output(avr::PSY.EXAC1A, Va, V_FE) = clamp(Va, PSY.get_Vr_lim(avr)...)
function _regulator_output(avr::PSY.EXAC2, Va, V_FE)
    # The low value gate gives the output to the field current limiter
    V_L = PSY.get_Kl(avr) * (PSY.get_V_lr(avr) - V_FE)
    gate = _clamp(Va - PSY.get_Kh(avr) * V_FE, -Inf, V_L)
    return clamp(PSY.get_Kb(avr) * gate, PSY.get_Vr_lim(avr)...)
end

_rate_feedback_signal(::Union{PSY.EXAC1, PSY.EXAC2}, V_FE, Vf) = V_FE
_rate_feedback_signal(::PSY.EXAC1A, V_FE, Vf) = Vf

_exciter_field_current(avr::Union{PSY.EXAC1, PSY.EXAC1A, PSY.EXAC2}, Ve, Ifd) =
    PSY.get_Kd(avr) * Ifd + PSY.get_Ke(avr) * Ve + dc_exciter_saturation(avr, Ve)

function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: Union{PSY.EXAC1, PSY.EXAC1A, PSY.EXAC2},
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, A)

    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Ve = internal_states[4]
    Vr3 = internal_states[5]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]
    Ifd = inner_vars[Xad_Ifd_var]
    Va_min, Va_max = _amplifier_limits(avr)

    V_FE = _exciter_field_current(avr, Ve, Ifd)
    Vf = rectified_voltage(Ve, PSY.get_Kc(avr) * Ifd)

    _, dVm_dt = low_pass_mass_matrix(V_th, Vm, 1.0, PSY.get_Tr(avr))
    V_F, dVr3_dt = high_pass(
        _rate_feedback_signal(avr, V_FE, Vf),
        Vr3,
        PSY.get_Kf(avr),
        PSY.get_Tf(avr), # Tf > 0
    )
    y_ll, dVr1_dt = lead_lag_mass_matrix(
        V_ref + Vs - Vm - V_F,
        Vr1,
        1.0,
        PSY.get_Tc(avr),
        PSY.get_Tb(avr),
    )
    Va, dVr2_dt = low_pass_nonwindup_mass_matrix(
        y_ll,
        Vr2,
        PSY.get_Ka(avr),
        PSY.get_Ta(avr),
        Va_min,
        Va_max,
    )
    # The diodes of the exciter stop at zero voltage
    _, dVe_dt = integrator_nonwindup(
        _regulator_output(avr, Va, V_FE) - V_FE,
        Ve,
        1.0,
        PSY.get_Te(avr), # Te > 0
        0.0,
        Inf,
    )

    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVe_dt
    output_ode[local_ix[5]] = dVr3_dt

    inner_vars[Vf_var] = Vf
    return
end

function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESST1A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V0_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.ESST1A)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Va = internal_states[4]
    Vr3 = internal_states[5]

    #Define external states for device
    Vt = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2) # machine's terminal voltage
    Vs = inner_vars[V_pss_var] # PSS output 
    Ifd = inner_vars[Xad_Ifd_var] # machine's field current in exciter base 

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    UEL = PSY.get_UEL_flags(avr)
    VOS = PSY.get_PSS_flags(avr)
    Tr = PSY.get_Tr(avr)
    Vi_min, Vi_max = PSY.get_Vi_lim(avr)
    Tc = PSY.get_Tc(avr)
    Tb = PSY.get_Tb(avr)
    Tc1 = PSY.get_Tc1(avr)
    Tb1 = PSY.get_Tb1(avr)
    Ka = PSY.get_Ka(avr)
    Ta = PSY.get_Ta(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Kc = PSY.get_Kc(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    K_lr = PSY.get_K_lr(avr)
    I_lr = PSY.get_I_lr(avr)

    #Compute auxiliary parameters
    Itemp = K_lr * (Ifd - I_lr)
    Iresult = Itemp > 0.0 ? Itemp : 0.0

    if VOS == 1
        V_ref = V0_ref + Vs
        Va_sum = Va - Iresult
    elseif VOS == 2
        V_ref = V0_ref
        Va_sum = Va - Iresult + Vs
    end

    # Compute block derivatives
    _, dVm_dt = low_pass_mass_matrix(Vt, Vm, 1.0, Tr)
    y_hp, dVr3_dt = high_pass(Va_sum, Vr3, Kf, Tf)
    y_ll1, dVr1_dt =
        lead_lag_mass_matrix(clamp(V_ref - Vm - y_hp, Vi_min, Vi_max), Vr1, 1.0, Tc, Tb)
    y_ll2, dVr2_dt =
        lead_lag_mass_matrix(y_ll1, Vr2, 1.0, Tc1, Tb1)
    _, dVa_dt = low_pass_nonwindup_mass_matrix(y_ll2, Va, Ka, Ta, Va_min, Va_max)

    #Compute 5 States AVR ODE:
    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVa_dt
    output_ode[local_ix[5]] = dVr3_dt

    #Update inner_vars
    Vf = _clamp(Va_sum, Vt * Vr_min, Vt * Vr_max - Kc * Ifd)
    inner_vars[Vf_var] = Vf
    return
end

######################################################################
function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ST6B, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain avr
    avr = PSY.get_excitation_system_dynamics(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, typeof(avr))

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    x_i = internal_states[2]
    x_d = internal_states[3]
    Vg = internal_states[4]

    #Define external states for device
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2) # machine's terminal voltage
    Vs = inner_vars[V_pss_var] # PSS output 
    Xad_Ifd = inner_vars[Xad_Ifd_var] # machine's field current in exciter base

    #Get parameters
    Tr = PSY.get_Tr(avr)
    K_pa = PSY.get_K_pa(avr) #k_pa>0
    K_ia = PSY.get_K_ia(avr)
    K_da = PSY.get_K_da(avr)
    T_da = PSY.get_T_da(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)
    K_ff = PSY.get_K_ff(avr)
    K_m = PSY.get_K_m(avr)
    K_ci = PSY.get_K_ci(avr) #K_cl in pss
    K_lr = PSY.get_K_lr(avr)
    I_lr = _field_current_limit(dynamic_device, avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Kg = PSY.get_Kg(avr)
    Tg = PSY.get_Tg(avr) #T_g>0

    #Compute block derivatives
    _, dVm_dt = low_pass_mass_matrix(V_th, Vm, 1.0, Tr)
    pid_input = V_ref + Vs - Vm
    pi_out, dx_i = pi_block_nonwindup(pid_input, x_i, K_pa, K_ia, Va_min, Va_max)
    pd_out, dx_d = high_pass_mass_matrix(pid_input, x_d, K_da, T_da)
    Va = pi_out + pd_out

    ff_out = ((Va - Vg) * K_m) + (K_ff * Va)
    V_r1 = max(((I_lr * K_ci) - Xad_Ifd) * K_lr, Vr_min)
    V_r2 = clamp(ff_out, Vr_min, Vr_max)
    V_r = _clamp(V_r2, -Inf, V_r1)
    E_fd = V_r * Vm
    _, dVg = low_pass(E_fd, Vg, Kg, Tg)

    #Compute 4 States AVR ODE:
    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dx_i
    output_ode[local_ix[3]] = dx_d
    output_ode[local_ix[4]] = dVg

    #Update inner_vars
    inner_vars[Vf_var] = E_fd
    return
end

# Source of the controlled rectifier of ST8C: the terminal voltage and current, or the constant `K_p`
_st8c_source_voltage(avr::PSY.ST8C, V, I) =
    if PSY.get_SW1_Flag(avr) < 2
        Kp = PSY.get_K_p(avr) * cis(deg2rad(PSY.get_theta_p(avr)))
        _compound_source_voltage(Kp, PSY.get_K_i1(avr), PSY.get_X_l(avr), V, I)
    else
        PSY.get_K_p(avr) * one(real(V))
    end

# Voltages of the two rectifiers of ST8C. The terminal current feeds the second one, which adds its
# voltage to the output.
function _st8c_rectifier_voltages(avr::PSY.ST8C, V, I, Ifd)
    V_e = _st8c_source_voltage(avr, V, I)
    V_b1 = rectified_voltage(V_e, PSY.get_K_c1(avr) * Ifd)
    V_b2 = rectified_voltage(PSY.get_K_i2(avr) * abs(I), PSY.get_K_c2(avr) * Ifd)
    return min(V_b1, PSY.get_VB1_max(avr)), min(V_b2, PSY.get_VB2_max(avr))
end

function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ST8C, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.ST8C)

    #Define inner states for component
    internal_states = @view device_states[local_ix]
    Vm = internal_states[1] # Sensed Voltage
    x_a1 = internal_states[2] # Regulator Integrator
    x_a2 = internal_states[3] # Field Regulator
    x_a3 = internal_states[4] # Controller Integrator
    x_a4 = internal_states[5] # Regulator Feedback

    #Define external states for device
    Vt = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2) # machine's terminal voltage
    Vs = inner_vars[V_pss_var] # PSS output 
    Ifd = inner_vars[Xad_Ifd_var] # machine's field current in exciter base 

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Tr = PSY.get_Tr(avr)
    K_pr = PSY.get_K_pr(avr)
    K_ir = PSY.get_K_ir(avr)
    Vpi_min, Vpi_max = PSY.get_Vpi_lim(avr)
    K_pa = PSY.get_K_pa(avr)
    K_ia = PSY.get_K_ia(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)
    K_a = PSY.get_K_a(avr)
    T_a = PSY.get_T_a(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    K_f = PSY.get_K_f(avr)
    T_f = PSY.get_T_f(avr)

    # Compute block derivatives
    _, dVm_dt = low_pass_mass_matrix(Vt, Vm, 1.0, Tr)
    V_pi_in = V_ref + Vs - Vm
    Ifd_ref, dxa1_dt = pi_block_nonwindup(V_pi_in, x_a1, K_pr, K_ir, Vpi_min, Vpi_max)
    Ifd_diff = Ifd_ref - x_a4
    pi_out, dxa2_dt = pi_block_nonwindup(Ifd_diff, x_a2, K_pa, K_ia, Va_min, Va_max)
    _, dxa3_dt = low_pass_nonwindup_mass_matrix(pi_out, x_a3, K_a, T_a, Vr_min, Vr_max)
    _, dxa4_dt = low_pass_mass_matrix(Ifd, x_a4, K_f, T_f)

    # Compute the voltages of the two rectifiers
    V = complex(inner_vars[VR_gen_var], inner_vars[VI_gen_var])
    I = _terminal_current(device_states, inner_vars, dynamic_device)
    V_b1, V_b2 = _st8c_rectifier_voltages(avr, V, I, Ifd)

    #Compute 5 States AVR ODE:
    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dxa1_dt
    output_ode[local_ix[3]] = dxa2_dt
    output_ode[local_ix[4]] = dxa3_dt
    output_ode[local_ix[5]] = dxa4_dt

    #Update inner_vars
    Efd = V_b1 * x_a3 + V_b2
    inner_vars[Vf_var] = Efd
    return
end

# The start can replace a parameter of an exciter. The wrapper has the value of this simulation. The
# exciter keeps it in its `ext`, after the value of the data, for a start from given states.
_get_start_key(name::String) = "simulation_start_$name"

function _replace_parameter!(wrapper::DynamicWrapper, avr, name::String, data, value)
    get_ext(wrapper)[name] = value
    PSY.get_ext(avr)[_get_start_key(name)] = [data, value]
    return
end

# False if no start replaced the parameter, or if the user changed the data after it.
function _restore_parameter!(wrapper::DynamicWrapper, avr, name::String, data)
    old_data, value = get(PSY.get_ext(avr), _get_start_key(name), (NaN, NaN))
    old_data == data || return false
    get_ext(wrapper)[name] = Float64(value)
    return true
end

# I_lr of an ST6B in this simulation. The start replaces it if the limiter is active there.
_field_current_limit(dynamic_device::DynamicWrapper, avr::PSY.ST6B) =
    get(get_ext(dynamic_device), "I_lr", PSY.get_I_lr(avr))::Float64

# Ke of a DC exciter in this simulation. The start computes it if the data has Ke = 0.
_exciter_constant(dynamic_device::DynamicWrapper, avr::PSY.ExcitationSystemDynamics) =
    get(get_ext(dynamic_device), "Ke", PSY.get_Ke(avr))::Float64

# Regulator limits of the rotating exciters at the terminal voltage V_th
_regulator_limits(avr::Union{PSY.IEEET1, PSY.ESDC1A}, ::ACCEPTED_REAL_TYPES) =
    PSY.get_Vr_lim(avr)
_regulator_limits(avr::Union{PSY.ESDC2A, PSY.ESAC6A}, V_th::ACCEPTED_REAL_TYPES) =
    map(x -> V_th * x, PSY.get_Vr_lim(avr))

function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.IEEET1, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.IEEET1)

    internal_states = @view device_states[local_ix]
    Vt = internal_states[1]
    Vr1 = internal_states[2]
    Vf = internal_states[3]
    Vr2 = internal_states[4]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]
    Te = PSY.get_Te(avr) # Te > 0
    Vr_min, Vr_max = _regulator_limits(avr, V_th)

    _, dVt_dt = low_pass_mass_matrix(V_th, Vt, 1.0, PSY.get_Tr(avr))
    V_F, dVr2_dt = high_pass(Vf, Vr2, PSY.get_Kf(avr), PSY.get_Tf(avr))
    Vr, dVr1_dt = low_pass_nonwindup_mass_matrix(
        V_ref + Vs - Vt - V_F,
        Vr1,
        PSY.get_Ka(avr),
        PSY.get_Ta(avr),
        Vr_min,
        Vr_max,
    )

    output_ode[local_ix[1]] = dVt_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] =
        (
            Vr - _exciter_constant(dynamic_device, avr) * Vf -
            dc_exciter_saturation(avr, Vf)
        ) / Te
    output_ode[local_ix[4]] = dVr2_dt

    inner_vars[Vf_var] = Vf
    return
end

function mdl_avr_ode!(
    device_states::AbstractArray,
    output_ode::AbstractArray,
    inner_vars::AbstractArray,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: Union{PSY.ESDC1A, PSY.ESDC2A},
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, A)

    internal_states = @view device_states[local_ix]
    Vt = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Vf = internal_states[4]
    Vr3 = internal_states[5]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]
    Vr_min, Vr_max = _regulator_limits(avr, V_th)

    _, dVt_dt = low_pass_mass_matrix(V_th, Vt, 1.0, PSY.get_Tr(avr))
    V_F, dVr3_dt = high_pass(Vf, Vr3, PSY.get_Kf(avr), PSY.get_Tf(avr))
    y_ll, dVr1_dt = lead_lag_mass_matrix(
        V_ref + Vs - Vt - V_F,
        Vr1,
        1.0,
        PSY.get_Tc(avr),
        PSY.get_Tb(avr),
    )
    Vr, dVr2_dt = low_pass_nonwindup_mass_matrix(
        y_ll,
        Vr2,
        PSY.get_Ka(avr),
        PSY.get_Ta(avr),
        Vr_min,
        Vr_max,
    )
    # The exciter stops at zero field voltage, the PSS/E default
    _, dVf_dt = integrator_nonwindup(
        Vr - _exciter_constant(dynamic_device, avr) * Vf - dc_exciter_saturation(avr, Vf),
        Vf,
        1.0,
        PSY.get_Te(avr), # Te > 0
        0.0,
        Inf,
    )

    output_ode[local_ix[1]] = dVt_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVf_dt
    output_ode[local_ix[5]] = dVr3_dt

    inner_vars[Vf_var] = Vf
    return
end

# Exciter field current and field current limiter input of ESAC6A at the exciter voltage `Ve`
function _esac6a_field_current(avr::PSY.ESAC6A, Ve, Ifd)
    V_FE = PSY.get_Kd(avr) * Ifd + PSY.get_Ke(avr) * Ve + dc_exciter_saturation(avr, Ve)
    V_H = clamp(PSY.get_Kh(avr) * (V_FE - PSY.get_VFE_lim(avr)), 0.0, PSY.get_VH_max(avr))
    return V_FE, V_H
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESAC6A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.ESAC6A)

    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Ve = internal_states[4]
    Vr3 = internal_states[5]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Vs = inner_vars[V_pss_var]
    Ifd = inner_vars[Xad_Ifd_var]
    Va_min, Va_max = PSY.get_Va_lim(avr)
    Vr_min, Vr_max = _regulator_limits(avr, V_th)

    _, dVm_dt = low_pass_mass_matrix(V_th, Vm, 1.0, PSY.get_Tr(avr))
    y_ll, dVr1_dt = lead_lag_mass_matrix(
        V_ref + Vs - Vm,
        Vr1,
        PSY.get_Ka(avr),
        PSY.get_Tk(avr),
        PSY.get_Ta(avr),
    )
    Va, dVr2_dt = lead_lag_mass_matrix_nonwindup(
        y_ll,
        Vr2,
        1.0,
        PSY.get_Tc(avr),
        PSY.get_Tb(avr),
        Va_min,
        Va_max,
    )
    V_FE, V_H = _esac6a_field_current(avr, Ve, Ifd)
    V_HL, dVr3_dt =
        lead_lag_mass_matrix(V_H, Vr3, 1.0, PSY.get_Tj(avr), PSY.get_Th(avr))
    # The diodes of the exciter stop at zero voltage
    _, dVe_dt = integrator_nonwindup(
        _clamp(Va - V_HL, Vr_min, Vr_max) - V_FE,
        Ve,
        1.0,
        PSY.get_Te(avr), # Te > 0
        0.0,
        Inf,
    )

    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVe_dt
    output_ode[local_ix[5]] = dVr3_dt

    inner_vars[Vf_var] = rectified_voltage(Ve, PSY.get_Kc(avr) * Ifd)
    return
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESAC8B, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.ESAC8B)

    internal_states = LocalStates(device_states, local_ix)
    Vm = internal_states[1]
    x_i = internal_states[2]
    x_d = internal_states[3]
    Vr = internal_states[4]
    Efd = internal_states[5]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    V_in = V_ref + inner_vars[V_pss_var] - Vm
    Ki = PSY.get_Ki(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)

    _, dVm_dt = low_pass_mass_matrix(V_th, Vm, 1.0, PSY.get_Tr(avr))
    # The integrator has no limit, so it winds up while the regulator is at its limit
    y_pi, dx_i = pi_block(V_in, x_i, PSY.get_Kp(avr), Ki)
    y_d, dx_d = high_pass_mass_matrix(V_in, x_d, PSY.get_Kd(avr), PSY.get_Td(avr))
    Vr_sat, dVr_dt = low_pass_nonwindup_mass_matrix(
        y_pi + y_d,
        Vr,
        PSY.get_Ka(avr),
        PSY.get_Ta(avr),
        Vr_min,
        Vr_max,
    )
    _, dEfd_dt = integrator_nonwindup(
        Vr_sat - PSY.get_Ke(avr) * Efd - dc_exciter_saturation(avr, Efd),
        Efd,
        1.0,
        PSY.get_Te(avr), # Te > 0
        0.0,
        Inf,
    )

    rates = LocalStates(output_ode, local_ix)
    rates[1] = dVm_dt
    # Without integral gain, the regulator has no state, so its rate must be zero
    rates[2] = iszero(Ki) ? zero(dx_i) : dx_i
    rates[3] = dx_d
    rates[4] = dVr_dt
    rates[5] = dEfd_dt

    inner_vars[Vf_var] = Efd
    return
end

# Voltage of a compound source, from the phasors of the terminal voltage and current
_compound_source_voltage(Kp, Ki, Xl, V, I) = abs(Kp * V + im * (Ki + Kp * Xl) * I)

# The same in the equations and at the start of the exciter
function _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V = complex(inner_vars[VR_gen_var], inner_vars[VI_gen_var])
    I = _terminal_current(device_states, inner_vars, dynamic_device)
    return _compound_source_voltage(avr, V, I)
end

function _compound_source_voltage(avr::PSY.ESST4B, V, I)
    Kp = PSY.get_Kp(avr) * cis(deg2rad(PSY.get_thetap(avr)))
    return _compound_source_voltage(Kp, PSY.get_Ki(avr), PSY.get_Xl(avr), V, I)
end

_compound_source_voltage(avr::PSY.EXPIC1, V, I) =
    _compound_source_voltage(PSY.get_Kp(avr), PSY.get_Ki(avr), 0.0, V, I)

# Voltage of the rectifier bridge of ESST4B
_esst4b_source_voltage(avr::PSY.ESST4B, V_E, Ifd) =
    min(rectified_voltage(V_E, PSY.get_Kc(avr) * Ifd), PSY.get_VB_max(avr))

# Field voltage of ESST4B. The inner regulator reads it without a lag, so the division solves the
# loop. The limits after it are exact, because the loop gain is not negative.
function _esst4b_field_voltage(avr::PSY.ESST4B, V_E, Ifd, Vr2, Vm)
    V_B = _esst4b_source_voltage(avr, V_E, Ifd)
    K_pm = PSY.get_K_pm(avr)
    y = (K_pm * Vr2 + PSY.get_K_im(avr) * Vm) / (1.0 + K_pm * PSY.get_Kg(avr) * V_B)
    Vm_min, Vm_max = PSY.get_Vm_lim(avr)
    return V_B * clamp(y, Vm_min, Vm_max)
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESST4B, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.ESST4B)

    internal_states = LocalStates(device_states, local_ix)
    Vt = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Vm = internal_states[4]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    K_ir = PSY.get_K_ir(avr)
    K_im = PSY.get_K_im(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Vm_min, Vm_max = PSY.get_Vm_lim(avr)

    _, dVt_dt = low_pass_mass_matrix(V_th, Vt, 1.0, PSY.get_Tr(avr))
    Vr, dVr1_dt = pi_block_nonwindup(
        V_ref + inner_vars[V_pss_var] - Vt,
        Vr1,
        PSY.get_K_pr(avr),
        K_ir,
        Vr_min,
        Vr_max,
    )
    _, dVr2_dt = low_pass_mass_matrix(Vr, Vr2, 1.0, PSY.get_Ta(avr))
    V_E = _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    Efd = _esst4b_field_voltage(avr, V_E, inner_vars[Xad_Ifd_var], Vr2, Vm)
    # The output of this block is at a limit when the solution of the loop is
    _, dVm_dt = pi_block_nonwindup(
        Vr2 - PSY.get_Kg(avr) * Efd,
        Vm,
        PSY.get_K_pm(avr),
        K_im,
        Vm_min,
        Vm_max,
    )

    rates = LocalStates(output_ode, local_ix)
    # Without integral gain, the regulator has no state, so its rate must be zero
    rates[1] = dVt_dt
    rates[2] = iszero(K_ir) ? zero(dVr1_dt) : dVr1_dt
    rates[3] = dVr2_dt
    rates[4] = iszero(K_im) ? zero(dVm_dt) : dVm_dt

    inner_vars[Vf_var] = Efd
    return
end

_has_source(avr::PSY.EXPIC1) = PSY.get_Kp(avr) != 0.0 || PSY.get_Ki(avr) != 0.0

# Voltage of the rectifier bridge of EXPIC1. Without a source gain it is 1.
function _expic1_source_voltage(avr::PSY.EXPIC1, V_E, Ifd)
    V_B = rectified_voltage(V_E, PSY.get_Kc(avr) * Ifd)
    return _has_source(avr) ? V_B : one(V_B)
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EXPIC1, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    V_ref = _get_compensated_V_ref(dynamic_device, inner_vars)
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.EXPIC1)

    internal_states = @view device_states[local_ix]
    Vm = internal_states[1]
    Vr1 = internal_states[2]
    Vr2 = internal_states[3]
    Vf = internal_states[4]
    Vr3 = internal_states[5]
    Vr4 = internal_states[6]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Ka = PSY.get_Ka(avr)
    Te = PSY.get_Te(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)
    T_lag, T_washout = _rate_feedback_time_constants(avr)

    _, dVm_dt = low_pass_mass_matrix(V_th, Vm, 1.0, PSY.get_Tr(avr))
    V_F, dVr4_dt = high_pass_mass_matrix(Vr3, Vr4, PSY.get_Kf(avr), T_washout)
    # Ta is the lead time constant of the regulator Ka (1 + s Ta) / s
    Va, dVr1_dt = pi_block_nonwindup(
        V_ref + inner_vars[V_pss_var] - Vm - V_F,
        Vr1,
        Ka * PSY.get_Ta(avr),
        Ka,
        Va_min,
        Va_max,
    )
    y_ll, dVr2_dt =
        lead_lag_mass_matrix(Va, Vr2, 1.0, PSY.get_Ta_3(avr), _filter_time_constant(avr))
    V_R = clamp(y_ll, PSY.get_Vr_lim(avr)...)
    _, dVr3_dt = low_pass_mass_matrix(V_R, Vr3, 1.0, T_lag)
    V_E = _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V_B = _expic1_source_voltage(avr, V_E, inner_vars[Xad_Ifd_var])
    E_0 = clamp(V_B * V_R, PSY.get_Efd_lim(avr)...)

    output_ode[local_ix[1]] = dVm_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    # Without its time constant, the exciter passes its input
    output_ode[local_ix[4]] = if iszero(Te)
        E_0 - Vf
    else
        (E_0 - PSY.get_Ke(avr) * Vf - dc_exciter_saturation(avr, Vf)) / Te
    end
    output_ode[local_ix[5]] = dVr3_dt
    output_ode[local_ix[6]] = dVr4_dt

    inner_vars[Vf_var] = Vf
    return
end

# No public document has the name EX4VSA. The equations are those of the model GENERIC1 of the
# STEPSS documentation, which has the same list of parameters. K1 is not used.
function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EX4VSA, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.EX4VSA)

    internal_states = @view device_states[local_ix]
    Vll = internal_states[1]
    Vex = internal_states[2]
    oel = internal_states[3]

    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    overcurrent = inner_vars[Xad_Ifd_var] - PSY.get_Iflim(avr)
    is_above_band, is_above_limit, is_limiting =
        _get_sides(dynamic_device, avr, (overcurrent - PSY.get_d(avr), overcurrent, oel))

    # The timer runs down, holds just below the limit, and runs up above it
    rate = if !is_above_band
        -one(overcurrent)
    elseif !is_above_limit
        zero(overcurrent)
    else
        PSY.get_f(avr) + PSY.get_Spar(avr) * overcurrent
    end
    _, doel_dt = integrator_nonwindup(rate, oel, 1.0, 1.0, PSY.get_Oel_lim(avr)...)

    V_in = _get_compensated_V_ref(dynamic_device, inner_vars) + inner_vars[V_pss_var] - V_th
    if is_limiting
        V_in = _clamp(V_in, -Inf, PSY.get_K2(avr) * overcurrent)
    end
    y_ll, dVll_dt =
        lead_lag_mass_matrix(V_in, Vll, PSY.get_G(avr), PSY.get_Ta(avr), PSY.get_Tb(avr))
    _, dVex_dt = low_pass_nonwindup_mass_matrix(
        y_ll,
        Vex,
        1.0,
        PSY.get_Te(avr),
        PSY.get_E_lim(avr)...,
    )

    output_ode[local_ix[1]] = dVll_dt
    output_ode[local_ix[2]] = dVex_dt
    output_ode[local_ix[3]] = doel_dt

    inner_vars[Vf_var] = Vex
    return
end

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::PSY.ESST3A,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vt], global_index[:Vt]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Ta(avr)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tm(avr)
    return
end

function _compound_source_voltage(avr::PSY.ESST3A, V, I)
    Kp = PSY.get_Kp(avr) * cis(deg2rad(PSY.get_thetap(avr)))
    return _compound_source_voltage(Kp, PSY.get_Ki(avr), PSY.get_Xl(avr), V, I)
end

# Voltage of the rectifier bridge
_source_voltage(avr::PSY.ESST3A, V_E, Ifd) =
    min(rectified_voltage(V_E, PSY.get_Kc(avr) * Ifd), PSY.get_VB_max(avr))

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESST3A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.ESST3A)
    Vt, Vr1, Vr2, Vm = @view device_states[local_ix]
    Ifd = inner_vars[Xad_Ifd_var]
    V_th = hypot(inner_vars[VR_gen_var], inner_vars[VI_gen_var])
    V_E = _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)

    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Vm_min, Vm_max = PSY.get_Vm_lim(avr)
    Efd = _source_voltage(avr, V_E, Ifd) * clamp(Vm, Vm_min, Vm_max)

    _, dVt_dt = low_pass_mass_matrix(V_th, Vt, 1.0, PSY.get_Tr(avr))
    V_error =
        _get_compensated_V_ref(dynamic_device, inner_vars) + inner_vars[V_pss_var] - Vt
    y_ll, dVr1_dt = lead_lag_mass_matrix(
        clamp(V_error, PSY.get_Vi_lim(avr)...),
        Vr1,
        1.0,
        PSY.get_Tc(avr),
        PSY.get_Tb(avr),
    )
    Vr, dVr2_dt = low_pass_nonwindup_mass_matrix(
        y_ll,
        Vr2,
        PSY.get_Ka(avr),
        PSY.get_Ta(avr),
        Vr_min,
        Vr_max,
    )
    _, dVm_dt = low_pass_nonwindup_mass_matrix(
        Vr - min(PSY.get_Kg(avr) * Efd, PSY.get_VG_max(avr)),
        Vm,
        PSY.get_Km(avr),
        PSY.get_Tm(avr),
        Vm_min,
        Vm_max,
    )

    output_ode[local_ix[1]] = dVt_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVm_dt

    inner_vars[Vf_var] = Efd
    return
end

# The exciters ESAC7C, ESST4C and REXS. The limiters of the excitation are not in the models.
const RegulatorExciter = Union{PSY.ESAC7C, PSY.ESST4C, PSY.REXS}

_time_constants(avr::PSY.ESAC7C) =
    (PSY.get_Tr(avr), 1.0, PSY.get_T_dr(avr), 1.0, PSY.get_Te(avr), PSY.get_T_f3(avr))
_time_constants(avr::PSY.ESST4C) =
    (PSY.get_Tr(avr), 1.0, 1.0, PSY.get_Ta(avr), PSY.get_Tg(avr))
_time_constants(avr::PSY.REXS) = (
    PSY.get_Tr(avr),
    1.0,
    PSY.get_Tb1(avr),
    PSY.get_Tb2(avr),
    PSY.get_Ta(avr),
    1.0,
    PSY.get_Tp(avr),
    PSY.get_Te(avr),
    PSY.get_T_f2(avr),
    PSY.get_Tf(avr),
)

function mass_matrix_avr_entries!(
    mass_matrix,
    avr::RegulatorExciter,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    for (state, T) in zip(PSY.get_states(avr), _time_constants(avr))
        haskey(global_index, state) || continue
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

# PI controller with non-windup limits, and `extra` in its limited output. The state is the
# integral part. Without an integral gain there is no state, so its rate is zero.
function _limited_regulator(u, x, extra, Kp, Ki, (y_min, y_max))
    y = Kp * u + x + extra
    rate = _nonwindup_rate(Ki * u, y, _clamp(y, -Inf, y_min), _clamp(y, y_max, Inf), 1.0)
    return _clamp(y, y_min, y_max), iszero(Ki) ? zero(rate) : rate
end

function _exciter_field_current(avr::Union{PSY.ESAC7C, PSY.REXS}, Ve, Ifd)
    A, B = PSY.get_saturation_coeffs(avr)
    Sx = Ve > A ? B * (Ve - A)^2 : zero(Ve)
    return PSY.get_Kd(avr) * Ifd + PSY.get_Ke(avr) * Ve + Sx, Sx
end

function _compound_source_voltage(avr::Union{PSY.ESAC7C, PSY.ESST4C}, V, I)
    Kp = PSY.get_Kp(avr) * cis(PSY.get_thetap_rad(avr))
    return _compound_source_voltage(Kp, PSY.get_Ki(avr), PSY.get_Xl(avr), V, I)
end

# Factor of the output of the field current regulator
function _regulator_supply(
    avr::PSY.ESAC7C,
    V_FE,
    Efd,
    device_states,
    inner_vars,
    dynamic_device,
)
    PSY.get_SW2_Flag(avr) == 2 && return PSY.get_Kr(avr) * Efd
    Kp = PSY.get_Kp(avr)
    iszero(Kp) && iszero(PSY.get_Ki(avr)) && return one(Efd)
    V_E = if PSY.get_SW1_Flag(avr) == 2
        Kp * one(Efd)
    else
        _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    end
    V_B = rectified_voltage(V_E, PSY.get_Kc1(avr) * V_FE)
    VB_max = PSY.get_VB_max(avr)
    return iszero(VB_max) ? V_B : _clamp(V_B, -Inf, VB_max)
end

function _source_voltage(avr::PSY.ESST4C, V, I, Ifd)
    V_E = if PSY.get_SW1_Flag(avr) == 2
        PSY.get_Kp(avr) * one(real(V))
    else
        _compound_source_voltage(avr, V, I)
    end
    return min(rectified_voltage(V_E, PSY.get_Kc(avr) * Ifd), PSY.get_VB_max(avr))
end

function _present_source_voltage(avr::PSY.ESST4C, device_states, inner_vars, dynamic_device)
    V = complex(inner_vars[VR_gen_var], inner_vars[VI_gen_var])
    I = _terminal_current(device_states, inner_vars, dynamic_device)
    return _source_voltage(avr, V, I, inner_vars[Xad_Ifd_var])
end

function mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: RegulatorExciter,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, A)
    states = LocalStates(device_states, local_ix)
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    V_error =
        _get_compensated_V_ref(dynamic_device, inner_vars) + inner_vars[V_pss_var] -
        states[1]
    rates, Efd =
        _exciter_rates(
            avr,
            states,
            V_error,
            V_th,
            device_states,
            inner_vars,
            dynamic_device,
        )
    output = LocalStates(output_ode, local_ix)
    output[1] = V_th - states[1]
    for (ix, rate) in enumerate(rates)
        output[1 + ix] = rate
    end
    inner_vars[Vf_var] = Efd
    return
end

function _exciter_rates(
    avr::PSY.ESAC7C,
    states,
    V_error,
    V_th,
    device_states,
    inner_vars,
    dynamic_device,
)
    _, Vr, Vd, Va, Ve, Vf = states
    Ifd = inner_vars[Xad_Ifd_var]
    V_FE, Sx = _exciter_field_current(avr, Ve, Ifd)
    Efd = rectified_voltage(Ve, PSY.get_Kc(avr) * Ifd)

    u = V_error - PSY.get_K_f3(avr) / PSY.get_T_f3(avr) * (V_FE - Vf)
    derivative = if iszero(PSY.get_K_dr(avr))
        zero(u)
    else
        PSY.get_K_dr(avr) / PSY.get_T_dr(avr) * (u - Vd)
    end
    y_r, dVr = _limited_regulator(
        u,
        Vr,
        derivative,
        PSY.get_K_pr(avr),
        PSY.get_K_ir(avr),
        PSY.get_Vr_lim(avr),
    )
    u_a = y_r - PSY.get_K_f1(avr) * Efd - PSY.get_K_f2(avr) * V_FE
    y_a, dVa = _limited_regulator(
        u_a,
        Va,
        0.0,
        PSY.get_K_pa(avr),
        PSY.get_K_ia(avr),
        PSY.get_Va_lim(avr),
    )
    supply =
        _regulator_supply(avr, V_FE, Efd, device_states, inner_vars, dynamic_device)
    V_R = _clamp(supply * y_a, -PSY.get_Kl(avr) * V_FE, Inf)
    # The field current of the exciter limits its voltage
    Ve_max = if isfinite(PSY.get_VFE_max(avr)) && Ve > 0.0
        max(
            (PSY.get_VFE_max(avr) - PSY.get_Kd(avr) * Ifd) / (PSY.get_Ke(avr) + Sx / Ve),
            PSY.get_VE_min(avr),
        )
    else
        oftype(Ve, Inf)
    end
    dVe = _nonwindup_rate(V_R - V_FE, Ve, PSY.get_VE_min(avr), Ve_max, PSY.get_Te(avr))
    return (dVr, u - Vd, dVa, dVe, V_FE - Vf), Efd
end

function _exciter_rates(
    avr::PSY.ESST4C,
    states,
    V_error,
    V_th,
    device_states,
    inner_vars,
    dynamic_device,
)
    _, Vr, Vm, Va, Vg = states
    y_r, dVr = _limited_regulator(
        V_error,
        Vr,
        0.0,
        PSY.get_K_pr(avr),
        PSY.get_K_ir(avr),
        PSY.get_Vr_lim(avr),
    )
    u_m = y_r - min(Vg, PSY.get_VG_max(avr))
    y_m, dVm = _limited_regulator(
        u_m,
        Vm,
        0.0,
        PSY.get_K_pm(avr),
        PSY.get_K_im(avr),
        PSY.get_Vm_lim(avr),
    )
    y_a, dVa = low_pass_nonwindup_mass_matrix(
        y_m,
        Va,
        1.0,
        PSY.get_Ta(avr),
        PSY.get_Va_lim(avr)...,
    )
    Efd = y_a * _present_source_voltage(avr, device_states, inner_vars, dynamic_device)
    return (dVr, dVm, dVa, PSY.get_Kg(avr) * Efd - Vg), Efd
end

# Limits of REXS, which can depend on the terminal voltage and on the load of the exciter
function _scale_limits(avr::PSY.REXS, limits, V_th, Ve, Sx)
    factor = 1.0 + PSY.get_F_1imf(avr) * (V_th - 1.0)
    if PSY.get_limit_flag(avr) == 1
        factor *= PSY.get_Ke(avr) + PSY.get_Kd(avr) + (Ve > 0.0 ? Sx / Ve : zero(Sx))
    end
    return limits.min * factor, limits.max * factor
end

# Signal of the terminal current that goes to the input of the exciter
function _current_compounding(avr::PSY.REXS, device_states, inner_vars, dynamic_device)
    iszero(PSY.get_Xc(avr)) && return zero(inner_vars[Vf_var])
    I = _terminal_current(device_states, inner_vars, dynamic_device)
    return _clamp(PSY.get_Xc(avr) * _magnitude(I), -Inf, PSY.get_VC_max(avr))
end

# Signal of the rate feedback, by `feedback_flag`
_feedback_signal(avr::PSY.REXS, V_r, V_FE, Efd) =
    (V_r, V_FE, Efd)[PSY.get_feedback_flag(avr) + 1]

function _limit_input(avr::PSY.REXS, u)
    Vi_max = PSY.get_Vi_max(avr)
    return iszero(Vi_max) ? u : _clamp(u, -Vi_max, Vi_max)
end

function _exciter_rates(
    avr::PSY.REXS,
    states,
    V_error,
    V_th,
    device_states,
    inner_vars,
    dynamic_device,
)
    _, Vi, Vl1, Vl2, Vr, If, Vf, Ve, Vl3, Vw = states
    Ifd = inner_vars[Xad_Ifd_var]
    ω = device_states[first(get_input_port_ix(dynamic_device, PSY.REXS))]
    V_FE, Sx = _exciter_field_current(avr, Ve, Ifd)
    Efd =
        (PSY.get_speed_flag(avr) ? ω : one(ω)) *
        rectified_voltage(Ve, PSY.get_Kc(avr) * Ifd)
    Vr_lim = _scale_limits(avr, PSY.get_Vr_lim(avr), V_th, Ve, Sx)
    Vf_lim = _scale_limits(avr, PSY.get_Vf_lim(avr), V_th, Ve, Sx)

    V_r = _clamp(Vr, Vr_lim...)
    signal = _feedback_signal(avr, V_r, V_FE, Efd)
    y_3, dVl3 = lead_lag_mass_matrix(
        promote(signal, Vl3)...,
        1.0,
        PSY.get_T_f1(avr),
        PSY.get_T_f2(avr),
    )
    y_w, dVw = high_pass_mass_matrix(promote(y_3, Vw)..., PSY.get_Kf(avr), PSY.get_Tf(avr))

    # The regulator has no limits, only its input does
    u = _limit_input(avr, V_error - y_w)
    y_i, dVi =
        _limited_regulator(u, Vi, 0.0, PSY.get_K_vp(avr), PSY.get_K_vi(avr), (-Inf, Inf))
    y_1, dVl1 =
        lead_lag_mass_matrix(promote(y_i, Vl1)..., 1.0, PSY.get_Tc1(avr), PSY.get_Tb1(avr))
    y_2, dVl2 =
        lead_lag_mass_matrix(promote(y_1, Vl2)..., 1.0, PSY.get_Tc2(avr), PSY.get_Tb2(avr))
    _, dVr = low_pass_nonwindup_mass_matrix(y_2, Vr, 1.0, PSY.get_Ta(avr), Vr_lim...)
    y_f, dIf =
        _limited_regulator(
            V_r - PSY.get_Kh(avr) * V_FE,
            If,
            0.0,
            PSY.get_K_ip(avr),
            PSY.get_K_ii(avr),
            (-Inf, Inf),
        )
    V_f, dVf = low_pass_nonwindup_mass_matrix(y_f, Vf, 1.0, PSY.get_Tp(avr), Vf_lim...)
    V_x = _current_compounding(avr, device_states, inner_vars, dynamic_device)
    dVe = _nonwindup_rate(V_f + V_x - V_FE, Ve, 0.0, Inf, PSY.get_Te(avr))
    return (dVi, dVl1, dVl2, dVr, dIf, dVf, dVe, dVl3, dVw), Efd
end
