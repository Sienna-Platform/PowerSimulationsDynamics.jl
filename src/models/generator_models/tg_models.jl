##################################
###### Mass Matrix Entries #######
##################################

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::TG,
    global_index::Base.ImmutableDict{Symbol, Int64},
) where {TG <: PSY.TurbineGovernorDynamics}
    @debug "Using default mass matrix entries $TG"
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.HydroTurbineGov,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:x_g1], global_index[:x_g1]] = PSY.get_Tf(tg)
    mass_matrix[global_index[:x_g3], global_index[:x_g3]] = PSY.get_Tg(tg)
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.DEGOV,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:x_ecb1], global_index[:x_ecb1]] =
        PSY.get_T1(tg) * PSY.get_T2(tg)
    mass_matrix[global_index[:x_ecb2], global_index[:x_ecb2]] =
        _get_second_state_mass(PSY.get_T1(tg), PSY.get_T3(tg))
    mass_matrix[global_index[:x_act1], global_index[:x_act1]] =
        PSY.get_T5(tg) * PSY.get_T6(tg)
    mass_matrix[global_index[:x_act2], global_index[:x_act2]] =
        _get_second_state_mass(PSY.get_T5(tg), PSY.get_T6(tg), PSY.get_T4(tg))
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.DEGOV1,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:x_g1], global_index[:x_g1]] =
        PSY.get_T1(tg) * PSY.get_T2(tg)
    mass_matrix[global_index[:x_g2], global_index[:x_g2]] =
        _get_second_state_mass(PSY.get_T1(tg), PSY.get_T3(tg))
    mass_matrix[global_index[:x_g3], global_index[:x_g3]] = PSY.get_T5(tg) * PSY.get_T6(tg)
    mass_matrix[global_index[:x_g4], global_index[:x_g4]] =
        _get_second_state_mass(PSY.get_T5(tg), PSY.get_T6(tg), PSY.get_T4(tg))
    droop_flag = PSY.get_droop_flag(tg)
    if droop_flag == 1
        mass_matrix[global_index[:x_g6], global_index[:x_g6]] = PSY.get_Te(tg)
    end
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.PIDGOV,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:x_g1], global_index[:x_g1]] = PSY.get_T_reg(tg)
    mass_matrix[global_index[:x_g3], global_index[:x_g3]] = PSY.get_Ta(tg)
    mass_matrix[global_index[:x_g4], global_index[:x_g4]] = PSY.get_Ta(tg)
    mass_matrix[global_index[:x_g5], global_index[:x_g5]] = PSY.get_Ta(tg)
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.WPIDHY,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:x_g1], global_index[:x_g1]] = PSY.get_T_reg(tg)
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.IEEETurbineGov1,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:x_g1], global_index[:x_g1]] = PSY.get_T1(tg)
    mass_matrix[global_index[:x_g3], global_index[:x_g3]] = PSY.get_T4(tg)
    mass_matrix[global_index[:x_g4], global_index[:x_g4]] = PSY.get_T5(tg)
    mass_matrix[global_index[:x_g5], global_index[:x_g5]] = PSY.get_T6(tg)
    mass_matrix[global_index[:x_g6], global_index[:x_g6]] = PSY.get_T7(tg)
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.GeneralGovModel,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    _mass_matrix_general_governor!(mass_matrix, tg, global_index)
    for state in _get_lag_states(tg)
        mass_matrix[global_index[state], global_index[state]] = ACCELERATION_LIMIT_TIME
    end
    return
end

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::PSY.GGOV3,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    _mass_matrix_general_governor!(mass_matrix, tg, global_index)
    mass_matrix[global_index[:x_g10], global_index[:x_g10]] = ACCELERATION_LIMIT_TIME
    mass_matrix[global_index[:x_g11], global_index[:x_g11]] = PSY.get_Tbd(tg)
    return
end

function _mass_matrix_general_governor!(mass_matrix, tg, global_index)
    mass_matrix[global_index[:Pe], global_index[:Pe]] = PSY.get_Tpelec(tg)
    mass_matrix[global_index[:x_g1], global_index[:x_g1]] = PSY.get_Td_gov(tg)
    mass_matrix[global_index[:x_g4], global_index[:x_g4]] = PSY.get_Tb(tg)
    mass_matrix[global_index[:x_g5], global_index[:x_g5]] = PSY.get_Tf_load(tg)
    mass_matrix[global_index[:x_g8], global_index[:x_g8]] = PSY.get_Ta(tg)
    mass_matrix[global_index[:x_g9], global_index[:x_g9]] = PSY.get_Tsb(tg)
    return
end

##################################
##### Differential Equations #####
##################################

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGFixed, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Update inner vars
    P_ref = get_P_ref(device)
    inner_vars[τm_var] =
        P_ref * PSY.get_efficiency(PSY.get_turbine_governor_dynamics(device))

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGSimple, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Update inner vars
    P_ref = get_P_ref(device)
    ω_ref = get_ω_ref(device)

    local_ix = get_local_state_ix(device, PSY.TGSimple)

    internal_states = @view device_states[local_ix]
    τm = internal_states[1]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.TGSimple)
    ω = @view device_states[external_ix]

    tg = PSY.get_turbine_governor_dynamics(device)
    d_t = PSY.get_d_t(tg)
    Tm = PSY.get_Tm(tg)

    # Compute differential equation
    droop_τ = P_ref + d_t * (ω_ref - ω[1])
    output_ode[local_ix[1]] = (1.0 / Tm) * (droop_τ - τm)

    # Update Inner Vars
    inner_vars[τm_var] = τm
    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGTypeI, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    ω_ref = get_ω_ref(device)
    P_ref = get_P_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.TGTypeI)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1]
    x_g2 = internal_states[2]
    x_g3 = internal_states[3]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.TGTypeI)
    ω = @view device_states[external_ix]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    inv_R = PSY.get_R(tg) < eps() ? 0.0 : (1.0 / PSY.get_R(tg))
    Ts = PSY.get_Ts(tg)
    Tc = PSY.get_Tc(tg)
    T3 = PSY.get_T3(tg)
    T4 = PSY.get_T4(tg)
    T5 = PSY.get_T5(tg)
    V_min, V_max = PSY.get_valve_position_limits(tg)

    #Compute auxiliary parameters
    P_in_sat = clamp(P_ref + inv_R * (ω_ref - ω[1]), V_min, V_max)

    #Compute block derivatives
    _, dxg1_dt = low_pass(P_in_sat, x_g1, 1.0, Ts)
    y_ll, dxg2_dt = lead_lag(x_g1, x_g2, 1.0, T3, Tc)
    τ_m, dxg3_dt = lead_lag(y_ll, x_g3, 1.0, T4, T5)

    #Compute 3 States TG ODE:
    output_ode[local_ix[1]] = dxg1_dt
    output_ode[local_ix[2]] = dxg2_dt
    output_ode[local_ix[3]] = dxg3_dt

    #Update mechanical torque
    inner_vars[τm_var] = τ_m

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGTypeII, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    ω_ref = get_ω_ref(device)
    P_ref = get_P_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.TGTypeII)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    xg = internal_states[1]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.TGTypeII)
    ω = @view device_states[external_ix]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    inv_R = PSY.get_R(tg) < eps() ? 0.0 : (1.0 / PSY.get_R(tg))
    T1 = PSY.get_T1(tg)
    T2 = PSY.get_T2(tg)

    #Compute block derivatives
    y_ll1, dxg_dt = lead_lag(inv_R * (ω_ref - ω[1]), xg, 1.0, T1, T2)
    τ_m = y_ll1 + P_ref # Uses P_ref assuming that τ_m0 = P_ref in SS.

    #Compute 1 State TG ODE:
    output_ode[local_ix[1]] = dxg_dt

    #Update mechanical torque
    inner_vars[τm_var] = τ_m

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.SteamTurbineGov1, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain TG
    tg = PSY.get_turbine_governor_dynamics(device)
    #Obtain references
    P_ref = get_P_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, typeof(tg))

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1]
    x_g2 = internal_states[2]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, typeof(tg))
    ω = @view device_states[external_ix]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    inv_R = PSY.get_R(tg) < eps() ? 0.0 : (1.0 / PSY.get_R(tg))
    T1 = PSY.get_T1(tg)
    T2 = PSY.get_T2(tg)
    V_min, V_max = PSY.get_valve_position_limits(tg)
    T3 = PSY.get_T3(tg)
    D_T = PSY.get_D_T(tg)

    #Compute auxiliary parameters
    ref_in = inv_R * (P_ref - (ω[1] - 1.0))

    #Compute block derivatives
    x_g1_sat, dxg1_dt = low_pass_nonwindup(ref_in, x_g1, 1.0, T1, V_min, V_max)
    y_ll, dxg2_dt = lead_lag(x_g1_sat, x_g2, 1.0, T2, T3)
    P_m = y_ll - D_T * (ω[1] - 1.0)

    #Compute 2 State TG ODE:
    output_ode[local_ix[1]] = dxg1_dt
    output_ode[local_ix[2]] = dxg2_dt

    #Update mechanical torque
    inner_vars[τm_var] = P_m / ω[1]

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.GasTG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    P_ref = get_P_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.GasTG)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1]
    x_g2 = internal_states[2]
    x_g3 = internal_states[3]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.GasTG)
    ω = @view device_states[external_ix]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    inv_R = PSY.get_R(tg) < eps() ? 0.0 : (1.0 / PSY.get_R(tg))
    T1 = PSY.get_T1(tg)
    T2 = PSY.get_T2(tg)
    T3 = PSY.get_T3(tg)
    D_turb = PSY.get_D_turb(tg)
    AT = PSY.get_AT(tg)
    KT = PSY.get_Kt(tg)
    V_min, V_max = PSY.get_V_lim(tg)

    #Compute auxiliary parameters
    # The smaller of the speed control and the temperature control. They are equal in a unit that
    # starts at its limit, and then the derivative is the one of the temperature control.
    x_in = _clamp(AT + KT * (AT - x_g3), -Inf, P_ref - inv_R * (ω[1] - 1.0))

    #Compute block derivatives
    x_g1_sat, dxg1_dt = low_pass_nonwindup(x_in, x_g1, 1.0, T1, V_min, V_max)
    _, dxg2_dt = low_pass(x_g1_sat, x_g2, 1.0, T2)
    _, dxg3_dt = low_pass(x_g2, x_g3, 1.0, T3)

    #Compute output torque
    P_m = x_g2 - D_turb * (ω[1] - 1.0)

    #Compute 1 State TG ODE:
    output_ode[local_ix[1]] = dxg1_dt
    output_ode[local_ix[2]] = dxg2_dt
    output_ode[local_ix[3]] = dxg3_dt

    #Update mechanical torque
    inner_vars[τm_var] = P_m / ω[1]

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.HydroTurbineGov, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    P_ref = get_P_ref(device)
    ω_ref = get_ω_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.HydroTurbineGov)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1] # Filter
    x_g2 = internal_states[2] # PI State
    x_g3 = internal_states[3] # Gate
    x_g4 = internal_states[4] # Flow

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.HydroTurbineGov)
    ω = device_states[external_ix][1]
    Δω = ω - ω_ref

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    R = PSY.get_R_BIG(tg)
    r = PSY.get_R_SMALL(tg)
    Tr = PSY.get_Tr(tg)
    Tf = PSY.get_Tf(tg)
    Tg = PSY.get_Tg(tg)

    VELM = PSY.get_VELM(tg)
    G_min, G_max = PSY.get_gate_position_limits(tg)
    Tw = PSY.get_Tw(tg)
    At = PSY.get_At(tg)
    D_T = PSY.get_D_T(tg)
    q_nl = PSY.get_q_nl(tg)

    #Compute block derivatives
    c, dxg2_dt = pi_block_nonwindup(x_g1, x_g2, 1.0 / r, 1.0 / (r * Tr), G_min, G_max)
    P_in = P_ref - Δω - R * c
    _, dxg1_dt = low_pass_mass_matrix(P_in, x_g1, 1.0, Tf)
    _, dxg3_dt = low_pass_mass_matrix(c, x_g3, 1.0, Tg)
    h = (x_g4 / x_g3)^2

    #Compute 4 States TG ODE:
    output_ode[local_ix[1]] = dxg1_dt
    output_ode[local_ix[2]] = clamp(dxg2_dt, -VELM, VELM)
    output_ode[local_ix[3]] = dxg3_dt
    output_ode[local_ix[4]] = (1.0 - h) / Tw

    #Update mechanical torque
    inner_vars[τm_var] = ((x_g4 - q_nl) * h * At - D_T * Δω * x_g3) / ω[1]
    return
end

#Wrapper around h to handle delays of zero
function get_delayed_value(h, t, delay, state, index)
    if delay == 0
        return state
    else
        return h(nothing, t - delay; idxs = index)
    end
end
get_delayed_value(::RestHistory, t, delay, state, index) = state

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.DEGOV, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    P_ref = get_P_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.DEGOV)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_ecb1 = internal_states[1]
    x_ecb2 = internal_states[2]
    x_act1 = internal_states[3]
    x_act2 = internal_states[4]
    x_act3 = internal_states[5]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.DEGOV)
    ω = @view device_states[external_ix]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    T1 = PSY.get_T1(tg)
    T2 = PSY.get_T2(tg)
    T3 = PSY.get_T3(tg)
    K = PSY.get_K(tg)
    T4 = PSY.get_T4(tg)
    T5 = PSY.get_T5(tg)
    T6 = PSY.get_T6(tg)
    Td = PSY.get_Td(tg)

    #Compute block derivatives 
    Δω = ω[1] - 1.0
    y1, dx_ecb1, dx_ecb2 =
        lead_lag_2nd_mass_matrix(-1.0 * Δω, x_ecb1, x_ecb2, T1, T1 * T2, T3, 0.0)
    y2, dx_act1, dx_act2 =
        lead_lag_2nd_mass_matrix(y1, x_act1, x_act2, T5 + T6, T5 * T6, T4, 0.0)
    y3, dx_act3 = integrator_windup(y2, x_act3, K, 1.0, -Inf, Inf)
    P_m = y3 * (ω[1])
    delayed_x_act3 = get_delayed_value(h, t, Td, x_act3, get_global_index(device)[:x_act3])
    P_m = delayed_x_act3 * (ω[1])

    #Compute 1 State TG ODE:
    output_ode[local_ix[1]] = dx_ecb1
    output_ode[local_ix[2]] = dx_ecb2
    output_ode[local_ix[3]] = dx_act1
    output_ode[local_ix[4]] = dx_act2
    output_ode[local_ix[5]] = dx_act3

    #Update mechanical torque
    inner_vars[τm_var] = P_m / ω[1]

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.DEGOV1, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    P_ref = get_P_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.DEGOV1)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1] # Electric Control Box 1
    x_g2 = internal_states[2] # Electric Control Box 2
    x_g3 = internal_states[3] # Actuator 1
    x_g4 = internal_states[4] # Actuator 2
    x_g5 = internal_states[5] # Actuator 3

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    droop_flag = PSY.get_droop_flag(tg)
    if droop_flag == 0
        feedback = x_g5
    else
        feedback = internal_states[6] # Low-Pass Power
    end
    T1 = PSY.get_T1(tg)
    T2 = PSY.get_T2(tg)
    T3 = PSY.get_T3(tg)
    K = PSY.get_K(tg)
    T4 = PSY.get_T4(tg)
    T5 = PSY.get_T5(tg)
    T6 = PSY.get_T6(tg)
    Td = PSY.get_Td(tg)
    Te = PSY.get_Te(tg)

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.DEGOV1)
    ω = @view device_states[external_ix]

    #Get Parameters
    T1 = PSY.get_T1(tg)
    T2 = PSY.get_T2(tg)
    T3 = PSY.get_T3(tg)
    K = PSY.get_K(tg)
    T4 = PSY.get_T4(tg)
    T5 = PSY.get_T5(tg)
    T6 = PSY.get_T6(tg)
    Td = PSY.get_Td(tg)
    R = PSY.get_R(tg)
    Te = PSY.get_Te(tg)

    #Compute block derivatives 
    ll_in = P_ref - (ω[1] - 1.0) - feedback * R
    y1, dx_g1, dx_g2 =
        lead_lag_2nd_mass_matrix(ll_in, x_g1, x_g2, T1, T1 * T2, T3, 0.0)
    y2, dx_g3, dx_g4 = lead_lag_2nd_mass_matrix(y1, x_g3, x_g4, T5 + T6, T5 * T6, T4, 0.0)
    _, dx_g5 = integrator_windup(y2, x_g5, K, 1.0, -Inf, Inf)
    delayed_x_g5 = get_delayed_value(h, t, Td, x_g5, get_global_index(device)[:x_g5])
    P_m = delayed_x_g5 * (ω[1])

    #Compute 5 (or 6) State TG ODE:
    output_ode[local_ix[1]] = dx_g1
    output_ode[local_ix[2]] = dx_g2
    output_ode[local_ix[3]] = dx_g3
    output_ode[local_ix[4]] = dx_g4
    output_ode[local_ix[5]] = dx_g5

    if droop_flag == 1
        # Read Inner Vars
        P_e = inner_vars[Pe_var]
        _, dx_g6 = low_pass_mass_matrix(P_e, feedback, 1.0, Te)
        output_ode[local_ix[6]] = dx_g6
    end

    #Update mechanical torque
    inner_vars[τm_var] = P_m / ω[1]

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.WPIDHY, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    P_ref = get_P_ref(device)
    ω_ref = get_ω_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.WPIDHY)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1] # Filter Input
    x_g2 = internal_states[2] # PI Block
    x_g3 = internal_states[3] # Regulator After PID Block
    x_g4 = internal_states[4] # Derivative (High Pass) Block
    x_g5 = internal_states[5] # Second Regulator Block
    x_g6 = internal_states[6] # Gate State
    x_g7 = internal_states[7] # Water Inertia State

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.WPIDHY)
    ω = @view device_states[external_ix]
    Δω = ω[1] - ω_ref

    # Read Inner Vars
    P_e = inner_vars[Pe_var]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    T_reg = PSY.get_T_reg(tg)
    reg = PSY.get_reg(tg)
    Kp = PSY.get_Kp(tg)
    Ki = PSY.get_Ki(tg)
    Kd = PSY.get_Kd(tg)#Kd>0
    Ta = PSY.get_Ta(tg)
    Tb = PSY.get_Tb(tg)
    V_min, V_max = PSY.get_V_lim(tg)
    G_min, G_max = PSY.get_G_lim(tg)
    P_min, P_max = PSY.get_P_lim(tg)
    Tw = PSY.get_Tw(tg)
    D = PSY.get_D(tg)
    gate_openings = PSY.get_gate_openings(tg)
    power_gate_openings = PSY.get_power_gate_openings(tg)

    #Compute controller parameters for equivalent TF
    Kp_prime = (-Ta * Ki) + Kp
    Kd_prime = (Ta^2 * Ki) - (Ta * Kp) + Kd
    Ki_prime = Ki

    x_in = P_e - P_ref
    #Compute block derivatives
    _, dxg1_dt = low_pass_mass_matrix(x_in, x_g1, reg, T_reg)
    pid_input = x_g1 - Δω
    pi_out, dxg2_dt = pi_block(pid_input, x_g2, Kp_prime, Ki_prime)
    pd_out, dxg4_dt = high_pass(pid_input, x_g4, Kd_prime, Ta)
    pid_out = pi_out + pd_out
    _, dxg3_dt = low_pass(pid_out, x_g3, 1.0, Ta)
    _, dxg5_dt = low_pass(x_g3, x_g5, 1.0, Tb)

    #Set clamping for G_vel.
    G_vel_sat = clamp(x_g5, V_min, V_max)

    # Compute integrator
    xg6_sat, dxg6_dt = integrator_windup(G_vel_sat, x_g6, 1.0, 1.0, G_min, G_max)

    power_at_gate =
        three_level_gate_to_power_map(xg6_sat, gate_openings, power_gate_openings)

    # Compute Lead-Lag Block
    ll_out, dxg7_dt = lead_lag(power_at_gate, x_g7, 1.0, -Tw, Tw / 2.0)
    Power_sat = clamp(ll_out, P_min, P_max)

    #Compute output torque
    P_m = Power_sat - D * Δω

    #Compute 1 State TG ODE:
    output_ode[local_ix[1]] = dxg1_dt
    output_ode[local_ix[2]] = dxg2_dt
    output_ode[local_ix[3]] = dxg3_dt
    output_ode[local_ix[4]] = dxg4_dt
    output_ode[local_ix[5]] = dxg5_dt
    output_ode[local_ix[6]] = dxg6_dt
    output_ode[local_ix[7]] = dxg7_dt

    #Update mechanical torque
    inner_vars[τm_var] = P_m / ω[1]

    return
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.PIDGOV, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Obtain references
    P_ref = get_P_ref(device)
    ω_ref = get_ω_ref(device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(device, PSY.PIDGOV)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    x_g1 = internal_states[1] # Filter Input
    x_g2 = internal_states[2] # PI Block
    x_g3 = internal_states[3] # Regulator After PI Block
    x_g4 = internal_states[4] # Derivative (High Pass) Block
    x_g5 = internal_states[5] # Second Regulator Block
    x_g6 = internal_states[6] # Gate State
    x_g7 = internal_states[7] # Water Inertia State

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(device, PSY.PIDGOV)
    ω = @view device_states[external_ix]
    Δω = ω[1] - ω_ref

    # Read Inner Vars
    P_e = inner_vars[Pe_var]

    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(device)
    feedback_flag = PSY.get_feedback_flag(tg)
    Rperm = PSY.get_Rperm(tg)
    T_reg = PSY.get_T_reg(tg)
    Kp = PSY.get_Kp(tg)
    Ki = PSY.get_Ki(tg)
    Kd = PSY.get_Kd(tg)
    Ta = PSY.get_Ta(tg)
    Tb = PSY.get_Tb(tg)
    D_turb = PSY.get_D_turb(tg)
    gate_openings = PSY.get_gate_openings(tg)
    power_gate_openings = PSY.get_power_gate_openings(tg)
    G_min, G_max = PSY.get_G_lim(tg)
    A_tw = PSY.get_A_tw(tg)
    Tw = PSY.get_Tw(tg)
    V_min, V_max = PSY.get_V_lim(tg)

    #Compute auxiliary parameters
    if feedback_flag == 0
        x_in = P_ref - P_e
    else
        x_in = P_ref - x_g6
    end

    #Compute block derivatives
    _, dxg1_dt = low_pass_mass_matrix(x_in, x_g1, Rperm, T_reg)
    pid_input = x_g1 - Δω
    pi_out, dxg2_dt = pi_block(pid_input, x_g2, Kp, Ki)
    _, dxg3_dt = low_pass_mass_matrix(pi_out, x_g3, 1.0, Ta)
    pd_out, dxg4_dt = high_pass_mass_matrix(pid_input, x_g4, Kd, Ta)
    _, dxg5_dt = low_pass_mass_matrix(x_g3 + pd_out, x_g5, 1.0, Ta)

    # Compute integrator
    integrator_input = (1.0 / Tb) * (x_g5 - x_g6)
    integrator_input_sat = clamp(integrator_input, V_min, V_max)
    xg6_sat, dxg6_dt =
        integrator_nonwindup(integrator_input_sat, x_g6, 1.0, 1.0, G_min, G_max)

    power_at_gate =
        three_level_gate_to_power_map(xg6_sat, gate_openings, power_gate_openings)

    # Compute Lead-Lag Block
    Tz = A_tw * Tw
    ll_out, dxg7_dt = lead_lag(power_at_gate, x_g7, 1.0, -Tz, Tz / 2.0)

    #Compute output torque
    P_m = ll_out - D_turb * Δω

    #Compute 1 State TG ODE:
    output_ode[local_ix[1]] = dxg1_dt
    output_ode[local_ix[2]] = dxg2_dt
    output_ode[local_ix[3]] = dxg3_dt
    output_ode[local_ix[4]] = dxg4_dt
    output_ode[local_ix[5]] = dxg5_dt
    output_ode[local_ix[6]] = dxg6_dt
    output_ode[local_ix[7]] = dxg7_dt

    #Update mechanical torque
    inner_vars[τm_var] = P_m / ω[1]

    return
end

# Equations as in OpenIPSL (BSD-3), Electrical/Controls/PSSE/TG/IEEEG1.mo
function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.IEEETurbineGov1, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    P_ref = get_P_ref(device)
    tg = PSY.get_turbine_governor_dynamics(device)
    local_ix = get_local_state_ix(device, PSY.IEEETurbineGov1)
    x_g1, x_g2, x_g3, x_g4, x_g5, x_g6 = @view device_states[local_ix]
    ω = device_states[first(get_input_port_ix(device, PSY.IEEETurbineGov1))]

    K = PSY.get_K(tg)
    P_min, P_max = PSY.get_valve_position_limits(tg)

    # Speed governor, and valve with limits on its rate and on its position
    y, dx_g1 = lead_lag_mass_matrix(ω - 1.0, x_g1, K, PSY.get_T2(tg), PSY.get_T1(tg))
    rate = clamp((P_ref - y - x_g2) / PSY.get_T3(tg), PSY.get_U_c(tg), PSY.get_U0(tg))
    valve, dx_g2 = integrator_nonwindup(rate, x_g2, 1.0, 1.0, P_min, P_max)

    # Turbine stages
    _, dx_g3 = low_pass_mass_matrix(valve, x_g3, 1.0, PSY.get_T4(tg))
    _, dx_g4 = low_pass_mass_matrix(x_g3, x_g4, 1.0, PSY.get_T5(tg))
    _, dx_g5 = low_pass_mass_matrix(x_g4, x_g5, 1.0, PSY.get_T6(tg))
    _, dx_g6 = low_pass_mass_matrix(x_g5, x_g6, 1.0, PSY.get_T7(tg))

    output_ode[local_ix] .= (dx_g1, dx_g2, dx_g3, dx_g4, dx_g5, dx_g6)

    #Update mechanical torque
    inner_vars[τm_var] = _turbine_power(tg, x_g3, x_g4, x_g5, x_g6) / ω
    return
end

# Mechanical power of the unit on the high pressure shaft
_turbine_power(tg::PSY.IEEETurbineGov1, x_g3, x_g4, x_g5, x_g6) =
    PSY.get_K1(tg) * x_g3 +
    PSY.get_K3(tg) * x_g4 +
    PSY.get_K5(tg) * x_g5 +
    PSY.get_K7(tg) * x_g6

# Equations as in OpenIPSL (BSD-3), Electrical/Controls/PSSE/TG/GGOV1.mo and BaseClasses/GGOV1
function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.GeneralGovModel, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    P_ref = get_P_ref(device)
    tg = PSY.get_turbine_governor_dynamics(device)
    local_ix = get_local_state_ix(device, PSY.GeneralGovModel)
    Pe, x_g1, x_g2, x_g3, x_g4, x_g5, x_g6, x_g7, x_g8, x_g9 =
        LocalStates(device_states, local_ix)
    ω = device_states[first(get_input_port_ix(device, PSY.GeneralGovModel))]
    Δω = ω - 1.0
    V_min, V_max = PSY.get_valve_position_limits(tg)

    # The governor is in per unit of the turbine rating
    base_ratio = _turbine_base_ratio(tg, PSY.get_base_power(device))
    _, dPe = low_pass_mass_matrix(
        base_ratio * inner_vars[Pe_var],
        Pe,
        1.0,
        PSY.get_Tpelec(tg),
    )

    fsr, speed_error, load_error, dx_g1 =
        _select_fuel(tg, P_ref, ω, Pe, x_g1, x_g2, x_g3, x_g5, x_g6, x_g7)
    # Acceleration limiter. While it acts, `x_g10` rises by `Ka (A_set - a)` per second. It does not
    # act at rest, so the search for the steady state and the linear model leave it out
    Ta = PSY.get_Ta(tg)
    _, dx_g8 = low_pass_mass_matrix(Δω, x_g8, 1.0, Ta)
    if _has_acceleration_limiter(tg)
        lag_ix = _get_lag_index(device)
        x_g10 = device_states[lag_ix]
        if t > REST_TIME
            rate = PSY.get_Ka(tg) * (PSY.get_A_set(tg) - dx_g8 / Ta)
            fsr = _clamp(fsr, -Inf, x_g10 + ACCELERATION_LIMIT_TIME * rate)
        end
        output_ode[lag_ix] = fsr - x_g10
    end

    # Both integrators follow the selected fuel signal, inside the limits of the valve
    fsr = clamp(fsr, V_min, V_max)
    dx_g2 = _tracking_rate(
        fsr,
        speed_error,
        x_g2,
        PSY.get_Kp_gov(tg),
        PSY.get_Ki_gov(tg),
        V_min,
        V_max,
    )
    dx_g6 = _tracking_rate(
        fsr,
        load_error,
        x_g6,
        PSY.get_Kp_load(tg),
        PSY.get_Ki_load(tg),
        V_min,
        V_max,
    )

    # Valve
    dx_g3 = clamp((fsr - x_g3) / PSY.get_T_act(tg), PSY.get_R_close(tg), PSY.get_R_open(tg))

    # Exhaust temperature
    Dm = PSY.get_Dm(tg)
    fuel = _fuel_flow(tg, x_g3, ω)
    # A solver can try a negative speed, which has no real power
    heat = Dm < 0.0 ? fuel * abs(ω)^Dm : fuel
    y_t, dx_g9 =
        lead_lag_mass_matrix(heat, x_g9, 1.0, PSY.get_Tsa(tg), PSY.get_Tsb(tg))
    _, dx_g5 = low_pass_mass_matrix(y_t, x_g5, 1.0, PSY.get_Tf_load(tg))

    # Turbine, with the fuel of the time t - T_eng
    T_eng = PSY.get_T_eng(tg)
    index = get_global_index(device)
    delayed_valve = get_delayed_value(h, t, T_eng, x_g3, index[:x_g3])
    delayed_ω = get_delayed_value(h, t, T_eng, ω, index[:ω])
    P_m, dx_g4 = _turbine_power(tg, delayed_valve, delayed_ω, x_g4, ω)

    # The supervisory control needs Ki_mw > 0, which the initialization refuses
    dx_g7 = zero(x_g7)

    LocalStates(output_ode, local_ix) .=
        (dPe, dx_g1, dx_g2, dx_g3, dx_g4, dx_g5, dx_g6, dx_g7, dx_g8, dx_g9)

    #Update mechanical torque
    inner_vars[τm_var] = P_m / (base_ratio * ω)
    return
end

# Power base of the machine over the rating of the turbine, both in MW
_turbine_base_ratio(tg::Union{GeneralGovernor, HydroGovernor}, base_power::Float64) =
    PSY.get_T_rate(tg) > 0.0 ? base_power / PSY.get_T_rate(tg) : 1.0

# The initialization refuses the other values of Rselect
function _droop_signal(tg::GeneralGovernor, Pe, valve)
    Rselect = PSY.get_Rselect(tg)
    Rselect == 1 && return Pe
    Rselect == -1 && return valve
    return zero(Pe)
end

# Smaller signal of the speed control and the load limiter, their errors, and the rate of `x_g1`
function _select_fuel(
    tg::GeneralGovernor,
    P_ref,
    ω,
    Pe,
    x_g1,
    x_g2,
    x_g3,
    x_g5,
    x_g6,
    x_g7,
)
    db = PSY.get_db(tg)
    e_min, e_max = PSY.get_speed_error_signal(tg)
    droop = PSY.get_R(tg) * _droop_signal(tg, Pe, x_g3)
    speed_error =
        clamp(deadband_function(P_ref + x_g7 - (ω - 1.0) - droop, -db, db), e_min, e_max)
    y_d, dx_g1 = high_pass_mass_matrix(
        speed_error,
        x_g1,
        PSY.get_Kd_gov(tg),
        PSY.get_Td_gov(tg),
    )
    fsr_speed = PSY.get_Kp_gov(tg) * speed_error + y_d + x_g2
    load_error = _load_limit(tg) - x_g5
    fsr_load = min(PSY.get_Kp_load(tg) * load_error + x_g6, 1.0)
    return _clamp(fsr_speed, -Inf, fsr_load), speed_error, load_error, dx_g1
end

# Fuel flow at the load limit
_load_limit(tg::GeneralGovernor) =
    PSY.get_Ld_ref(tg) / PSY.get_K_turb(tg) + PSY.get_Wf_nl(tg)

_fuel_flow(tg::GeneralGovernor, valve, ω) =
    PSY.get_fuel_flag(tg) == 1 ? valve * ω : valve

# Rate of the integrator of a PI control that follows the selected signal `fsr`
_tracking_rate(fsr, error, x, Kp, Ki, V_min, V_max) =
    if Kp > 0.0
        Ki / Kp * (fsr - x)
    else
        last(integrator_nonwindup(promote(error, x)..., Ki, 1.0, V_min, V_max))
    end

# Mechanical power on the turbine rating, and rate of the lead-lag state `x_g4`
function _turbine_power(tg::PSY.GeneralGovModel, delayed_valve, delayed_ω, x_g4, ω)
    fuel = _fuel_flow(tg, delayed_valve, delayed_ω)
    # The delayed values are not dual numbers, and the state can be one
    u, x = promote(PSY.get_K_turb(tg) * (fuel - PSY.get_Wf_nl(tg)), x_g4)
    y, dx_g4 = lead_lag_mass_matrix(u, x, 1.0, PSY.get_Tc(tg), PSY.get_Tb(tg))
    return y - max(PSY.get_Dm(tg), 0.0) * (ω - 1.0), dx_g4
end

# Without a gain or a setpoint there is no limiter
_has_acceleration_limiter(::PSY.DynamicInjection) = false
_has_acceleration_limiter(generator::PSY.DynamicGenerator) =
    _has_acceleration_limiter(PSY.get_turbine_governor_dynamics(generator))
_has_acceleration_limiter(::PSY.TurbineGovernorDynamics) = false
_has_acceleration_limiter(tg::GeneralGovernor) =
    PSY.get_Ka(tg) > 0.0 && PSY.get_A_set(tg) > 0.0

# `x_g10` is the lag of the fuel signal, after the states of the data
_get_lag_states(generator::PSY.DynamicGenerator) =
    _get_lag_states(PSY.get_turbine_governor_dynamics(generator))
_get_lag_states(::PSY.TurbineGovernorDynamics) = ()
_get_lag_states(tg::PSY.GeneralGovModel) = _has_acceleration_limiter(tg) ? (:x_g10,) : ()

# Speed deviation that the governor sees
function _filtered_speed(tg::PSY.GGOV3, Δω)
    inside = _clamp(Δω, PSY.get_speed_band(tg)...)
    return _clamp(Δω - (1.0 - PSY.get_band_gain(tg)) * inside, _get_speed_limits(tg)...)
end

# Two limits of zero are no limits
function _get_speed_limits(tg::PSY.GGOV3)
    low, high = PSY.get_speed_lim(tg)
    return iszero(low) && iszero(high) ? (-Inf, Inf) : (low, high)
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.GGOV3, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(device)
    local_ix = get_local_state_ix(device, PSY.GGOV3)
    Pe, x_g1, x_g2, x_g3, x_g4, x_g5, x_g6, x_g7, x_g8, x_g9, x_g10, x_g11 =
        LocalStates(device_states, local_ix)
    ω = device_states[first(get_input_port_ix(device, PSY.GGOV3))]
    Δω = _filtered_speed(tg, ω - 1.0)
    V_min, V_max = PSY.get_valve_position_limits(tg)
    base_ratio = _turbine_base_ratio(tg, PSY.get_base_power(device))
    dPe = base_ratio * inner_vars[Pe_var] - Pe

    # Smallest of the three fuel signals
    fsr, speed_error, load_error, dx_g1 = _select_fuel(
        tg,
        get_P_ref(device),
        1.0 + Δω,
        Pe,
        x_g1,
        x_g2,
        x_g3,
        x_g5,
        x_g6,
        x_g7,
    )
    dx_g8 = Δω - x_g8
    if _has_acceleration_limiter(tg) && t > REST_TIME
        rate = PSY.get_Ka(tg) * (PSY.get_A_set(tg) - dx_g8 / PSY.get_Ta(tg))
        fsr = _clamp(fsr, -Inf, x_g10 + ACCELERATION_LIMIT_TIME * rate)
    end
    dx_g10 = fsr - x_g10
    fsr = _clamp(fsr, V_min, V_max)
    dx_g2, dx_g6 = map((
        (speed_error, x_g2, PSY.get_Kp_gov(tg), PSY.get_Ki_gov(tg)),
        (load_error, x_g6, PSY.get_Kp_load(tg), PSY.get_Ki_load(tg)),
    )) do (error, x, Kp, Ki)
        _tracking_rate(fsr, error, x, Kp, Ki, V_min, V_max)
    end
    # The supervisory control brings the power back to `P_mw_set`
    limit = 1.1 * PSY.get_R(tg)
    rate_mw = PSY.get_Ki_mw(tg) * (PSY.get_P_mw_set(tg) - Pe)
    dx_g7 = _nonwindup_rate(rate_mw, x_g7, -limit, limit, 1.0)
    dx_g3 =
        _clamp((fsr - x_g3) / PSY.get_T_act(tg), PSY.get_R_close(tg), PSY.get_R_open(tg))

    # Exhaust temperature. A solver can try a negative speed, which has no real power
    Dm = PSY.get_Dm(tg)
    fuel = _fuel_flow(tg, x_g3, ω)
    heat = Dm < 0.0 ? fuel * abs(ω)^Dm : fuel
    y_t, dx_g9 = lead_lag_mass_matrix(
        promote(heat, x_g9)...,
        1.0,
        PSY.get_Tsa(tg),
        PSY.get_Tsb(tg),
    )
    dx_g5 = y_t - x_g5

    P_m, dx_g11, dx_g4 = _turbine_power(tg, x_g3, x_g4, x_g11, ω)
    LocalStates(output_ode, local_ix) .= (
        dPe,
        dx_g1,
        dx_g2,
        dx_g3,
        dx_g4,
        dx_g5,
        dx_g6,
        dx_g7,
        dx_g8,
        dx_g9,
        dx_g10,
        dx_g11,
    )
    inner_vars[τm_var] = P_m / (base_ratio * ω)
    return
end

# Mechanical power on the turbine rating, and the rates of the two lead-lags
function _turbine_power(tg::PSY.GGOV3, x_g3, x_g4, x_g11, ω)
    fuel = _fuel_flow(tg, x_g3, ω) - PSY.get_Wf_nl(tg)
    y, dx_g11 = lead_lag_mass_matrix(
        promote(fuel, x_g11)...,
        1.0,
        PSY.get_Tcd(tg),
        PSY.get_Tbd(tg),
    )
    P, dx_g4 = lead_lag_mass_matrix(
        promote(PSY.get_K_turb(tg) * y, x_g4)...,
        1.0,
        PSY.get_Tc(tg),
        PSY.get_Tb(tg),
    )
    return P - max(PSY.get_Dm(tg), 0.0) * (ω - 1.0), dx_g11, dx_g4
end

# The first three states of the hydro governors are those of the servo and of the turbine
_control_time_constants(tg::PSY.HYG3) = (
    PSY.get_Tt(tg),
    PSY.get_Td(tg),
    1.0,
    PSY.get_Tf(tg),
    # Only the double derivative control has these two states
    PSY.get_Tf(tg),
    PSY.get_Tf(tg),
)
_control_time_constants(tg::PSY.HYGOV4) = (PSY.get_Tr(tg),)
_control_time_constants(tg::PSY.HYGOVR) = (
    PSY.get_Tt(tg),
    PSY.get_Td(tg),
    1.0,
    PSY.get_T2(tg),
    PSY.get_T4(tg),
    PSY.get_T6(tg),
    PSY.get_T8(tg),
)

function mass_matrix_tg_entries!(
    mass_matrix,
    tg::HydroGovernor,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    constants = (PSY.get_Tp(tg), 1.0, PSY.get_Tw(tg), _control_time_constants(tg)...)
    for (state, T) in zip(PSY.get_states(tg), constants)
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

_get_servo_gain(tg::Union{PSY.HYG3, PSY.HYGOVR}) = PSY.get_Kg(tg)
_get_servo_gain(tg::PSY.HYGOV4) = 1.0 / PSY.get_Tg(tg)

# Power at a gate, from the line through (0, 0), the points of the data and (1, 1). It goes on after the last point.
function _get_gate_power(points::Vector{IS.XY_COORDS}, gate)
    a = b = (x = 0.0, y = 0.0)
    for point in points
        iszero(point.x) && iszero(point.y) && continue
        a, b = b, point
        b.x > gate && break
    end
    if b.x <= gate && b.x < 1.0
        a, b = b, (x = 1.0, y = max(1.0, b.y))
    end
    return a.y + (b.y - a.y) / (b.x - a.x) * (gate - a.x)
end

# Head and mechanical power of the turbine, per unit of its rating
function _hydro_power(tg::HydroGovernor, x_gate, x_flow, Δω)
    gate = _clamp(x_gate, PSY.get_G_lim(tg)...)
    # A closed gate would give an infinite head
    head = (x_flow / max(_get_gate_power(PSY.get_gate_curve(tg), gate), 1e-3))^2
    power = PSY.get_At(tg) * head * (x_flow - PSY.get_q_nl(tg))
    return head, power - PSY.get_D_turb(tg) * Δω * gate
end

# Input of the servo and derivatives of the control states, times their time constants
function _hydro_control(tg::PSY.HYG3, states, gate, P_ref, Δω, Pe)
    x_pe, x_in, x_i, x_d = states
    d_gain = iszero(PSY.get_K1(tg)) ? 0.0 : PSY.get_K1(tg) / PSY.get_Tf(tg)
    if PSY.get_PID_Flag(tg)
        command = PSY.get_K2(tg) * x_in + x_i + d_gain * (x_in - x_d)
        error = P_ref - Δω - PSY.get_R_gate(tg) * command - PSY.get_R_elec(tg) * x_pe
        return command - gate, (Pe - x_pe, error - x_in, PSY.get_Ki(tg) * x_in, x_in - x_d)
    end
    dd_gain = iszero(PSY.get_K2(tg)) ? 0.0 : PSY.get_K2(tg) / PSY.get_Tf(tg)^2
    high = x_in - states[5]
    derivatives = d_gain * (x_in - x_d) + dd_gain * (high - states[6])
    error =
        P_ref - x_in - derivatives - PSY.get_R_gate(tg) * x_i - PSY.get_R_elec(tg) * x_pe
    return x_i - gate,
    (Pe - x_pe, Δω - x_in, PSY.get_Ki(tg) * error, x_in - x_d, high, high - states[6])
end

function _hydro_control(tg::PSY.HYGOV4, states, gate, P_ref, Δω, Pe)
    high = gate - states[1]
    return P_ref - Δω - PSY.get_R_perm(tg) * gate - PSY.get_R_temp(tg) * high, (high,)
end

function _hydro_control(tg::PSY.HYGOVR, states, gate, P_ref, Δω, Pe)
    x_pe, x_in, x_i = states
    y1, d1 = lead_lag_mass_matrix(x_in, states[4], 1.0, PSY.get_T1(tg), PSY.get_T2(tg))
    y2, d2 = lead_lag_mass_matrix(y1, states[5], 1.0, PSY.get_T3(tg), PSY.get_T4(tg))
    y3, d3 = lead_lag_mass_matrix(y2, states[6], 1.0, PSY.get_T5(tg), PSY.get_T6(tg))
    y4, d4 = lead_lag_mass_matrix(y3, states[7], 1.0, PSY.get_T7(tg), PSY.get_T8(tg))
    command = _clamp(x_i, PSY.get_P_lim(tg)...)
    droop = PSY.get_R(tg) * (PSY.get_Tt(tg) > 0.0 ? x_pe : command)
    rate = _nonwindup_rate(
        PSY.get_Ki(tg) * (P_ref - y4 - droop),
        x_i,
        PSY.get_P_lim(tg)...,
        1.0,
    )
    return command - gate, (Pe - x_pe, Δω - x_in, rate, d1, d2, d3, d4)
end

function mdl_tg_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: HydroGovernor,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(device)
    local_ix = get_local_state_ix(device, TG)
    x_servo, x_gate, x_flow = @view device_states[local_ix]
    control_states = @view device_states[local_ix[4:end]]
    ω = device_states[first(get_input_port_ix(device, TG))]
    Δω = ω - get_ω_ref(device)
    ratio = _turbine_base_ratio(tg, PSY.get_base_power(device))
    gate = _clamp(x_gate, PSY.get_G_lim(tg)...)

    input, rates = _hydro_control(
        tg,
        control_states,
        gate,
        get_P_ref(device),
        deadband_function(Δω, -PSY.get_db(tg), PSY.get_db(tg)),
        ratio * inner_vars[Pe_var],
    )
    speed, dx_servo =
        low_pass_nonwindup_mass_matrix(
            input,
            x_servo,
            _get_servo_gain(tg),
            PSY.get_Tp(tg),
            PSY.get_V_lim(tg)...,
        )
    head, power = _hydro_power(tg, x_gate, x_flow, Δω)

    output_ode[local_ix[1]] = dx_servo
    output_ode[local_ix[2]] = _nonwindup_rate(speed, x_gate, PSY.get_G_lim(tg)..., 1.0)
    output_ode[local_ix[3]] = PSY.get_h0(tg) - head
    for (ix, rate) in enumerate(rates)
        output_ode[local_ix[3 + ix]] = rate
    end
    inner_vars[τm_var] = power / (ratio * ω)
    return
end
