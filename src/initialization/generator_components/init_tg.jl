function initialize_tg!(
    device_states,
    ::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGFixed, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    τm0 = inner_vars[τm_var]
    eff = PSY.get_efficiency(tg)
    P_ref = τm0 / eff
    PSY.set_P_ref!(tg, P_ref)
    #Update Control Refs
    set_P_ref(dynamic_device, P_ref)
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGSimple, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    #Set Parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)

    PSY.set_P_ref!(tg, τm0)
    set_P_ref(dynamic_device, τm0)
    tg_ix = get_local_state_ix(dynamic_device, PSY.TGSimple)
    tg_states = @view device_states[tg_ix]
    tg_states[1] = τm0
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGTypeI, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    #Get Parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    inv_R = PSY.get_R(tg) < eps() ? 0.0 : (1.0 / PSY.get_R(tg))
    Tc = PSY.get_Tc(tg)
    T3 = PSY.get_T3(tg)
    T4 = PSY.get_T4(tg)
    T5 = PSY.get_T5(tg)
    V_min, V_max = PSY.get_valve_position_limits(tg)

    #Get References
    ω_ref = get_ω_ref(dynamic_device)
    ω0 = 1.0
    P_ref = τm0 - inv_R * (ω_ref - ω0)
    x_g1 = τm0
    x_g2 = (1.0 - T3 / Tc) * τm0
    x_g3 = (1.0 - T4 / T5) * τm0
    #Update Control Refs
    PSY.set_P_ref!(tg, P_ref)
    set_P_ref(dynamic_device, P_ref)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, PSY.TGTypeI)
    tg_states = @view device_states[tg_ix]
    check_start_limits(dynamic_device, "x_g1", x_g1, (V_min, V_max))
    tg_states[1] = x_g1
    tg_states[2] = x_g2
    tg_states[3] = x_g3
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.TGTypeII, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    #Get parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)

    #Update Control Refs
    PSY.set_P_ref!(tg, τm0)
    set_P_ref(dynamic_device, τm0)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, PSY.TGTypeII)
    tg_states = @view device_states[tg_ix]
    tg_states[1] = 0.0
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.GasTG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    #Get parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    AT = PSY.get_AT(tg)
    V_min, V_max = PSY.get_V_lim(tg)
    # At rest x_g1 is the mechanical torque, and the temperature limit holds it at AT
    check_start_limits(dynamic_device, "x_g1", τm0, (V_min, V_max))
    check_start_limits(dynamic_device, "temperature limit AT", τm0, (-Inf, AT))

    #Update Control Refs
    PSY.set_P_ref!(tg, τm0)
    set_P_ref(dynamic_device, τm0)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = τm0
    tg_states[2] = τm0
    tg_states[3] = τm0
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.DEGOV, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    PSY.set_P_ref!(tg, τm0)
    set_P_ref(dynamic_device, τm0)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = 0.0
    tg_states[2] = 0.0
    tg_states[3] = 0.0
    tg_states[4] = 0.0
    tg_states[5] = τm0
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.DEGOV1, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    droop_flag = PSY.get_droop_flag(tg)
    R = PSY.get_R(tg)
    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    P0, _ = get_model_power(op, static)
    if droop_flag == 0
        PSY.set_P_ref!(tg, τm0 * R)
        set_P_ref(dynamic_device, τm0 * R)
    else
        PSY.set_P_ref!(tg, P0 * R)
        set_P_ref(dynamic_device, P0 * R)
    end
    #Update states    
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = 0.0
    tg_states[2] = 0.0
    tg_states[3] = 0.0
    tg_states[4] = 0.0
    tg_states[5] = τm0
    if droop_flag == 1
        tg_states[6] = P0
    end
    return
end

function initialize_tg!(
    device_states,
    ::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.SteamTurbineGov1, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    #Get parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    T2 = PSY.get_T2(tg)
    T3 = PSY.get_T3(tg)
    V_min, V_max = PSY.get_valve_position_limits(tg)
    # At rest x_g1 is the mechanical torque
    check_start_limits(dynamic_device, "x_g1", τm0, (V_min, V_max))

    #Update Control Refs
    PSY.set_P_ref!(tg, PSY.get_R(tg) * τm0)
    set_P_ref(dynamic_device, PSY.get_R(tg) * τm0)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = τm0
    tg_states[2] = (1.0 - T2 / T3) * τm0
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.HydroTurbineGov, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    #Get parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    R = PSY.get_R_BIG(tg)
    r = PSY.get_R_SMALL(tg)
    Tr = PSY.get_Tr(tg)
    #Gate velocity limits not implemented
    #VELM = PSY.get_VELM(tg)
    G_min, G_max = PSY.get_gate_position_limits(tg)
    At = PSY.get_At(tg)
    q_nl = PSY.get_q_nl(tg)

    x_g3 = q_nl + τm0 / At
    check_start_limits(dynamic_device, "x_g3", x_g3, (G_min, G_max))
    #Update Control Refs
    PSY.set_P_ref!(tg, R * x_g3)
    set_P_ref(dynamic_device, R * x_g3)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = 0.0
    tg_states[2] = r * Tr * x_g3
    tg_states[3] = x_g3
    tg_states[4] = x_g3
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.PIDGOV, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    P0, _ = get_model_power(op, static)
    #Get parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    feedback_flag = PSY.get_feedback_flag(tg)
    Ki = PSY.get_Ki(tg)
    gate_openings = PSY.get_gate_openings(tg)
    power_gate_openings = PSY.get_power_gate_openings(tg)
    G_min, G_max = PSY.get_G_lim(tg)

    gate0 = three_level_power_to_gate_map(τm0, gate_openings, power_gate_openings)
    if τm0 < 0.0
        @warn(
            "Initialization of Turbine Governor $(PSY.get_name(static)) failed: no gate opening gives the mechanical power $τm0"
        )
    end
    check_start_limits(dynamic_device, "x_g6", gate0, (G_min, G_max))
    #Update Control Refs
    PSY.set_P_ref!(tg, feedback_flag == 0 ? P0 : gate0)
    set_P_ref(dynamic_device, feedback_flag == 0 ? P0 : gate0)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = 0.0
    tg_states[2] = _integrator_start(dynamic_device, "Ki", gate0, Ki)
    tg_states[3] = gate0
    tg_states[4] = 0.0
    tg_states[5] = gate0
    tg_states[6] = gate0
    tg_states[7] = 3.0 * τm0
    return
end

function initialize_tg!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.WPIDHY, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #Get mechanical torque to SyncMach
    τm0 = inner_vars[τm_var]
    P0, _ = get_model_power(op, static)

    #Get parameters
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    gate_openings = PSY.get_gate_openings(tg)
    power_gate_openings = PSY.get_power_gate_openings(tg)
    G_min, G_max = PSY.get_G_lim(tg)
    P_min, P_max = PSY.get_P_lim(tg)

    #Compute controller parameters for equivalent TF

    gate0 = three_level_power_to_gate_map(τm0, gate_openings, power_gate_openings)
    if τm0 < 0.0
        @warn(
            "Initialization of Turbine Governor $(PSY.get_name(static)) failed: no gate opening gives the mechanical power $τm0"
        )
    end
    check_start_limits(dynamic_device, "x_g6", gate0, (G_min, G_max))
    check_start_limits(dynamic_device, "mechanical power", τm0, (P_min, P_max))
    #Update Control Refs
    PSY.set_P_ref!(tg, P0)
    set_P_ref(dynamic_device, P0)
    #Update states
    tg_ix = get_local_state_ix(dynamic_device, typeof(tg))
    tg_states = @view device_states[tg_ix]
    tg_states[1] = 0.0
    tg_states[2] = 0.0
    tg_states[3] = 0.0
    tg_states[4] = 0.0
    tg_states[5] = 0.0
    tg_states[6] = gate0
    tg_states[7] = 3.0 * τm0
    return
end
