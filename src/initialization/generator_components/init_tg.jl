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

function initialize_tg!(
    device_states,
    ::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.IEEETurbineGov1, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    T1, T2, T3 = PSY.get_T1(tg), PSY.get_T2(tg), PSY.get_T3(tg)
    U_c, U0 = PSY.get_U_c(tg), PSY.get_U0(tg)
    T3 > 0.0 || error("IEEEG1 governor of $name needs T3 > 0, and it has T3 = $T3")
    U_c <= 0.0 <= U0 ||
        error(
            "IEEEG1 governor of $name needs U_c <= 0 <= U0, and it has U_c = $U_c and U0 = $U0",
        )
    T1 == 0.0 && T2 > 0.0 &&
        error("IEEEG1 governor of $name has T2 = $T2 with T1 = 0")
    second_unit = (PSY.get_K2(tg), PSY.get_K4(tg), PSY.get_K6(tg), PSY.get_K8(tg))
    all(iszero, second_unit) || error(
        "IEEEG1 governor of $name drives a second unit, with (K2, K4, K6, K8) = $second_unit. The model has only one unit, so these must be zero.",
    )
    K_sum = PSY.get_K1(tg) + PSY.get_K3(tg) + PSY.get_K5(tg) + PSY.get_K7(tg)
    K_sum > 0.0 ||
        error("IEEEG1 governor of $name needs K1 + K3 + K5 + K7 > 0, and it has $K_sum")

    # At rest the speed is 1.0, so the torque is the power. The reference is a valve position
    valve = inner_vars[τm_var] / K_sum
    check_start_limits(
        dynamic_device,
        "valve position x_g2",
        valve,
        PSY.get_valve_position_limits(tg),
    )
    PSY.set_P_ref!(tg, valve)
    set_P_ref(dynamic_device, valve)
    tg_states = @view device_states[get_local_state_ix(dynamic_device, PSY.IEEETurbineGov1)]
    tg_states .= (0.0, valve, valve, valve, valve, valve)
    return
end

function initialize_tg!(
    device_states,
    ::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.GeneralGovModel, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    _check_governor_data(tg, PSY.get_name(dynamic_device))
    K_turb = PSY.get_K_turb(tg)
    Kp_load = PSY.get_Kp_load(tg)
    Tb, Tsb = PSY.get_Tb(tg), PSY.get_Tsb(tg)
    V_min, V_max = PSY.get_valve_position_limits(tg)

    # At rest the speed is 1.0, so a torque is a power. The governor uses the turbine rating
    base_ratio = _turbine_base_ratio(tg, PSY.get_base_power(dynamic_device))
    Pm0 = base_ratio * inner_vars[τm_var]
    Pe0 = base_ratio * inner_vars[Pe_var]
    valve = Pm0 / K_turb + PSY.get_Wf_nl(tg)
    check_start_limits(
        dynamic_device,
        "valve position x_g3",
        valve,
        (min = V_min, max = min(V_max, 1.0)),
    )
    if Kp_load > 0.0 || PSY.get_Ki_load(tg) > 0.0
        check_start_limits(
            dynamic_device,
            "mechanical power on the turbine rating (upper limit Ld_ref)",
            Pm0,
            (min = -Inf, max = PSY.get_Ld_ref(tg)),
        )
    end

    P_ref = PSY.get_R(tg) * _droop_signal(tg, Pe0, valve)
    PSY.set_P_ref!(tg, P_ref)
    set_P_ref(dynamic_device, P_ref)
    lead = iszero(Tb) ? 0.0 : PSY.get_Tc(tg) / Tb
    heat_lead = iszero(Tsb) ? 0.0 : PSY.get_Tsa(tg) / Tsb
    tg_states =
        LocalStates(device_states, get_local_state_ix(dynamic_device, PSY.GeneralGovModel))
    tg_states .= (
        Pe0,
        0.0,
        valve,
        valve,
        (1.0 - lead) * Pm0,
        valve,
        # Without the proportional gain the integral waits at its upper limit
        Kp_load > 0.0 ? valve : V_max,
        0.0,
        0.0,
        (1.0 - heat_lead) * valve,
    )
    if _has_acceleration_limiter(tg)
        device_states[_get_lag_index(dynamic_device)] = valve
    end
    return
end

# The data that only one of the two models refuses
_check_own_data(tg::PSY.GeneralGovModel, need) = need(
    iszero(PSY.get_Ki_mw(tg)),
    "Ki_mw = 0, and it has Ki_mw = $(PSY.get_Ki_mw(tg)). The data has no setpoint for the supervisory control.",
)
function _check_own_data(tg::PSY.GGOV3, need)
    for (field, (low, high)) in
        ("speed_band" => PSY.get_speed_band(tg), "speed_lim" => PSY.get_speed_lim(tg))
        need(low <= 0.0 <= high, "$field around zero, and it has ($low, $high)")
    end
    need(
        iszero(PSY.get_T_eng(tg)),
        "T_eng = 0, and it has T_eng = $(PSY.get_T_eng(tg)). The model has no delay.",
    )
    need(
        PSY.get_Tbd(tg) > 0.0 || iszero(PSY.get_Tcd(tg)),
        "Tbd > 0 when Tcd is not zero, and it has Tcd = $(PSY.get_Tcd(tg))",
    )
    return
end

function _check_governor_data(tg::GeneralGovernor, name::String)
    need(condition, message) =
        condition || error("$(nameof(typeof(tg))) governor of $name needs $message")
    Rselect, fuel_flag = PSY.get_Rselect(tg), PSY.get_fuel_flag(tg)
    e_min, e_max = PSY.get_speed_error_signal(tg)
    R_close, R_open = PSY.get_R_close(tg), PSY.get_R_open(tg)
    need(Rselect in (1, -1, 0), "Rselect = 1, -1 or 0, and it has Rselect = $Rselect")
    need(fuel_flag in (0, 1), "fuel_flag = 0 or 1, and it has fuel_flag = $fuel_flag")
    _check_own_data(tg, need)
    for (field, value) in (
        "T_act" => PSY.get_T_act(tg),
        "K_turb" => PSY.get_K_turb(tg),
        "Ta" => PSY.get_Ta(tg),
    )
        need(value > 0.0, "$field > 0, and it has $field = $value")
    end
    for (field, value) in (
        "db" => PSY.get_db(tg),
        "T_eng" => PSY.get_T_eng(tg),
        "Ka" => PSY.get_Ka(tg),
        # Without a gain there is no limiter, and nothing reads its setpoint
        "A_set" => PSY.get_Ka(tg) > 0.0 ? PSY.get_A_set(tg) : 0.0,
    )
        need(value >= 0.0, "$field >= 0, and it has $field = $value")
    end
    need(
        e_min <= 0.0 <= e_max,
        "speed_error_signal limits around zero, and it has ($e_min, $e_max)",
    )
    need(
        R_close <= 0.0 <= R_open,
        "R_close <= 0 <= R_open, and it has R_close = $R_close and R_open = $R_open",
    )
    for (lag, T_lag, lead, value) in (
        ("Tb", PSY.get_Tb(tg), "Tc", PSY.get_Tc(tg)),
        ("Tsb", PSY.get_Tsb(tg), "Tsa", PSY.get_Tsa(tg)),
        ("Td_gov", PSY.get_Td_gov(tg), "Kd_gov", PSY.get_Kd_gov(tg)),
    )
        need(
            T_lag > 0.0 || iszero(value),
            "$lag > 0 when $lead is not zero, and it has $lag = $T_lag and $lead = $value",
        )
    end
    return
end

function initialize_tg!(
    device_states,
    ::PSY.StaticInjection,
    ::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, PSY.GGOV3, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    _check_governor_data(tg, PSY.get_name(dynamic_device))
    V_min, V_max = PSY.get_valve_position_limits(tg)
    base_ratio = _turbine_base_ratio(tg, PSY.get_base_power(dynamic_device))
    Pm0 = base_ratio * inner_vars[τm_var]
    Pe0 = base_ratio * inner_vars[Pe_var]
    fuel = Pm0 / PSY.get_K_turb(tg)
    valve = fuel + PSY.get_Wf_nl(tg)
    check_start_limits(
        dynamic_device,
        "valve position x_g3",
        valve,
        (V_min, min(V_max, 1.0)),
    )
    has_load_limiter = PSY.get_Kp_load(tg) > 0.0 || PSY.get_Ki_load(tg) > 0.0
    has_load_limiter && check_start_limits(
        dynamic_device,
        "mechanical power on the turbine rating (upper limit Ld_ref)",
        Pm0,
        (-Inf, PSY.get_Ld_ref(tg)),
    )
    P_ref = PSY.get_R(tg) * _droop_signal(tg, Pe0, valve)
    PSY.set_P_ref!(tg, P_ref)
    set_P_ref(dynamic_device, P_ref)
    PSY.set_P_mw_set!(tg, Pe0)
    lag_part(lead, lag) = iszero(lag) ? 1.0 : 1.0 - lead / lag
    LocalStates(device_states, get_local_state_ix(dynamic_device, PSY.GGOV3)) .= (
        Pe0,
        0.0,
        valve,
        valve,
        lag_part(PSY.get_Tc(tg), PSY.get_Tb(tg)) * Pm0,
        valve,
        # Without the proportional gain the integral waits at its upper limit
        PSY.get_Kp_load(tg) > 0.0 ? valve : V_max,
        0.0,
        0.0,
        lag_part(PSY.get_Tsa(tg), PSY.get_Tsb(tg)) * valve,
        valve,
        lag_part(PSY.get_Tcd(tg), PSY.get_Tbd(tg)) * fuel,
    )
    return
end

function _check_hydro_data(tg::HydroGovernor, name::String)
    need(condition, message) =
        condition || error("$(nameof(typeof(tg))) governor of $name needs $message")
    for (field, value) in
        ("Tw" => PSY.get_Tw(tg), "At" => PSY.get_At(tg), "h0" => PSY.get_h0(tg))
        need(value > 0.0, "$field > 0, and it has $field = $value")
    end
    _check_control_data(tg, need)
    return
end

_check_control_data(tg::PSY.HYG3, need) = need(
    PSY.get_Tf(tg) > 0.0 ||
    iszero(PSY.get_K1(tg)) && (PSY.get_PID_Flag(tg) || iszero(PSY.get_K2(tg))),
    "Tf > 0 for its derivatives, and it has Tf = $(PSY.get_Tf(tg))",
)
_check_control_data(tg::PSY.HYGOV4, need) =
    need(PSY.get_Tg(tg) > 0.0, "Tg > 0, and it has Tg = $(PSY.get_Tg(tg))")
_check_control_data(::PSY.HYGOVR, _) = nothing

# Points of the gate and the power, with the points (0, 0) and (1, 1) if the data does not have them
function _complete_gate_curve(tg::HydroGovernor, name::String)
    points = filter(point -> !(iszero(point.x) && iszero(point.y)), PSY.get_gate_curve(tg))
    pushfirst!(points, (x = 0.0, y = 0.0))
    last(points).x < 1.0 && push!(points, (x = 1.0, y = max(1.0, last(points).y)))
    all(a.x < b.x && a.y <= b.y for (a, b) in zip(points, points[2:end])) || error(
        "$(nameof(typeof(tg))) governor of $name needs a gate_curve with increasing gates and powers, and it has $(PSY.get_gate_curve(tg))",
    )
    return points
end

# Gate for a power on the complete curve. The last segment goes on.
function _get_gate(curve::Vector{IS.XY_COORDS}, power)
    ix = min(findlast(point -> point.y <= power, curve), length(curve) - 1)
    a, b = curve[ix], curve[ix + 1]
    # A flat last segment has this power at each of its gates
    a.y == b.y && power ≈ a.y && return a.x
    return a.x + (b.x - a.x) / (b.y - a.y) * (power - a.y)
end

# Power reference and control states with a constant gate
_start_hydro_control(tg::PSY.HYG3, gate, Pe) = (
    PSY.get_R_gate(tg) * gate + PSY.get_R_elec(tg) * Pe,
    (Pe, 0.0, gate, 0.0, (PSY.get_PID_Flag(tg) ? () : (0.0, 0.0))...),
)
_start_hydro_control(tg::PSY.HYGOV4, gate, Pe) = (PSY.get_R_perm(tg) * gate, (gate,))
_start_hydro_control(tg::PSY.HYGOVR, gate, Pe) =
    (
        PSY.get_R(tg) * (PSY.get_Tt(tg) > 0.0 ? Pe : gate),
        (Pe, 0.0, gate, 0.0, 0.0, 0.0, 0.0),
    )

function initialize_tg!(
    device_states,
    ::PSY.StaticInjection,
    ::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: HydroGovernor,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    tg = PSY.get_turbine_governor_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    _check_hydro_data(tg, name)
    curve = _complete_gate_curve(tg, name)
    ratio = _turbine_base_ratio(tg, PSY.get_base_power(dynamic_device))
    # At rest the head is `h0`, so the power gives the flow, and the flow gives the gate
    flow = ratio * inner_vars[τm_var] / (PSY.get_At(tg) * PSY.get_h0(tg)) + PSY.get_q_nl(tg)
    opening = flow / sqrt(PSY.get_h0(tg))
    opening > 0.0 || error(
        "The flow of the hydro turbine of $name starts at $flow. It must be above zero: increase the power or the no-load flow.",
    )
    gate = _get_gate(curve, opening)
    check_start_limits(dynamic_device, "gate", gate, PSY.get_G_lim(tg))
    P_ref, control_states = _start_hydro_control(tg, gate, ratio * inner_vars[Pe_var])
    PSY.set_P_ref!(tg, P_ref)
    set_P_ref(dynamic_device, P_ref)
    device_states[get_local_state_ix(dynamic_device, TG)] .=
        (0.0, gate, flow, control_states...)
    return
end
