function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRFixed, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #In AVRFixed, V_ref is used as Vf
    Vf = inner_vars[Vf_var]
    #Update Control Refs
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    set_V_ref(dynamic_device, Vf)
    PSY.set_Vf!(avr, Vf)
    PSY.set_V_ref!(avr, Vf)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRSimple, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #In AVRFixed, V_ref is used as Vf
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vm = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    #V_ref = Vm
    #Set Vf state equals to Vf0
    avr_ix = get_local_state_ix(dynamic_device, PSY.AVRSimple)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vf0 #δ
    #Set V_ref
    PSY.set_V_ref!(PSY.get_excitation_system_dynamics(dynamic_device), Vm)
    #Update Control Refs
    set_V_ref(dynamic_device, Vm)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRTypeI, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vm = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ka = PSY.get_Ka(avr)
    Ke = PSY.get_Ke(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    Ae = PSY.get_Ae(avr)
    Be = PSY.get_Be(avr)
    #Obtain saturated Vf
    Se_Vf = Ae * exp(Be * abs(Vf0))

    #States of AVRTypeI are Vf, Vr1, Vr2, Vm
    #To solve V_ref, Vr1, Vr2
    Vr1 = Vf0 * (Ke + Se_Vf) #16.12c
    Vr2 = -(Kf / Tf) * Vf0 #16.12b
    V_ref = Vm + Vr1 / Ka #16.12a
    #Update V_ref
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.AVRTypeI)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vf0 #δ
    avr_states[2] = Vr1 #ω
    avr_states[3] = Vr2
    avr_states[4] = Vm
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.AVRTypeII, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vm = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    K0 = PSY.get_K0(avr)
    T1 = PSY.get_T1(avr)
    T2 = PSY.get_T2(avr)
    T3 = PSY.get_T3(avr)
    T4 = PSY.get_T4(avr)
    Ae = PSY.get_Ae(avr)
    Be = PSY.get_Be(avr)
    #Obtain saturated Vf
    Se_Vf = Ae * (exp(Be * abs(Vf0)))
    Va_min, Va_max = PSY.get_Va_lim(avr)

    #States of AVRTypeII are Vf, Vr1, Vr2, Vm
    #To solve V_ref, Vr1, Vr2
    Vr = (1.0 + Se_Vf) * Vf0 #16.18
    V_in = Vr / K0
    check_start_limits(dynamic_device, "regulator output Vr", Vr, (Va_min, Va_max))
    #Update V_ref
    PSY.set_V_ref!(avr, Vm + V_in)
    set_V_ref(dynamic_device, Vm + V_in)
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.AVRTypeII)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vf0 #Vf
    avr_states[2] = (1.0 - T2 / T1) * Vr #Vr1
    avr_states[3] = (1.0 - T4 / T3) * V_in #Vr2
    avr_states[4] = Vm #Vm
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESAC1A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain I_fd obtained from Machine:
    Xad_Ifd0 = inner_vars[Xad_Ifd_var]
    #Obtain measured terminal voltage
    Vm0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Tb = PSY.get_Tb(avr)
    Tc = PSY.get_Tc(avr)
    Ka = PSY.get_Ka(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    Kc = PSY.get_Kc(avr)
    Kd = PSY.get_Kd(avr)
    Ke = PSY.get_Ke(avr)
    E1, E2 = PSY.get_E_sat(avr)
    SE1, SE2 = PSY.get_Se(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    #Obtain saturation
    #Se_Vf = saturation_function(Vm)

    #Solve Ve from rectifier function
    V_e0 = rectifier_source_voltage(Vf0, Kc * Xad_Ifd0)
    Se0 = saturation_function(avr, V_e0) #To do saturation function
    V_FE0 = Kd * Xad_Ifd0 + Ke * V_e0 + Se0 * V_e0
    V_r20 = V_FE0
    for limits in ((Va_min, Va_max), (Vr_min, Vr_max))
        check_start_limits(dynamic_device, "Vr2", V_r20, limits)
    end
    V_r30 = -(Kf / Tf) * V_FE0
    name = PSY.get_name(dynamic_device)
    V_r10 = _lead_lag_start(name, V_r20 / Ka, ("Tc", Tc), ("Tb", Tb))
    V_ref0 = Vm0 + V_r20 / Ka

    #States of ESAC1A are Vm, Vr1, Vr2, Ve, Vr3
    #To solve V_ref, Vr1, Vr2, Ve, Vr3

    #Update V_ref
    PSY.set_V_ref!(avr, V_ref0)
    set_V_ref(dynamic_device, V_ref0)
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, typeof(avr))
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vm0
    avr_states[2] = V_r10 #Vr1
    avr_states[3] = V_r20 #Vr2
    avr_states[4] = V_e0 #Ve
    avr_states[5] = V_r30 #Vr3
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.SEXS, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vm = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ta_Tb = PSY.get_Ta_Tb(avr)
    K = PSY.get_K(avr)
    V_min, V_max = PSY.get_V_lim(avr)

    #States of AVRTypeI are Vf, Vr1, Vr2, Vm
    #To solve V_ref, Vr

    check_start_limits(dynamic_device, "Vf", Vf0, (V_min, V_max))
    #Update V_ref
    PSY.set_V_ref!(avr, Vm + Vf0 / K)
    set_V_ref(dynamic_device, Vm + Vf0 / K)
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.SEXS)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vf0 #Vf
    avr_states[2] = (1.0 - Ta_Tb) * Vf0 / K #Vr
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.SCRX, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain Ifd limiter
    Ifd = inner_vars[Xad_Ifd_var] # read Lad Ifd (field current times Lad)
    #Obtain measured terminal voltage
    Vm = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ta_Tb = PSY.get_Ta_Tb(avr)
    # dont need Te >> no derivative so block is 0 (multiply by K in steady state)
    K = PSY.get_K(avr)
    V_min, V_max = PSY.get_Efd_lim(avr) #Efd_lim (V_lim) **n
    switch = PSY.get_switch(avr) # reads switch parameters **n
    rc_rfd = PSY.get_rc_rfd(avr)

    # do the negative current and switch? or is that alr counted in? 
    #States of AVRTypeI are Vf, Vr1, Vr2, Vm
    #To solve V_ref, Vr
    if rc_rfd != 0.0 && Ifd <= 0.0
        @warn(
            "Initialization of AVR in $(PSY.get_name(static)) failed: the field current is not positive"
        )
    end
    Vr2_0 = switch == 0 ? Vf0 / Vm : Vf0
    check_start_limits(dynamic_device, "Vr2", Vr2_0, (V_min, V_max))
    #Update V_ref
    PSY.set_V_ref!(avr, Vm + Vr2_0 / K)
    set_V_ref(dynamic_device, Vm + Vr2_0 / K)
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.SCRX)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = (1.0 - Ta_Tb) * Vr2_0 / K #Vr1 // not Vf
    avr_states[2] = Vr2_0 #Vr2 // not Vr
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EXST1, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vt = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    #Obtain field winding current 
    Ifd = inner_vars[Xad_Ifd_var] # machine's field current in exciter base (for the available generator models)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Ka = PSY.get_Ka(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    Tc = PSY.get_Tc(avr)
    Tb = PSY.get_Tb(avr)
    Kc = PSY.get_Kc(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)

    Vf_lim = (Vt * Vr_min - Kc * Ifd, Vt * Vr_max - Kc * Ifd)
    check_start_limits(dynamic_device, "field voltage Vf", Vf0, Vf_lim)
    check_start_limits(dynamic_device, "voltage error Vi", Vf0 / Ka, PSY.get_Vi_lim(avr))

    #Update V_ref
    Vref0 = Vt + Vf0 / Ka

    PSY.set_V_ref!(avr, Vref0)
    set_V_ref(dynamic_device, Vref0)

    #States of EXST1_PTI are Vm, Vll, Vr, Vfb

    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.EXST1)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vt
    name = PSY.get_name(dynamic_device)
    avr_states[2] = _lead_lag_start(name, Vf0 / Ka, ("Tc", Tc), ("Tb", Tb))
    avr_states[3] = Vf0
    avr_states[4] = -Kf / Tf * Vf0
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESST1A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vt = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    #Obtain field winding current 
    Ifd = inner_vars[Xad_Ifd_var] # machine's field current in exciter base (for the available generator models)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Tc = PSY.get_Tc(avr)
    Tb = PSY.get_Tb(avr)
    Tc1 = PSY.get_Tc1(avr)
    Tb1 = PSY.get_Tb1(avr)
    Ka = PSY.get_Ka(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Kc = PSY.get_Kc(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    K_lr = PSY.get_K_lr(avr)
    I_lr = PSY.get_I_lr(avr)

    Vf_lim = (Vt * Vr_min, Vt * Vr_max - Kc * Ifd)
    check_start_limits(dynamic_device, "field voltage Vf", Vf0, Vf_lim)

    #Compute auxiliary parameters
    Itemp = K_lr * (Ifd - I_lr)
    Iresult = Itemp > 0 ? Itemp : 0

    # With PSS_flags = 2, the signal of the stabilizer adds to the regulator output
    pss = PSY.get_power_system_stabilizer_dynamics(dynamic_device)
    Va = Vf0 + Iresult - (_adds_to_V_ref(avr) ? 0.0 : _start_signal(pss))
    check_start_limits(dynamic_device, "Va", Va, PSY.get_Va_lim(avr))
    check_start_limits(dynamic_device, "voltage error Vi", Va / Ka, PSY.get_Vi_lim(avr))

    #Update V_ref
    Vref0 = Vt + Va / Ka

    PSY.set_V_ref!(avr, Vref0)
    set_V_ref(dynamic_device, Vref0)

    #States of ESST1A_PTI are Vm, Vr1, Vr2, Va, Vr3

    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.ESST1A)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vt
    name = PSY.get_name(dynamic_device)
    avr_states[2] = _lead_lag_start(name, Va / Ka, ("Tc", Tc), ("Tb", Tb))
    avr_states[3] = _lead_lag_start(name, Va / Ka, ("Tc1", Tc1), ("Tb1", Tb1))
    avr_states[4] = Va
    avr_states[5] = -Kf / Tf * Vf0
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ST6B, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain measured terminal voltage
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    #Obtain field winding current
    Ifd0 = inner_vars[Xad_Ifd_var]

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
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
    I_lr = PSY.get_I_lr(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Kg = PSY.get_Kg(avr)
    Tg = PSY.get_Tg(avr) #T_g>0

    #Compute auxiliary parameters
    Vr = Vf0 / Vt0
    Vg = Kg * Vf0

    check_start_limits(dynamic_device, "Vr", Vr, (Vr_min, Vr_max))
    # An active limiter of the field current leaves no steady state for the voltage regulator.
    Vr1 = max(((I_lr * K_ci) - Ifd0) * K_lr, Vr_min)
    delete!(PSY.get_ext(avr), _get_start_key("I_lr"))
    if Vr1 < Vr - BOUNDS_TOLERANCE
        if (10.0 * K_ci - 1.0) * Ifd0 * K_lr < Vr - BOUNDS_TOLERANCE
            error(
                "The field current limiter of the ST6B in $(PSY.get_name(dynamic_device)) is active at the operating point, also with I_lr at ten times the field current. Its gains K_ci = $K_ci and K_lr = $K_lr are too small for Vr = $Vr. Correct them.",
            )
        end
        _replace_parameter!(dynamic_device, avr, "I_lr", I_lr, 10.0 * Ifd0)
        @warn "The field current limiter of the ST6B in $(PSY.get_name(dynamic_device)) is active at the operating point: I_lr = $I_lr allows Vr = $Vr1, and the field needs Vr = $Vr. This simulation uses I_lr = $(10.0 * Ifd0), ten times the field current, so the unit has no useful limiter. Increase I_lr or change the operating point."
    end

    Va = (Vr + K_m * Vg) / (K_ff + K_m)
    if K_ia < eps()
        error(
            "AVR in $(PSY.get_name(dynamic_device)) has non positive integrator gain. Please update it.",
        )
    end
    check_start_limits(dynamic_device, "regulator output Va", Va, (Va_min, Va_max))

    PSY.set_V_ref!(avr, Vt0)
    set_V_ref(dynamic_device, Vt0)

    #States of ST6B [:Vm, :x_i, :x_d, :Vg]
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.ST6B)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vt0
    avr_states[2] = Va / K_ia
    avr_states[3] = 0
    avr_states[4] = Vg

    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ST8C, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #Obtain Vf0 solved from Machine
    Vf0 = inner_vars[Vf_var]
    #Obtain Ifd limiter
    Ifd = inner_vars[Xad_Ifd_var] # read Lad Ifd (field current times Lad)
    #Obtain measured terminal voltage
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)

    #Get parameters
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    K_ir = PSY.get_K_ir(avr)
    Vpi_min, Vpi_max = PSY.get_Vpi_lim(avr)
    K_a = PSY.get_K_a(avr)
    K_f = PSY.get_K_f(avr)
    K_ia = PSY.get_K_ia(avr)
    Va_min, Va_max = PSY.get_Va_lim(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)

    if K_ia == 0.0
        error(
            "Integrator gain cannot be zero for AVR ST8C of $(PSY.get_name(dynamic_device))",
        )
    end
    # The rectifiers do not depend on the states of the exciter
    V = complex(inner_vars[VR_gen_var], inner_vars[VI_gen_var])
    I = _terminal_current(device_states, inner_vars, dynamic_device)
    V_b1, V_b2 = _st8c_rectifier_voltages(avr, V, I, Ifd)
    V_b1 > 0.0 || _error_no_rectifier_voltage(avr, PSY.get_name(static), V, I, Ifd)
    #To solve V_ref, Vr

    x_a30 = (Vf0 - V_b2) / V_b1
    x_a20 = x_a30 / (K_a * K_ia)
    Ifd_ref0 = K_f * Ifd
    check_start_limits(
        dynamic_device,
        "field current Ifd_ref",
        Ifd_ref0,
        (Vpi_min, Vpi_max),
    )
    check_start_limits(
        dynamic_device,
        "regulator output Va",
        K_ia * x_a20,
        (Va_min, Va_max),
    )
    check_start_limits(dynamic_device, "x_a3", x_a30, (Vr_min, Vr_max))
    #Update V_ref
    PSY.set_V_ref!(avr, Vt0)
    set_V_ref(dynamic_device, Vt0)
    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, PSY.ST8C)
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vt0
    avr_states[2] = _integrator_start(dynamic_device, "K_ir", Ifd_ref0, K_ir)
    avr_states[3] = x_a20
    avr_states[4] = x_a30
    avr_states[5] = Ifd_ref0
end

# The limiter can act in a transient, so this is not an error.
function _set_start_values!(device::DynamicWrapper, avr::PSY.ST6B, inputs, x0)
    I_lr = PSY.get_I_lr(avr)
    _restore_parameter!(device, avr, "I_lr", I_lr) && return
    inner_vars = _evaluate_device(device, inputs, x0).inner_vars
    ceiling = (I_lr * PSY.get_K_ci(avr) - inner_vars[Xad_Ifd_var]) * PSY.get_K_lr(avr)
    Vr = inner_vars[Vf_var] / x0[get_global_index(device)[:Vm]]
    Vr < ceiling - BOUNDS_TOLERANCE && return
    name = PSY.get_name(device)
    @warn "The field current limiter of the ST6B in $name acts at the given states, with I_lr = $I_lr. If the first simulation used another I_lr, build it with `Simulation!`, which keeps the value in the System, or set the I_lr that `get_setpoints` of the first simulation gives."
    return
end

# A rectifier multiplies the regulator output, so the start needs its voltage. `gains` has the data
# of the source voltage `V_E`, and `limit` and `Kc` are pairs of a name and a value.
function _error_no_rectifier_voltage(
    rectifier,
    name,
    V_E,
    Ifd;
    gains,
    Kc,
    limit = "" => Inf,
)
    cause = if V_E <= 0.0
        "its source voltage is $V_E, with $gains"
    elseif last(limit) <= 0.0
        "its limit is $(first(limit)) = $(last(limit))"
    else
        "the field current blocks it, with $(first(Kc)) = $(last(Kc)), field current = $Ifd and source voltage = $V_E"
    end
    error("The $rectifier of $name gives no voltage at the start: $cause.")
end

function _error_no_rectifier_voltage(avr::PSY.ST8C, name, V, I, Ifd)
    flag, K_p = PSY.get_SW1_Flag(avr), PSY.get_K_p(avr)
    gains = flag < 2 ? "K_p = $K_p and K_i1 = $(PSY.get_K_i1(avr))" : "K_p = $K_p"
    return _error_no_rectifier_voltage(
        "first rectifier of the ST8C",
        name,
        _st8c_source_voltage(avr, V, I),
        Ifd;
        gains = "SW1_Flag = $flag, $gains",
        limit = "VB1_max" => PSY.get_VB1_max(avr),
        Kc = "K_c1" => PSY.get_K_c1(avr),
    )
end

_check_positive(name, parameter, value) =
    value > 0 || error("AVR of $name needs $parameter > 0, got $value")

# PowerSystems drops the saturation if one point is zero
function _check_saturation_points(avr::PSY.ExcitationSystemDynamics, name)
    if any(!iszero, PSY.get_Se(avr)) && all(iszero, PSY.get_saturation_coeffs(avr))
        error(
            "AVR of $name has the saturation points E_sat = $(PSY.get_E_sat(avr)), Se = $(PSY.get_Se(avr)). A single zero is not supported. Set both Se to zero for no saturation, or use two points above zero.",
        )
    end
    return
end

# Start of the state of a lead-lag block with the steady output `y0`. A lead needs its lag.
function _lead_lag_start(name, y0, (lead, T_lead), (lag, T_lag))
    T_lag > 0.0 && return (1 - T_lead / T_lag) * y0
    T_lead > 0.0 && error("AVR of $name has $lead = $T_lead with $lag = 0")
    return y0
end

# Start of a DC exciter at the field voltage of the machine. Sets `V_ref`, and the `Ke` of the
# simulation when the data has `Ke = 0`. Returns the terminal voltage, field voltage, regulator
# output and rate feedback state.
function _initialize_dc_exciter!(
    dynamic_device::DynamicWrapper,
    avr::PSY.ExcitationSystemDynamics,
    inner_vars::AbstractVector,
)
    Vf0 = inner_vars[Vf_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    name = PSY.get_name(dynamic_device)
    Ka = PSY.get_Ka(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    _check_positive(name, "Ka", Ka)
    _check_positive(name, "Te", PSY.get_Te(avr))
    _check_positive(name, "Tf", Tf)
    if PSY.get_Vr_lim(avr).max == 0.0
        error(
            "AVR of $name has Vr_max = 0, the PSS/E automatic limit, which is not supported. Set Vr_lim.",
        )
    end
    _check_saturation_points(avr, name)
    Ke = PSY.get_Ke(avr)
    delete!(PSY.get_ext(avr), _get_start_key("Ke"))
    if Ke == 0.0
        # PSS/E rule: the regulator starts at a tenth of its ceiling
        Vr_max = PSY.get_Vr_lim(avr).max
        Ke = Vr_max / (10 * Vf0) - dc_exciter_saturation(avr, Vf0) / Vf0
        _replace_parameter!(dynamic_device, avr, "Ke", 0.0, Ke)
    end
    Vr0 = Ke * Vf0 + dc_exciter_saturation(avr, Vf0)
    check_start_limits(
        dynamic_device,
        "regulator output Vr",
        Vr0,
        _regulator_limits(avr, Vt0),
    )
    V_ref = Vt0 + Vr0 / Ka
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    return Vt0, Vf0, Vr0, -(Kf / Tf) * Vf0
end

function _set_start_values!(
    device::DynamicWrapper,
    avr::Union{PSY.IEEET1, PSY.ESDC1A, PSY.ESDC2A},
    inputs,
    x0,
)
    iszero(PSY.get_Ke(avr)) || return
    _restore_parameter!(device, avr, "Ke", 0.0) && return
    name = PSY.get_name(device)
    throw(
        IS.ConflictingInputsError(
            "The $(nameof(typeof(avr))) of $name has Ke = 0, so the initialization must calculate Ke, and the given states do not contain it. Build the first simulation with `Simulation!`, which keeps the value in the System, or set the Ke that `get_setpoints` of the first simulation gives.",
        ),
    )
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.IEEET1, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Vt0, Vf0, Vr0, Vfb0 = _initialize_dc_exciter!(dynamic_device, avr, inner_vars)
    avr_states = @view device_states[get_local_state_ix(dynamic_device, PSY.IEEET1)]
    avr_states .= (Vt0, Vr0, Vf0, Vfb0)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: Union{PSY.ESDC1A, PSY.ESDC2A},
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    Vt0, Vf0, Vr0, Vfb0 = _initialize_dc_exciter!(dynamic_device, avr, inner_vars)
    check_start_limits(dynamic_device, "field voltage Vf", Vf0, (0.0, Inf))
    Vll0 = _lead_lag_start(
        PSY.get_name(dynamic_device),
        Vr0 / PSY.get_Ka(avr),
        ("Tc", PSY.get_Tc(avr)),
        ("Tb", PSY.get_Tb(avr)),
    )
    avr_states = @view device_states[get_local_state_ix(dynamic_device, A)]
    avr_states .= (Vt0, Vll0, Vr0, Vf0, Vfb0)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESAC6A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Vf0 = inner_vars[Vf_var]
    Ifd0 = inner_vars[Xad_Ifd_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Ka = PSY.get_Ka(avr)
    _check_positive(name, "Ka", Ka)
    _check_positive(name, "Te", PSY.get_Te(avr))
    _check_saturation_points(avr, name)

    check_start_limits(dynamic_device, "field voltage Vf", Vf0, (0.0, Inf))
    Ve0 = rectifier_source_voltage(Vf0, PSY.get_Kc(avr) * Ifd0)
    V_FE0, V_H0 = _esac6a_field_current(avr, Ve0, Ifd0)
    # The limiter lowers the regulator voltage, so the amplifier starts above it
    Va0 = V_FE0 + V_H0
    check_start_limits(dynamic_device, "amplifier output Va", Va0, PSY.get_Va_lim(avr))
    check_start_limits(
        dynamic_device,
        "regulator output Vr",
        V_FE0,
        _regulator_limits(avr, Vt0),
    )
    lag_a, lag_b = ("Ta", PSY.get_Ta(avr)), ("Tb", PSY.get_Tb(avr))
    Vr10 = _lead_lag_start(name, Va0, ("Tk", PSY.get_Tk(avr)), lag_a)
    Vr20 = _lead_lag_start(name, Va0, ("Tc", PSY.get_Tc(avr)), lag_b)
    Vr30 =
        _lead_lag_start(name, V_H0, ("Tj", PSY.get_Tj(avr)), ("Th", PSY.get_Th(avr)))
    V_ref = Vt0 + Va0 / Ka
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    avr_states = @view device_states[get_local_state_ix(dynamic_device, PSY.ESAC6A)]
    avr_states .= (Vt0, Vr10, Vr20, Ve0, Vr30)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESAC8B, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Efd0 = inner_vars[Vf_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Ka = PSY.get_Ka(avr)
    Kp = PSY.get_Kp(avr)
    Ki = PSY.get_Ki(avr)
    _check_positive(name, "Ka", Ka)
    _check_positive(name, "Te", PSY.get_Te(avr))
    Ki > 0.0 || _check_positive(name, "Ki or Kp", Kp)
    if PSY.get_Kd(avr) > 0.0 && PSY.get_Td(avr) == 0.0
        error("AVR of $name has Kd = $(PSY.get_Kd(avr)) with Td = 0")
    end
    _check_saturation_points(avr, name)

    check_start_limits(dynamic_device, "field voltage Efd", Efd0, (0.0, Inf))
    Vr0 = PSY.get_Ke(avr) * Efd0 + dc_exciter_saturation(avr, Efd0)
    check_start_limits(dynamic_device, "regulator output Vr", Vr0, PSY.get_Vr_lim(avr))
    # The integrator holds the output of the controller, or the error does without it
    x_i0, error0 = Ki > 0.0 ? (Vr0 / (Ka * Ki), 0.0) : (0.0, Vr0 / (Ka * Kp))
    V_ref = Vt0 + error0
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    x_d0 = PSY.get_Td(avr) > 0.0 ? -PSY.get_Kd(avr) / PSY.get_Td(avr) * error0 : 0.0
    avr_states = LocalStates(device_states, get_local_state_ix(dynamic_device, PSY.ESAC8B))
    avr_states .= (Vt0, x_i0, x_d0, Vr0, Efd0)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESST4B, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Efd0 = inner_vars[Vf_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    K_pr, K_ir = PSY.get_K_pr(avr), PSY.get_K_ir(avr)
    K_pm, K_im = PSY.get_K_pm(avr), PSY.get_K_im(avr)
    K_ir > 0.0 || _check_positive(name, "K_ir or K_pr", K_pr)
    K_im > 0.0 || _check_positive(name, "K_im or K_pm", K_pm)
    # The model uses the size of the source gains
    _check_positive(name, "Kp or Ki", max(abs(PSY.get_Kp(avr)), abs(PSY.get_Ki(avr))))
    _check_positive(name, "VB_max", PSY.get_VB_max(avr))

    # A regulator without integral gain needs an error at its input
    Ifd0 = inner_vars[Xad_Ifd_var]
    V_E0 = _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V_B0 = _esst4b_source_voltage(avr, V_E0, Ifd0)
    V_B0 > 0.0 || _error_no_rectifier_voltage(
        "rectifier of the ESST4B",
        name,
        V_E0,
        Ifd0;
        gains = "Kp = $(PSY.get_Kp(avr)) and Ki = $(PSY.get_Ki(avr))",
        limit = "VB_max" => PSY.get_VB_max(avr),
        Kc = "Kc" => PSY.get_Kc(avr),
    )
    Vm_out0 = Efd0 / V_B0
    limits = PSY.get_Vm_lim(avr)
    check_start_limits(dynamic_device, "inner regulator output Vm", Vm_out0, limits)
    Vm0, inner_error0 = K_im > 0.0 ? (Vm_out0 / K_im, 0.0) : (0.0, Vm_out0 / K_pm)
    Vr0 = PSY.get_Kg(avr) * Efd0 + inner_error0
    check_start_limits(dynamic_device, "regulator output Vr", Vr0, PSY.get_Vr_lim(avr))
    Vr10, error0 = K_ir > 0.0 ? (Vr0 / K_ir, 0.0) : (0.0, Vr0 / K_pr)
    V_ref = Vt0 + error0
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    avr_states = LocalStates(device_states, get_local_state_ix(dynamic_device, PSY.ESST4B))
    avr_states .= (Vt0, Vr10, Vr0, Vm0)
    return
end

# Start of the amplifier output for the exciter field current `V_FE0`
_amplifier_start(::DynamicWrapper, ::PSY.EXAC1, V_FE0) = V_FE0

function _amplifier_start(dynamic_device::DynamicWrapper, avr::PSY.EXAC1A, V_FE0)
    limits = PSY.get_Vr_lim(avr)
    check_start_limits(dynamic_device, "regulator output Vr", V_FE0, limits)
    return V_FE0
end

function _amplifier_start(dynamic_device::DynamicWrapper, avr::PSY.EXAC2, V_FE0)
    Kb = PSY.get_Kb(avr)
    _check_positive(PSY.get_name(dynamic_device), "Kb", Kb)
    limits = PSY.get_Vr_lim(avr)
    check_start_limits(dynamic_device, "regulator output Vr", V_FE0, limits)
    # An active limiter takes the control from the voltage reference
    V_L0 = PSY.get_Kl(avr) * (PSY.get_V_lr(avr) - V_FE0)
    variable = "field current limiter input Va - Vh"
    check_start_limits(dynamic_device, variable, V_FE0 / Kb, (-Inf, V_L0))
    return V_FE0 / Kb + PSY.get_Kh(avr) * V_FE0
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: Union{PSY.EXAC1, PSY.EXAC1A, PSY.EXAC2},
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Vf0 = inner_vars[Vf_var]
    Ifd0 = inner_vars[Xad_Ifd_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Ka = PSY.get_Ka(avr)
    Tf = PSY.get_Tf(avr)
    _check_positive(name, "Ka", Ka)
    _check_positive(name, "Te", PSY.get_Te(avr))
    _check_positive(name, "Tf", Tf)
    _check_saturation_points(avr, name)

    check_start_limits(dynamic_device, "field voltage Vf", Vf0, (0.0, Inf))
    Ve0 = rectifier_source_voltage(Vf0, PSY.get_Kc(avr) * Ifd0)
    V_FE0 = _exciter_field_current(avr, Ve0, Ifd0)
    Va0 = _amplifier_start(dynamic_device, avr, V_FE0)
    check_start_limits(dynamic_device, "amplifier output Va", Va0, _amplifier_limits(avr))
    lag = ("Tb", PSY.get_Tb(avr))
    Vr10 = _lead_lag_start(name, Va0 / Ka, ("Tc", PSY.get_Tc(avr)), lag)
    Vr30 = -(PSY.get_Kf(avr) / Tf) * _rate_feedback_signal(avr, V_FE0, Vf0)
    V_ref = Vt0 + Va0 / Ka
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    avr_states = @view device_states[get_local_state_ix(dynamic_device, A)]
    avr_states .= (Vt0, Vr10, Va0, Ve0, Vr30)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EXPIC1, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Efd0 = inner_vars[Vf_var]
    Ifd0 = inner_vars[Xad_Ifd_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    Ka = PSY.get_Ka(avr)
    Kf = PSY.get_Kf(avr)
    _, T_washout = _rate_feedback_time_constants(avr)
    _check_positive(name, "Ka", Ka)
    if Kf > 0.0 && T_washout == 0.0
        error("AVR of $name has Kf = $Kf with Tf_1 and Tf_2 = 0")
    end

    E_00 = Efd0
    if PSY.get_Te(avr) > 0.0
        _check_saturation_points(avr, name)
        E_00 = PSY.get_Ke(avr) * Efd0 + dc_exciter_saturation(avr, Efd0)
    end
    check_start_limits(dynamic_device, "exciter input E0", E_00, PSY.get_Efd_lim(avr))
    V_E0 = _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V_B0 = _expic1_source_voltage(avr, V_E0, Ifd0)
    V_B0 > 0.0 || _error_no_rectifier_voltage(
        "rectifier of the EXPIC1",
        name,
        V_E0,
        Ifd0;
        gains = "Kp = $(PSY.get_Kp(avr)) and Ki = $(PSY.get_Ki(avr))",
        Kc = "Kc" => PSY.get_Kc(avr),
    )
    Vr0 = E_00 / V_B0
    check_start_limits(dynamic_device, "regulator output Vr", Vr0, PSY.get_Vr_lim(avr))
    check_start_limits(dynamic_device, "amplifier output Va", Vr0, PSY.get_Va_lim(avr))
    lag = ("Ta_2 and Ta_4", _filter_time_constant(avr))
    Vr20 = _lead_lag_start(name, Vr0, ("Ta_3", PSY.get_Ta_3(avr)), lag)
    Vr40 = T_washout > 0.0 ? -(Kf / T_washout) * Vr0 : 0.0
    # The integrator holds the output of the regulator, so the error is zero
    PSY.set_V_ref!(avr, Vt0)
    set_V_ref(dynamic_device, Vt0)
    avr_states = @view device_states[get_local_state_ix(dynamic_device, PSY.EXPIC1)]
    avr_states .= (Vt0, Vr0 / Ka, Vr20, Efd0, Vr0, Vr40)
    return
end

function initialize_avr!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EX4VSA, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Vf0 = inner_vars[Vf_var]
    Ifd0 = inner_vars[Xad_Ifd_var]
    Vt0 = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    G = PSY.get_G(avr)
    _check_positive(name, "G", G)
    check_start_limits(dynamic_device, "field voltage Vex", Vf0, PSY.get_E_lim(avr))
    lag = ("Tb", PSY.get_Tb(avr))
    Vll0 = _lead_lag_start(name, Vf0, ("Ta", PSY.get_Ta(avr)), lag)
    oel0 = first(PSY.get_Oel_lim(avr))
    overcurrent = Ifd0 - PSY.get_Iflim(avr)
    if overcurrent >= 0.0
        delay = -oel0 / (PSY.get_f(avr) + PSY.get_Spar(avr) * overcurrent)
        @warn "The field current of $name is $Ifd0 at the start, and the limit of its EX4VSA is Iflim = $(PSY.get_Iflim(avr)). The start is not steady: the timer of the limiter runs from the start, and the limiter acts after $(round(delay; digits = 3)) s at this field current."
    end
    V_ref = Vt0 + Vf0 / G
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    avr_states = @view device_states[get_local_state_ix(dynamic_device, PSY.EX4VSA)]
    avr_states .= (Vll0, Vf0, oel0)
    return
end

function initialize_avr!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.ESST3A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Efd0 = inner_vars[Vf_var]
    Ifd0 = inner_vars[Xad_Ifd_var]
    Vt0 = hypot(inner_vars[VR_gen_var], inner_vars[VI_gen_var])
    Ka, Km = PSY.get_Ka(avr), PSY.get_Km(avr)
    _check_positive(name, "Ka", Ka)
    _check_positive(name, "Km", Km)
    _check_positive(name, "Tm", PSY.get_Tm(avr))

    # The start of the machine comes before that of the exciter
    V_E0 = _compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V_B0 = _source_voltage(avr, V_E0, Ifd0)
    V_B0 > 0.0 || _error_no_rectifier_voltage(
        "rectifier of the ESST3A",
        name,
        V_E0,
        Ifd0;
        gains = "Kp = $(PSY.get_Kp(avr)) and Ki = $(PSY.get_Ki(avr))",
        limit = "VB_max" => PSY.get_VB_max(avr),
        Kc = "Kc" => PSY.get_Kc(avr),
    )
    Vm0 = Efd0 / V_B0
    limits = PSY.get_Vm_lim(avr)
    check_start_limits(dynamic_device, "inner regulator output Vm", Vm0, limits)
    Vr20 = Vm0 / Km + min(PSY.get_Kg(avr) * Efd0, PSY.get_VG_max(avr))
    limits = PSY.get_Vr_lim(avr)
    check_start_limits(dynamic_device, "regulator output Vr", Vr20, limits)
    Vi0 = Vr20 / Ka
    check_start_limits(dynamic_device, "voltage error Vi", Vi0, PSY.get_Vi_lim(avr))
    lead, lag = ("Tc", PSY.get_Tc(avr)), ("Tb", PSY.get_Tb(avr))
    Vr10 = _lead_lag_start(name, Vi0, lead, lag)

    V_ref = Vt0 + Vi0
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    avr_states = @view device_states[get_local_state_ix(dynamic_device, PSY.ESST3A)]
    avr_states .= (Vt0, Vr10, Vr20, Vm0)
    return
end

_check_flag(name, parameter, value, options) =
    value in options || error(
        "AVR of $name has $parameter = $value. It can be $(join(options, ", ", " or ")).",
    )

# Input and integral part of a PI controller at rest, with the output `y`
function _start_regulator(name, gains, y, Kp, Ki)
    iszero(Ki) || return 0.0, y
    iszero(Kp) && error("AVR of $name must have $gains above zero.")
    return y / Kp, 0.0
end

function initialize_avr!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: RegulatorExciter,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    V_th = sqrt(inner_vars[VR_gen_var]^2 + inner_vars[VI_gen_var]^2)
    V_error, states =
        _start_exciter(avr, V_th, device_states, inner_vars, dynamic_device)
    PSY.set_V_ref!(avr, V_th + V_error)
    set_V_ref(dynamic_device, V_th + V_error)
    LocalStates(device_states, get_local_state_ix(dynamic_device, A)) .= (V_th, states...)
    return
end

function _start_exciter(avr::PSY.ESAC7C, _, device_states, inner_vars, dynamic_device)
    name = PSY.get_name(dynamic_device)
    _check_flag(name, "SW1_Flag", PSY.get_SW1_Flag(avr), (1, 2))
    _check_flag(name, "SW2_Flag", PSY.get_SW2_Flag(avr), (1, 2))
    _check_saturation_points(avr, name)
    iszero(PSY.get_K_dr(avr)) || _check_positive(name, "T_dr", PSY.get_T_dr(avr))
    _check_positive(name, "Te", PSY.get_Te(avr))
    _check_positive(name, "T_f3", PSY.get_T_f3(avr))
    Efd, Ifd = inner_vars[Vf_var], inner_vars[Xad_Ifd_var]
    check_start_limits(dynamic_device, "field voltage Vf", Efd, (0.0, Inf))
    Ve = rectifier_source_voltage(Efd, PSY.get_Kc(avr) * Ifd)
    V_FE, _ = _exciter_field_current(avr, Ve, Ifd)
    check_start_limits(dynamic_device, "exciter voltage Ve", Ve, (PSY.get_VE_min(avr), Inf))
    check_start_limits(
        dynamic_device,
        "exciter field current",
        V_FE,
        (-Inf, PSY.get_VFE_max(avr)),
    )
    supply =
        _regulator_supply(avr, V_FE, Efd, device_states, inner_vars, dynamic_device)
    supply > 0.0 || error(
        "AVR of $name: the supply of the field current regulator is $supply at the start. It must be above zero.",
    )
    y_a = V_FE / supply
    check_start_limits(dynamic_device, "field current regulator", y_a, PSY.get_Va_lim(avr))
    u_a, Va =
        _start_regulator(name, "K_pa or K_ia", y_a, PSY.get_K_pa(avr), PSY.get_K_ia(avr))
    y_r = u_a + PSY.get_K_f1(avr) * Efd + PSY.get_K_f2(avr) * V_FE
    check_start_limits(dynamic_device, "voltage regulator", y_r, PSY.get_Vr_lim(avr))
    V_error, Vr =
        _start_regulator(name, "K_pr or K_ir", y_r, PSY.get_K_pr(avr), PSY.get_K_ir(avr))
    return V_error, (Vr, V_error, Va, Ve, V_FE)
end

function _start_exciter(avr::PSY.ESST4C, _, device_states, inner_vars, dynamic_device)
    name = PSY.get_name(dynamic_device)
    _check_flag(name, "SW1_Flag", PSY.get_SW1_Flag(avr), (1, 2))
    Efd = inner_vars[Vf_var]
    V_B = _present_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V_B > 0.0 || error(
        "AVR of $name: the source gives no voltage at the start.",
    )
    Va = Efd / V_B
    check_start_limits(dynamic_device, "bridge", Va, PSY.get_Va_lim(avr))
    check_start_limits(dynamic_device, "field voltage regulator", Va, PSY.get_Vm_lim(avr))
    u_m, Vm =
        _start_regulator(name, "K_pm or K_im", Va, PSY.get_K_pm(avr), PSY.get_K_im(avr))
    y_r = u_m + min(PSY.get_Kg(avr) * Efd, PSY.get_VG_max(avr))
    check_start_limits(dynamic_device, "voltage regulator", y_r, PSY.get_Vr_lim(avr))
    V_error, Vr =
        _start_regulator(name, "K_pr or K_ir", y_r, PSY.get_K_pr(avr), PSY.get_K_ir(avr))
    return V_error, (Vr, Vm, Va, PSY.get_Kg(avr) * Efd)
end

function _start_exciter(avr::PSY.REXS, V_th, device_states, inner_vars, dynamic_device)
    name = PSY.get_name(dynamic_device)
    _check_flag(name, "feedback_flag", PSY.get_feedback_flag(avr), (0, 1, 2))
    _check_flag(name, "limit_flag", PSY.get_limit_flag(avr), (0, 1))
    _check_saturation_points(avr, name)
    _check_positive(name, "Te", PSY.get_Te(avr))
    iszero(PSY.get_Kf(avr)) || _check_positive(name, "Tf", PSY.get_Tf(avr))
    Efd, Ifd = inner_vars[Vf_var], inner_vars[Xad_Ifd_var]
    check_start_limits(dynamic_device, "field voltage Vf", Efd, (0.0, Inf))
    Ve = rectifier_source_voltage(Efd, PSY.get_Kc(avr) * Ifd)
    V_FE, Sx = _exciter_field_current(avr, Ve, Ifd)
    Vf_lim = _scale_limits(avr, PSY.get_Vf_lim(avr), V_th, Ve, Sx)
    Vr_lim = _scale_limits(avr, PSY.get_Vr_lim(avr), V_th, Ve, Sx)
    V_f = V_FE - _current_compounding(avr, device_states, inner_vars, dynamic_device)
    check_start_limits(dynamic_device, "bridge", V_f, Vf_lim)
    u_f, If =
        _start_regulator(name, "K_ip or K_ii", V_f, PSY.get_K_ip(avr), PSY.get_K_ii(avr))
    V_r = u_f + PSY.get_Kh(avr) * V_FE
    check_start_limits(dynamic_device, "regulator output Vr", V_r, Vr_lim)
    V_error, Vi =
        _start_regulator(name, "K_vp or K_vi", V_r, PSY.get_K_vp(avr), PSY.get_K_vi(avr))
    Vi_max = iszero(PSY.get_Vi_max(avr)) ? Inf : PSY.get_Vi_max(avr)
    check_start_limits(dynamic_device, "regulator input", V_error, (-Vi_max, Vi_max))
    signal = _feedback_signal(avr, V_r, V_FE, Efd)
    Vl1 = _lead_lag_start(name, V_r, ("Tc1", PSY.get_Tc1(avr)), ("Tb1", PSY.get_Tb1(avr)))
    Vl2 = _lead_lag_start(name, V_r, ("Tc2", PSY.get_Tc2(avr)), ("Tb2", PSY.get_Tb2(avr)))
    Vl3 = _lead_lag_start(
        name,
        signal,
        ("T_f1", PSY.get_T_f1(avr)),
        ("T_f2", PSY.get_T_f2(avr)),
    )
    Vw = iszero(PSY.get_Kf(avr)) ? 0.0 : -PSY.get_Kf(avr) / PSY.get_Tf(avr) * signal
    return V_error, (Vi, Vl1, Vl2, V_r, If, V_f, Ve, Vl3, Vw)
end
