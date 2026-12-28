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
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, PSY.EXAC1, TG, P}},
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
    Tb = PSY.get_Tb(avr)
    Tc = PSY.get_Tc(avr)
    Ka = PSY.get_Ka(avr)
    Kf = PSY.get_Kf(avr)
    Tf = PSY.get_Tf(avr)
    Kc = PSY.get_Kc(avr)
    Kd = PSY.get_Kd(avr)
    Ke = PSY.get_Ke(avr)
    Vr_min, Vr_max = PSY.get_Vr_lim(avr)

    #Solve Ve from rectifier function
    Ve = rectifier_source_voltage(Vf0, Kc * Ifd0)
    Se = saturation_function(avr, Ve) #To do saturation function
    VFE = Kd * Ifd0 + Ke * Ve + Se * Ve
    Vr2 = VFE
    check_start_limits(dynamic_device, "Vr2", Vr2, (Vr_min, Vr_max))
    Vr3 = -(Kf / Tf) * VFE
    name = PSY.get_name(dynamic_device)
    Vr1 = _lead_lag_start(name, VFE / Ka, ("Tc", Tc), ("Tb", Tb))
    Vm = Vt0
    Vref0 = Vt0 + VFE / Ka

    #Update V_ref
    PSY.set_V_ref!(avr, Vref0)
    set_V_ref(dynamic_device, Vref0)

    #States of EXAC1 are Vm, Vr1, Vr2, Ve, Vr3

    #Update AVR states
    avr_ix = get_local_state_ix(dynamic_device, typeof(avr))
    avr_states = @view device_states[avr_ix]
    avr_states[1] = Vm  #Vm
    avr_states[2] = Vr1 #Vr1
    avr_states[3] = Vr2 #Vr2
    avr_states[4] = Ve  #Ve
    avr_states[5] = Vr3 #Vr3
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

# Start of the state of a lead-lag block with the steady output `y0`. A lead needs its lag.
function _lead_lag_start(name, y0, (lead, T_lead), (lag, T_lag))
    T_lag > 0.0 && return (1 - T_lead / T_lag) * y0
    T_lead > 0.0 && error("AVR of $name has $lead = $T_lead with $lag = 0")
    return y0
end
