# `τm0` comes from the voltage and the current of the bus. It is another number than `P0` only for a
# voltage of zero or a value that is not a number.
function _check_start_torque(static::PSY.StaticInjection, τm0, P0, Vm)
    isapprox(τm0, P0; atol = STRICT_NLSOLVE_F_TOLERANCE) || throw(
        IS.ConflictingInputsError(
            "Device $(PSY.get_name(static)): the power flow gives an active power of $P0 per unit and a voltage of $Vm per unit at its bus, and the machine starts with $τm0 per unit. Correct the power of the device or the voltage of its bus.",
        ),
    )
    return
end

# Voltage and current at the terminal in the dq frame, and torque, of a machine at rest
function _get_dq_start(δ, V, I, R)
    V_d, V_q = ri_dq(δ) * [real(V); imag(V)]
    I_d, I_q = ri_dq(δ) * [real(I); imag(I)]
    return V_d, V_q, I_d, I_q, real(V * conj(I)) + R * abs2(I)
end

"""
Initialitation of model of 0-state synchronous (classic model) machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.BaseMachine, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Machine Data
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    #Assumption of Classical Machine: Xq = Xd_p
    Xd_p = PSY.get_Xd_p(machine)

    δ0 = angle(V + (R + Xd_p * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))
    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    Vf0 = V_q + R * I_q + Xd_p * I_d
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Not necessary to update Vf for AVR in Base Machine. Update eq_p:
    PSY.set_eq_p!(machine, Vf0)
    inner_vars[Vf_var] = Vf0
    return
end

"""
Initialitation of model of 2-state (One d- and One q-) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.OneDOneQMachine, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Machine Data
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)

    #States of OneDOneQMachine are [1] eq_p and [2] ed_p
    δ0 = angle(V + (R + Xq * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))
    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0, eq_p, ed_p
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    Vf0 = V_q + R * I_q + Xd * I_d
    eq_p0 = Vf0 - (Xd - Xd_p) * I_d
    ed_p0 = (Xq - Xq_p) * I_q
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Update Vf for AVR in OneDOneQ Machine.
    inner_vars[Vf_var] = Vf0
    #Update eq_p and ed_p for Machine
    machine_ix = get_local_state_ix(dynamic_device, PSY.OneDOneQMachine)
    machine_states = @view device_states[machine_ix]
    machine_states[1] = eq_p0 #eq_p
    machine_states[2] = ed_p0 #ed_p
    return
end

"""
Initialitation of model of 6-state (SauerPai) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.SauerPaiMachine, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Machine Data
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xl = PSY.get_Xl(machine)

    #States of SauerPaiMachine are [1] ψq, [2] ψd, [3] eq_p, [4] ed_p, [5] ψd_pp and [6] ψq_pp
    δ0 = angle(V + (R + Xq * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))
    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0, eq_p, ed_p
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    ψq0 = -V_d - R * I_d
    ψd0 = V_q + R * I_q
    Vf0 = ψd0 + Xd * I_d
    eq_p0 = Vf0 - (Xd - Xd_p) * I_d
    ed_p0 = (Xq - Xq_p) * I_q
    ψd_pp0 = eq_p0 - (Xd_p - Xl) * I_d
    ψq_pp0 = -ed_p0 - (Xq_p - Xl) * I_q
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Update Vf for AVR in OneDOneQ Machine.
    inner_vars[Vf_var] = Vf0
    #Update states for Machine
    machine_ix = get_local_state_ix(dynamic_device, PSY.SauerPaiMachine)
    machine_states = @view device_states[machine_ix]
    machine_states[1] = ψq0 #ψq
    machine_states[2] = ψd0 #ψd
    machine_states[3] = eq_p0 #eq_p
    machine_states[4] = ed_p0 #ed_p
    machine_states[5] = ψd_pp0 #eq_pp
    machine_states[6] = ψq_pp0 #ed_pp
    #Update fluxes inner vars
    inner_vars[ψq_var] = ψq0
    inner_vars[ψd_var] = ψd0
    return
end

"""
Initialitation of model of 6-state (Marconato) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.MarconatoMachine, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Machine Data
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    T_AA = PSY.get_T_AA(machine)
    Td0_p = PSY.get_Td0_p(machine)
    γd = PSY.get_γd(machine)
    γq = PSY.get_γq(machine)

    #States of MarconatoMachine are [1] ψq, [2] ψd, [3] eq_p, [4] ed_p, [5] eq_pp and [6] ed_pp
    δ0 = angle(V + (R + Xq * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))
    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0, eq_p, ed_p
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    ψq0 = -V_d - R * I_d
    ψd0 = V_q + R * I_q
    Vf0 = ψd0 + Xd * I_d
    eq_p0 = Vf0 * (1 - T_AA / Td0_p) - (Xd - Xd_p - γd) * I_d
    ed_p0 = (Xq - Xq_p - γq) * I_q
    eq_pp0 = Vf0 - (Xd - Xd_pp) * I_d
    ed_pp0 = (Xq - Xq_pp) * I_q
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Update Vf for AVR in OneDOneQ Machine.
    inner_vars[Vf_var] = Vf0
    #Update states for Machine
    machine_ix = get_local_state_ix(dynamic_device, PSY.MarconatoMachine)
    machine_states = @view device_states[machine_ix]
    machine_states[1] = ψq0 #ψq
    machine_states[2] = ψd0 #ψd
    machine_states[3] = eq_p0 #eq_p
    machine_states[4] = ed_p0 #ed_p
    machine_states[5] = eq_pp0 #eq_pp
    machine_states[6] = ed_pp0 #ed_pp
    #Update fluxes inner vars
    inner_vars[ψq_var] = ψq0
    inner_vars[ψd_var] = ψd0
    return
end

"""
Initialitation of model of 4-state (Simple Marconato) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.SimpleMarconatoMachine, S, A, TG, P},
    },
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Machine Data
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    T_AA = PSY.get_T_AA(machine)
    Td0_p = PSY.get_Td0_p(machine)
    γd = PSY.get_γd(machine)
    γq = PSY.get_γq(machine)

    #States of SimpleMarconatoMachine are [1] eq_p, [2] ed_p, [3] eq_pp and [4] ed_pp
    δ0 = angle(V + (R + Xq * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))
    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0, eq_p, ed_p
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    Vf0 = V_q + R * I_q + Xd * I_d
    eq_p0 = Vf0 * (1 - T_AA / Td0_p) - (Xd - Xd_p - γd) * I_d
    ed_p0 = (Xq - Xq_p - γq) * I_q
    eq_pp0 = Vf0 - (Xd - Xd_pp) * I_d
    ed_pp0 = (Xq - Xq_pp) * I_q
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Update Vf for AVR in OneDOneQ Machine.
    inner_vars[Vf_var] = Vf0
    #Update eq_p and ed_p for Machine
    machine_ix = get_local_state_ix(dynamic_device, PSY.SimpleMarconatoMachine)
    machine_states = @view device_states[machine_ix]
    machine_states[1] = eq_p0 #eq_p
    machine_states[2] = ed_p0 #ed_p
    machine_states[3] = eq_pp0 #eq_pp
    machine_states[4] = ed_pp0 #ed_pp
    return
end

"""
Initialitation of model of 6-state (Anderson-Fouad) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.AndersonFouadMachine, S, A, TG, P},
    },
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Machine Data
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)

    #States of Anderson-Fouad are [1] ψq, [2] ψd, [3] eq_p, [4] ed_p, [5] eq_pp and [6] ed_pp
    δ0 = angle(V + (R + Xq * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))

    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0, eq_p, ed_p
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    ψq0 = -V_d - R * I_d
    ψd0 = V_q + R * I_q
    Vf0 = ψd0 + Xd * I_d
    eq_p0 = Vf0 - (Xd - Xd_p) * I_d
    ed_p0 = (Xq - Xq_p) * I_q
    eq_pp0 = Vf0 - (Xd - Xd_pp) * I_d
    ed_pp0 = (Xq - Xq_pp) * I_q
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Update Vf for AVR in OneDOneQ Machine.
    inner_vars[Vf_var] = Vf0
    #Update states for Machine
    machine_ix = get_local_state_ix(dynamic_device, PSY.AndersonFouadMachine)
    machine_states = @view device_states[machine_ix]
    machine_states[1] = ψq0 #ψq
    machine_states[2] = ψd0 #ψd
    machine_states[3] = eq_p0 #eq_p
    machine_states[4] = ed_p0 #ed_p
    machine_states[5] = eq_pp0 #eq_pp
    machine_states[6] = ed_pp0 #ed_pp
    #Update fluxes inner vars
    inner_vars[ψq_var] = ψq0
    inner_vars[ψd_var] = ψd0
    return
end

"""
Initialitation of model of 4-state (Simple Anderson-Fouad) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.SimpleAFMachine, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)

    #States of SimpleAndersonFouad are [1] eq_p, [2] ed_p, [3] eq_pp and [4] ed_pp
    δ0 = angle(V + (R + Xq * 1im) * I)
    ω0 = 1.0
    τm0 = real(V * conj(I))
    _check_start_torque(static, τm0, P0, Vm)
    #To solve: δ, τm, Vf0, eq_p, ed_p
    V_d, V_q, I_d, I_q, τe0 = _get_dq_start(δ0, V, I, R)
    Vf0 = V_q + R * I_q + Xd * I_d
    eq_p0 = Vf0 - (Xd - Xd_p) * I_d
    ed_p0 = (Xq - Xq_p) * I_q
    eq_pp0 = Vf0 - (Xd - Xd_pp) * I_d
    ed_pp0 = (Xq - Xq_pp) * I_q
    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = ω0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τe0
    inner_vars[τm_var] = τe0
    #Update Vf for AVR in OneDOneQ Machine.
    inner_vars[Vf_var] = Vf0
    #Update eq_p and ed_p for Machine
    machine_ix = get_local_state_ix(dynamic_device, PSY.SimpleAFMachine)
    machine_states = @view device_states[machine_ix]
    machine_states[1] = eq_p0 #eq_p
    machine_states[2] = ed_p0 #ed_p
    machine_states[3] = eq_pp0 #eq_pp
    machine_states[4] = ed_pp0 #ed_pp
    return
end

function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: Union{PSY.RoundRotorQuadratic, PSY.RoundRotorExponential},
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = Xd_pp
    Xl = PSY.get_Xl(machine)
    # Initialization doesn't consider saturation
    #Sat_A, Sat_B = PSY.get_saturation_coeffs(machine)
    γ_qd = PSY.get_γ_qd(machine)

    ## Initialization ##
    ## Fluxes
    ψ_pp0 = V + (R + Xd_pp * 1im) * I
    ψ_pp0_ang = angle(ψ_pp0)
    ψ_pp0_abs = abs(ψ_pp0)
    Se0 = saturation_function(machine, ψ_pp0_abs)
    ## Angles
    _a = ψ_pp0_abs * (Se0 * γ_qd + 1.0)
    _b = (Xq_pp - Xq) * abs(I)
    θ_It = ψ_pp0_ang - angle(I)
    δ0 = ψ_pp0_ang + atan(-_b * cos(θ_It), _a - _b * sin(θ_It))
    #Fluxes
    ψ_pp0_dq = ri_dq(δ0 + pi / 2) * [real(ψ_pp0); imag(ψ_pp0)]
    ψd_pp0 = ψ_pp0_dq[1]
    ψq_pp0 = -ψ_pp0_dq[2]
    ## Currents
    I_d0, I_q0 = ri_dq(δ0) * [real(I); imag(I)]
    ## Voltages and Fluxes
    V_d0, V_q0 = ri_dq(δ0) * [V_R; V_I]
    ψq_pp0 = V_d0 + R * I_d0 - Xq_pp * I_q0
    ψd_pp0 = V_q0 + I_d0 * Xd_pp + I_q0 * R
    # States
    ## External Variables
    τm0 = I_d0 * (V_d0 + I_d0 * R) + I_q0 * (V_q0 + I_q0 * R)
    Vf0 = I_d0 * (Xd - Xd_pp) + ψd_pp0 * (Se0 + 1.0)
    ## States
    eq_p0 = I_d0 * (Xd_p - Xd) - Se0 * ψd_pp0 + Vf0
    ed_p0 = I_q0 * (Xq - Xq_p) - Se0 * γ_qd * ψq_pp0
    ψ_kd0 = -I_d0 * (Xd - Xl) - Se0 * ψd_pp0 + Vf0
    ψ_kq0 = I_q0 * (Xq - Xl) - Se0 * γ_qd * ψq_pp0

    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = 1.0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τm0
    inner_vars[τm_var] = τm0
    #Update Vf for AVR in GENROU Machine.
    inner_vars[Vf_var] = Vf0
    #Update Xad_Ifd for AVR in GENROU Machine
    inner_vars[Xad_Ifd_var] = Vf0
    #Update states for Machine
    machine_ix = get_local_state_ix(dynamic_device, typeof(machine))
    machine_states = @view device_states[machine_ix]
    machine_states[1] = eq_p0 #eq_p
    machine_states[2] = ed_p0 #ed_p
    machine_states[3] = ψ_kd0 #ψ_kd
    machine_states[4] = ψ_kq0 #ψ_kq
    return
end

function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.SalientPoleQuadratic, S, A, TG, P},
    },
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = Xd_pp
    Xl = PSY.get_Xl(machine)
    γ_d1 = PSY.get_γ_d1(machine)
    γ_q1 = PSY.get_γ_q1(machine)

    ## Initialization ##
    E = V + (R + Xq * 1im) * I
    δ0 = angle(E)
    ## Currents
    I_d0, I_q0 = ri_dq(δ0) * [real(I); imag(I)]
    ## Voltages and fluxes
    V_d0, V_q0 = ri_dq(δ0) * [V_R; V_I]
    ψ_d0 = V_q0 + R * I_q0
    ψ_q0 = -V_d0 - R * I_d0
    ψd_pp0 = V_q0 + I_d0 * Xd_pp + I_q0 * R
    # States
    ψq_pp0 = -(V_d0 + R * I_d0 - Xq_pp * I_q0)
    eq_p0 = (1 / (γ_d1 + γ_q1)) * (ψd_pp0 + I_d0 * (Xd_p - Xl) * γ_q1)
    ψ_kd0 = eq_p0 - I_d0 * (Xd_p - Xl)
    ## External Variables
    τm0 = ψ_d0 * I_q0 - ψ_q0 * I_d0
    Se0 = saturation_function(machine, eq_p0)
    Vf0 = eq_p0 + I_d0 * (Xd - Xd_p) + Se0 * eq_p0

    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = 1.0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τm0
    inner_vars[τm_var] = τm0
    #Update Vf for AVR in GENSAL Machine.
    inner_vars[Vf_var] = Vf0
    #Update Xad_Ifd for AVR in GENSAL Machine
    inner_vars[Xad_Ifd_var] = Vf0
    #Update states for Machine
    machine_ix = get_local_state_ix(dynamic_device, typeof(machine))
    machine_states = @view device_states[machine_ix]
    machine_states[1] = eq_p0 #eq_p
    machine_states[2] = ψ_kd0 #ψ_kd
    machine_states[3] = ψq_pp0 #ψq_pp
    return
end

function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.SalientPoleExponential, S, A, TG, P},
    },
    inner_vars::AbstractVector,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}

    #PowerFlow Data

    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = Xd_pp
    Xl = PSY.get_Xl(machine)
    γ_d1 = PSY.get_γ_d1(machine)
    γ_q1 = PSY.get_γ_q1(machine)
    γ_qd = (Xq - Xl) / (Xd - Xl)

    ## Initialization ##
    ## Fluxes
    ψ_pp0 = V + (R + Xd_pp * 1im) * I
    ψ_pp0_ang = angle(ψ_pp0)
    ψ_pp0_abs = abs(ψ_pp0)
    Se0 = saturation_function(machine, ψ_pp0_abs)
    ## Angles
    _a = ψ_pp0_abs * (Se0 * γ_qd + 1.0)
    _b = (Xq_pp - Xq) * abs(I)
    θ_It = ψ_pp0_ang - angle(I)
    δ0 = ψ_pp0_ang + atan(-_b * cos(θ_It), _a - _b * sin(θ_It))
    #Fluxes
    ψ_pp0_dq = ri_dq(δ0 + pi / 2) * [real(ψ_pp0); imag(ψ_pp0)]
    ψd_pp0 = ψ_pp0_dq[1]
    ψq_pp0 = -ψ_pp0_dq[2]
    ## Currents
    I_d0, I_q0 = ri_dq(δ0) * [real(I); imag(I)]
    ## Voltages and Fluxes
    V_d0, V_q0 = ri_dq(δ0) * [V_R; V_I]
    ψq_pp0 = V_d0 + R * I_d0 - Xq_pp * I_q0
    ψd_pp0 = V_q0 + I_d0 * Xd_pp + I_q0 * R
    ψ_d0 = V_q0 + R * I_q0
    ψ_q0 = -V_d0 - R * I_d0
    # States
    eq_p0 = (1 / (γ_d1 + γ_q1)) * (ψd_pp0 + I_d0 * (Xd_p - Xl) * γ_q1)
    ψ_kd0 = eq_p0 - I_d0 * (Xd_p - Xl)
    ## External Variables
    τm0 = ψ_d0 * I_q0 - ψ_q0 * I_d0
    Vf0 = eq_p0 + I_d0 * (Xd - Xd_p) + ψd_pp0 * Se0

    #Update terminal voltages
    inner_vars[VR_gen_var] = V_R
    inner_vars[VI_gen_var] = V_I
    #Update δ and ω of Shaft. Works for every Shaft.
    shaft_ix = get_local_state_ix(dynamic_device, S)
    shaft_states = @view device_states[shaft_ix]
    shaft_states[1] = δ0 #δ
    shaft_states[2] = 1.0 #ω
    #Update Mechanical and Electrical Torque on Generator
    inner_vars[τe_var] = τm0
    inner_vars[τm_var] = τm0
    #Update Vf for AVR in GENSAL Machine.
    inner_vars[Vf_var] = Vf0
    #Update Xad_Ifd for AVR in GENSAL Machine
    inner_vars[Xad_Ifd_var] = Vf0
    #Update states for Machine
    machine_ix = get_local_state_ix(dynamic_device, typeof(machine))
    machine_states = @view device_states[machine_ix]
    machine_states[1] = eq_p0 #eq_p
    machine_states[2] = ψ_kd0 #ψ_kd
    machine_states[3] = ψq_pp0 #ψq_pp
    return
end

function _check_machine_parameters(name, machine::SaturatedMachine)
    Xl, Xd_pp, Xd_p, Xd = PSY.get_Xl(machine),
    PSY.get_Xd_pp(machine),
    PSY.get_Xd_p(machine),
    PSY.get_Xd(machine)
    Xq_pp, Xq_p, Xq = PSY.get_Xq_pp(machine), PSY.get_Xq_p(machine), PSY.get_Xq(machine)
    Xl <= Xd_pp < Xd_p <= Xd && Xl <= Xq_pp < Xq_p <= Xq || throw(
        IS.ConflictingInputsError(
            "The machine of $name must have Xl <= Xd_pp < Xd_p <= Xd and Xl <= Xq_pp < Xq_p <= Xq. It has Xl = $Xl, d axis $((Xd_pp, Xd_p, Xd)) and q axis $((Xq_pp, Xq_p, Xq))",
        ),
    )
    PSY.get_Td0_p(machine) > 0.0 ||
        throw(IS.ConflictingInputsError("The machine of $name must have Td0_p above zero"))
    return
end

_start_dampers(machine::PSY.GENTPJ, eq_p, ed_p, i_d, i_q) = (
    eq_p - (PSY.get_Xd_p(machine) - PSY.get_Xd_pp(machine)) * i_d,
    ed_p + (PSY.get_Xq_p(machine) - PSY.get_Xq_pp(machine)) * i_q,
)
_start_dampers(machine::PSY.GENQEC, eq_p, ed_p, i_d, i_q) =
    (
        eq_p - (PSY.get_Xd_p(machine) - PSY.get_Xl(machine)) * i_d,
        ed_p + (PSY.get_Xq_p(machine) - PSY.get_Xl(machine)) * i_q,
    )

# The terminal gives the air-gap flux, so the start needs no iteration
function initialize_mach_shaft!(
    device_states,
    static::PSY.StaticInjection,
    op::OperatingPoint,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: SaturatedMachine,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    _check_machine_parameters(PSY.get_name(dynamic_device), machine)
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    V = Vm * cis(θ)
    I = conj(complex(P0, Q0) / V)
    # With the q axis on the voltage, the flux has the same magnitude
    I_V = I * cis(-θ)
    Sat = _saturation(machine, _saturating_flux(machine, (0.0, Vm), -imag(I_V), real(I_V)))
    Sd, Sq = _saturation_factors(machine, Sat)
    R, Xl = PSY.get_R(machine), PSY.get_Xl(machine)
    δ = angle(V + complex(R, Xl + (PSY.get_Xq(machine) - Xl) / Sq) * I)
    V_q, V_d = reim(V * cis(-δ)) .* (1, -1)
    i_q, i_d = reim(I * cis(-δ)) .* (1, -1)

    eq_pp = V_q + R * i_q + (Xl + (PSY.get_Xd_pp(machine) - Xl) / Sd) * i_d
    eq_p = eq_pp + (PSY.get_Xd_p(machine) - PSY.get_Xd_pp(machine)) / Sd * i_d
    ed_p = (PSY.get_Xq(machine) - PSY.get_Xq_p(machine)) / Sq * i_q
    dampers = _start_dampers(machine, eq_p, ed_p, i_d / Sd, i_q / Sq)
    states = (eq_p, ed_p, dampers..., Sat)
    Vf = _machine_field_current(machine, states, i_d)
    τ = V_d * i_d + V_q * i_q + R * (i_d^2 + i_q^2)

    device_states[get_local_state_ix(dynamic_device, M)] .= states
    shaft_states = @view device_states[get_local_state_ix(dynamic_device, S)]
    shaft_states[1] = δ
    shaft_states[2] = 1.0
    inner_vars[VR_gen_var] = real(V)
    inner_vars[VI_gen_var] = imag(V)
    inner_vars[τe_var] = τ
    inner_vars[τm_var] = τ
    inner_vars[Vf_var] = Vf
    inner_vars[Xad_Ifd_var] = Vf
    return
end
