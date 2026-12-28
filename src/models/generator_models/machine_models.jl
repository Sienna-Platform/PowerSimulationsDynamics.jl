function mass_matrix_machine_entries!(
    mass_matrix,
    machine::M,
    global_index::Base.ImmutableDict{Symbol, Int64},
) where {M <: PSY.SynchronousMachineDynamics}
    @debug "Using default mass matrix entries $M"
end

#####################################################
######### Stator currents and electric torque #######
#####################################################

# Return `i_d`, `i_q` and the electric torque from the states of the machine and its terminal
# voltage. The machine equations use them, and the controls that read the torque.

function _stator_currents(machine::PSY.BaseMachine, _, V_dq)
    R = PSY.get_R(machine)
    Xd_p = PSY.get_Xd_p(machine)
    eq_p = PSY.get_eq_p(machine)
    i_d = (1.0 / (R^2 + Xd_p^2)) * (Xd_p * (eq_p - V_dq[2]) - R * V_dq[1])  #15.36
    i_q = (1.0 / (R^2 + Xd_p^2)) * (Xd_p * V_dq[1] + R * (eq_p - V_dq[2])) #15.36
    τ_e = (V_dq[1] + R * i_d) * i_d + (V_dq[2] + R * i_q) * i_q      #15.35
    return i_d, i_q, τ_e
end

function _stator_currents(machine::PSY.OneDOneQMachine, states, V_dq)
    eq_p, ed_p = states[1], states[2]
    R = PSY.get_R(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    i_d = (1.0 / (R^2 + Xd_p * Xq_p)) * (Xq_p * (eq_p - V_dq[2]) + R * (ed_p - V_dq[1]))  #15.32
    i_q = (1.0 / (R^2 + Xd_p * Xq_p)) * (-Xd_p * (ed_p - V_dq[1]) + R * (eq_p - V_dq[2]))  #15.32
    τ_e = (V_dq[1] + R * i_d) * i_d + (V_dq[2] + R * i_q) * i_q      #15.35
    return i_d, i_q, τ_e
end

function _stator_currents(machine::PSY.SauerPaiMachine, states, V_dq)
    ψq, ψd, eq_p, ed_p, ψd_pp, ψq_pp = states
    γ_d1 = PSY.get_γ_d1(machine)
    γ_q1 = PSY.get_γ_q1(machine)
    i_d = (1.0 / PSY.get_Xd_pp(machine)) * (γ_d1 * eq_p - ψd + (1 - γ_d1) * ψd_pp)      #15.15
    i_q = (1.0 / PSY.get_Xq_pp(machine)) * (-γ_q1 * ed_p - ψq + (1 - γ_q1) * ψq_pp)     #15.15
    τ_e = ψd * i_q - ψq * i_d               #15.6
    return i_d, i_q, τ_e
end

function _stator_currents(
    machine::Union{PSY.MarconatoMachine, PSY.AndersonFouadMachine},
    states,
    V_dq,
)
    ψq, ψd, eq_pp, ed_pp = states[1], states[2], states[5], states[6]
    i_d = (1.0 / PSY.get_Xd_pp(machine)) * (eq_pp - ψd)      #15.18
    i_q = (1.0 / PSY.get_Xq_pp(machine)) * (-ed_pp - ψq)     #15.18
    τ_e = ψd * i_q - ψq * i_d               #15.6
    return i_d, i_q, τ_e
end

# Subtransient flux of the machines with saturation. The state of the quadratic salient pole machine
# has the opposite sign.
function _subtransient_flux(
    machine::Union{PSY.RoundRotorQuadratic, PSY.RoundRotorExponential},
    states,
)
    eq_p, ed_p, ψ_kd, ψ_kq = states
    γ_d1 = PSY.get_γ_d1(machine)
    γ_q1 = PSY.get_γ_q1(machine)
    Xd_p_Xl = PSY.get_Xd_p(machine) - PSY.get_Xl(machine)
    ψd_pp = γ_d1 * eq_p + PSY.get_γ_d2(machine) * Xd_p_Xl * ψ_kd
    return ψd_pp, γ_q1 * ed_p + ψ_kq * (1 - γ_q1)
end

function _subtransient_flux(machine::PSY.SalientPoleQuadratic, states)
    eq_p, ψ_kd, ψq_pp = states
    return PSY.get_γ_d1(machine) * eq_p + PSY.get_γ_q1(machine) * ψ_kd, -ψq_pp
end

function _subtransient_flux(machine::PSY.SalientPoleExponential, states)
    eq_p, ψ_kd, ψq_pp = states
    return PSY.get_γ_d1(machine) * eq_p + PSY.get_γ_q1(machine) * ψ_kd, ψq_pp
end

function _stator_currents(
    machine::Union{
        PSY.RoundRotorQuadratic,
        PSY.RoundRotorExponential,
        PSY.SalientPoleQuadratic,
        PSY.SalientPoleExponential,
    },
    states,
    V_dq,
)
    ψd_pp, ψq_pp = _subtransient_flux(machine, states)
    R = PSY.get_R(machine)
    # The two subtransient reactances are equal
    X_pp = PSY.get_Xd_pp(machine)
    i_d = (1.0 / (R^2 + X_pp^2)) * (-R * (V_dq[1] - ψq_pp) + X_pp * (-V_dq[2] + ψd_pp))
    i_q = (1.0 / (R^2 + X_pp^2)) * (X_pp * (V_dq[1] - ψq_pp) + R * (-V_dq[2] + ψd_pp))
    τ_e = i_d * (V_dq[1] + i_d * R) + i_q * (V_dq[2] + i_q * R)
    return i_d, i_q, τ_e
end

function _stator_currents(
    machine::Union{PSY.SimpleMarconatoMachine, PSY.SimpleAFMachine},
    states,
    V_dq,
)
    eq_pp, ed_pp = states[3], states[4]
    R = PSY.get_R(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    i_d =
        (1.0 / (R^2 + Xd_pp * Xq_pp)) * (Xq_pp * (eq_pp - V_dq[2]) + R * (ed_pp - V_dq[1]))      #15.25
    i_q =
        (1.0 / (R^2 + Xd_pp * Xq_pp)) * (-Xd_pp * (ed_pp - V_dq[1]) + R * (eq_pp - V_dq[2]))      #15.25
    τ_e = (V_dq[1] + R * i_d) * i_d + (V_dq[2] + R * i_q) * i_q               #15.6
    return i_d, i_q, τ_e
end

#####################################################
################### Field current ###################
#####################################################

# Return the field current `Xad Ifd` from the states of the machine and `i_d`. It has the base of
# the field voltage, so the two are equal in steady state. The model of the machine is
# `T'd0 dE/dt = vf - Xad Ifd`, where E is the scaled flux of the field winding.

# The classic machine has no field winding
_machine_field_current(::PSY.BaseMachine, _, i_d) = zero(i_d)

_machine_field_current(
    machine::Union{PSY.OneDOneQMachine, PSY.SimpleAFMachine},
    states,
    i_d,
) = states[1] + (PSY.get_Xd(machine) - PSY.get_Xd_p(machine)) * i_d
_machine_field_current(machine::PSY.AndersonFouadMachine, states, i_d) =
    states[3] + (PSY.get_Xd(machine) - PSY.get_Xd_p(machine)) * i_d

function _machine_field_current(machine::PSY.SauerPaiMachine, states, i_d)
    eq_p, ψd_pp = states[3], states[5]
    # The current `i_d` minus that of the damper winding
    i_net = PSY.get_γ_d1(machine) * i_d + PSY.get_γ_d2(machine) * (eq_p - ψd_pp)
    return eq_p + (PSY.get_Xd(machine) - PSY.get_Xd_p(machine)) * i_net
end

_machine_field_current(machine::PSY.MarconatoMachine, states, i_d) =
    _marconato_field_current(machine, states[3], i_d)
_machine_field_current(machine::PSY.SimpleMarconatoMachine, states, i_d) =
    _marconato_field_current(machine, states[1], i_d)

# The state e'q does not have the part `T_AA / T'd0` of the field flux
function _marconato_field_current(machine, eq_p, i_d)
    Xd, Xd_p, γd = PSY.get_Xd(machine), PSY.get_Xd_p(machine), PSY.get_γd(machine)
    scale = 1.0 - PSY.get_T_AA(machine) / PSY.get_Td0_p(machine)
    return (eq_p + (Xd - Xd_p - γd) * i_d) / scale
end

"""
Add the derivative of the current of the machine, divided by the base speed, to the balance of its
bus. The currents are linear in the states, so `_stator_currents` also gives their derivatives.
"""
function mdl_current_derivative!(
    balance_r,
    balance_i,
    device_states,
    output_ode,
    dynamic_device::DynamicWrapper{<:PSY.DynamicGenerator{M}},
) where {M <: StatorFluxMachine}
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, M)
    δ_ix = first(get_input_port_ix(dynamic_device, M))
    i_d, i_q, _ = _stator_currents(machine, view(device_states, local_ix), nothing)
    di_d, di_q, _ = _stator_currents(machine, view(output_ode, local_ix), nothing)
    dδ = output_ode[δ_ix]

    # The dq frame turns with δ. This is `dq_ri` without its matrix.
    s, c = sincos(device_states[δ_ix])
    dI_r = s * (di_d - dδ * i_q) + c * (di_q + dδ * i_d)
    dI_i = s * (di_q + dδ * i_d) - c * (di_d - dδ * i_q)

    ωb = 2 * π * get_system_base_frequency(dynamic_device)
    scale = PSY.get_base_power(dynamic_device) / get_system_base_power(dynamic_device) / ωb
    balance_r[1] += scale * dI_r
    balance_i[1] += scale * dI_i
    return
end

"""
Current that the machine gives to the network, for the exciters that use it. It is a phasor in the
frame of the network, per unit of the machine.
"""
function _terminal_current(
    device_states,
    inner_vars,
    dynamic_device::DynamicWrapper{<:PSY.DynamicGenerator{M}},
) where {M <: PSY.SynchronousMachineDynamics}
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    machine_states = @view device_states[get_local_state_ix(dynamic_device, M)]
    V_R, V_I = inner_vars[VR_gen_var], inner_vars[VI_gen_var]
    # These are `ri_dq` and `dq_ri` without their matrices
    s, c = sincos(device_states[first(get_input_port_ix(dynamic_device, M))])
    V_dq = (s * V_R - c * V_I, c * V_R + s * V_I)
    i_d, i_q, _ = _stator_currents(machine, machine_states, V_dq)
    return complex(s * i_d + c * i_q, s * i_q - c * i_d)
end

"""
Model of 0-state synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.BaseMachine, S, A, TG, P}},
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)
    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.BaseMachine)
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, device_states, V_dq)

    #Update inner_vars
    inner_vars[τe_var] = τ_e #Model assume ω approx 1.0

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 2-state (One d- and One q-) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.OneDOneQMachine, S, A, TG, P}},
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.OneDOneQMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    eq_p = internal_states[1]
    ed_p = internal_states[2]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.OneDOneQMachine)
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Td0_p = PSY.get_Td0_p(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, internal_states, V_dq)

    #Compute ODEs
    output_ode[local_ix[1]] = (1.0 / Td0_p) * (-eq_p - (Xd - Xd_p) * i_d + Vf)     #15.29 eq_p
    output_ode[local_ix[2]] = (1.0 / Tq0_p) * (-ed_p + (Xq - Xq_p) * i_q)          #15.30 ed_p

    #Update inner_vars
    inner_vars[τe_var] = τ_e #Model assume ω approx 1.0

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 6-state (SauerPaiMachine) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.SauerPaiMachine, S, A, TG, P}},
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)
    f0 = get_system_base_frequency(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.SauerPaiMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    ψq = internal_states[1]
    ψd = internal_states[2]
    eq_p = internal_states[3]
    ed_p = internal_states[4]
    ψd_pp = internal_states[5]
    ψq_pp = internal_states[6]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.SauerPaiMachine)
    δ = device_states[external_ix[1]]
    ω = device_states[external_ix[2]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xl = PSY.get_Xl(machine)
    Td0_p = PSY.get_Td0_p(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    γ_d1 = PSY.get_γ_d1(machine)
    γ_q1 = PSY.get_γ_q1(machine)
    γ_d2 = PSY.get_γ_d2(machine)
    γ_q2 = PSY.get_γ_q2(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, internal_states, V_dq)

    #Compute ODEs
    output_ode[local_ix[1]] = 2 * π * f0 * (R * i_q - ω * ψd + V_dq[2])                        #15.9 ψq
    output_ode[local_ix[2]] = 2 * π * f0 * (R * i_d + ω * ψq + V_dq[1])                        #15.9 ψd
    output_ode[local_ix[3]] =
        (1.0 / Td0_p) *
        (-eq_p - (Xd - Xd_p) * (i_d - γ_d2 * ψd_pp - (1 - γ_d1) * i_d + γ_d2 * eq_p) + Vf)     #15.13 eq_p
    output_ode[local_ix[4]] =
        (1.0 / Tq0_p) *
        (-ed_p + (Xq - Xq_p) * (i_q - γ_q2 * ψq_pp - (1 - γ_q1) * i_q - γ_q2 * ed_p))          #15.13 ed_p
    output_ode[local_ix[5]] = (1.0 / Td0_pp) * (-ψd_pp + eq_p - (Xd_p - Xl) * i_d)        #15.13 ψd_pp
    output_ode[local_ix[6]] = (1.0 / Tq0_pp) * (-ψq_pp - ed_p - (Xq_p - Xl) * i_q)        #15.13 ψq_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 6-state (MarconatoMachine) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.MarconatoMachine, S, A, TG, P}},
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)
    f0 = get_system_base_frequency(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.MarconatoMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    ψq = internal_states[1]
    ψd = internal_states[2]
    eq_p = internal_states[3]
    ed_p = internal_states[4]
    eq_pp = internal_states[5]
    ed_pp = internal_states[6]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.MarconatoMachine)
    δ = device_states[external_ix[1]]
    ω = device_states[external_ix[2]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    Td0_p = PSY.get_Td0_p(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    T_AA = PSY.get_T_AA(machine)
    γd = PSY.get_γd(machine)
    γq = PSY.get_γq(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, internal_states, V_dq)

    #Compute ODEs
    output_ode[local_ix[1]] = 2 * π * f0 * (R * i_q - ω * ψd + V_dq[2])                        #15.9 ψq
    output_ode[local_ix[2]] = 2 * π * f0 * (R * i_d + ω * ψq + V_dq[1])                        #15.9 ψd
    output_ode[local_ix[3]] =
        ((1.0 / Td0_p) * (-eq_p - (Xd - Xd_p - γd) * i_d + (1 - (T_AA / Td0_p)) * Vf))                             #15.16 eq_p
    output_ode[local_ix[4]] = (1.0 / Tq0_p) * (-ed_p + (Xq - Xq_p - γq) * i_q)             #15.16 ed_p
    output_ode[local_ix[5]] =
        ((1.0 / Td0_pp) * (-eq_pp + eq_p - (Xd_p - Xd_pp + γd) * i_d + (T_AA / Td0_p) * Vf))       #15.16 eq_pp
    output_ode[local_ix[6]] = (1.0 / Tq0_pp) * (-ed_pp + ed_p + (Xq_p - Xq_pp + γq) * i_q) #15.16 ed_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 4-state (SimpleMarconatoMachine) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.SimpleMarconatoMachine, S, A, TG, P},
    },
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)
    f0 = get_system_base_frequency(dynamic_device)
    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.SimpleMarconatoMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    eq_p = internal_states[1]
    ed_p = internal_states[2]
    eq_pp = internal_states[3]
    ed_pp = internal_states[4]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.SimpleMarconatoMachine)
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    Td0_p = PSY.get_Td0_p(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    T_AA = PSY.get_T_AA(machine)
    γd = PSY.get_γd(machine)
    γq = PSY.get_γq(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, internal_states, V_dq)

    #Compute ODEs
    output_ode[local_ix[1]] =
        ((1.0 / Td0_p) * (-eq_p - (Xd - Xd_p - γd) * i_d + (1 - (T_AA / Td0_p)) * Vf))                             #15.16 eq_p
    output_ode[local_ix[2]] = (1.0 / Tq0_p) * (-ed_p + (Xq - Xq_p - γq) * i_q)             #15.16 ed_p
    output_ode[local_ix[3]] =
        ((1.0 / Td0_pp) * (-eq_pp + eq_p - (Xd_p - Xd_pp + γd) * i_d + (T_AA / Td0_p) * Vf))       #15.16 eq_pp
    output_ode[local_ix[4]] = (1.0 / Tq0_pp) * (-ed_pp + ed_p + (Xq_p - Xq_pp + γq) * i_q) #15.16 ed_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 6-state (AndersonFouadMachine) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.AndersonFouadMachine, S, A, TG, P},
    },
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)
    f0 = get_system_base_frequency(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.AndersonFouadMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    ψq = internal_states[1]
    ψd = internal_states[2]
    eq_p = internal_states[3]
    ed_p = internal_states[4]
    eq_pp = internal_states[5]
    ed_pp = internal_states[6]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.AndersonFouadMachine)
    δ = device_states[external_ix[1]]
    ω = device_states[external_ix[2]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    Td0_p = PSY.get_Td0_p(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, internal_states, V_dq)

    #Compute ODEs
    output_ode[local_ix[1]] = 2 * π * f0 * (R * i_q - ω * ψd + V_dq[2])                        #15.9 ψq
    output_ode[local_ix[2]] = 2 * π * f0 * (R * i_d + ω * ψq + V_dq[1])                        #15.9 ψd
    output_ode[local_ix[3]] = (1.0 / Td0_p) * (-eq_p - (Xd - Xd_p) * i_d + Vf)             #15.19 eq_p
    output_ode[local_ix[4]] = (1.0 / Tq0_p) * (-ed_p + (Xq - Xq_p) * i_q)                  #15.19 ed_p
    output_ode[local_ix[5]] = (1.0 / Td0_pp) * (-eq_pp + eq_p - (Xd_p - Xd_pp) * i_d)      #15.19 eq_pp
    output_ode[local_ix[6]] = (1.0 / Tq0_pp) * (-ed_pp + ed_p + (Xq_p - Xq_pp) * i_q)      #15.19 ed_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 4-state (SimpleAFMachine) synchronous machine in Julia.
Refer to Power System Modelling and Scripting by F. Milano for the equations
"""
function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.SimpleAFMachine, S, A, TG, P}},
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)
    f0 = get_system_base_frequency(dynamic_device)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.SimpleAFMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    eq_p = internal_states[1]
    ed_p = internal_states[2]
    eq_pp = internal_states[3]
    ed_pp = internal_states[4]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.SimpleAFMachine)
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = PSY.get_Xq_pp(machine)
    Td0_p = PSY.get_Td0_p(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric variables
    i_d, i_q, τ_e = _stator_currents(machine, internal_states, V_dq)

    #Compute ODEs
    output_ode[local_ix[1]] = (1.0 / Td0_p) * (-eq_p - (Xd - Xd_p) * i_d + Vf)            #15.19 eq_p
    output_ode[local_ix[2]] = (1.0 / Tq0_p) * (-ed_p + (Xq - Xq_p) * i_q)                 #15.19 ed_p
    output_ode[local_ix[3]] = (1.0 / Td0_pp) * (-eq_pp + eq_p - (Xd_p - Xd_pp) * i_d)     #15.19 eq_pp
    output_ode[local_ix[4]] = (1.0 / Tq0_pp) * (-ed_pp + ed_p + (Xq_p - Xq_pp) * i_q)     #15.19 ed_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [i_d; i_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    h,
    t,
) where {
    M <: Union{PSY.RoundRotorQuadratic, PSY.RoundRotorExponential},
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)

    #Obtain indices for component w/r to device
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, M)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    eq_p = internal_states[1]
    ed_p = internal_states[2]
    ψ_kd = internal_states[3]
    ψ_kq = internal_states[4]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, M)
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var] #E_fd: Field voltage

    #Get parameters
    Td0_p = PSY.get_Td0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_p = PSY.get_Tq0_p(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xq_p = PSY.get_Xq_p(machine)
    Xl = PSY.get_Xl(machine)
    γ_d1 = PSY.get_γ_d1(machine)
    γ_q1 = PSY.get_γ_q1(machine)
    γ_d2 = PSY.get_γ_d2(machine)
    γ_q2 = PSY.get_γ_q2(machine)
    γ_qd = PSY.get_γ_qd(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Additional Fluxes
    ψd_pp, ψq_pp = _subtransient_flux(machine, internal_states)
    ψ_pp = sqrt(ψd_pp^2 + ψq_pp^2)
    #Currents
    I_d, I_q, τ_e = _stator_currents(machine, internal_states, V_dq)
    Se = saturation_function(machine, ψ_pp)
    Xad_Ifd = eq_p + (Xd - Xd_p) * (γ_d1 * I_d - γ_d2 * ψ_kd + γ_d2 * eq_p) + Se * ψd_pp
    Xaq_I1q =
        ed_p + (Xq - Xq_p) * (γ_q2 * ed_p - γ_q2 * ψ_kq - γ_q1 * I_q) + Se * ψq_pp * γ_qd

    #Compute ODEs
    output_ode[local_ix[1]] = (1.0 / Td0_p) * (Vf - Xad_Ifd)                        #2.20b eq_p
    output_ode[local_ix[2]] = (1.0 / Tq0_p) * (-Xaq_I1q)                            #2.21b ed_p
    output_ode[local_ix[3]] = (1.0 / Td0_pp) * (-ψ_kd + eq_p - (Xd_p - Xl) * I_d)   #2.20c ψ_kd
    output_ode[local_ix[4]] = (1.0 / Tq0_pp) * (-ψ_kq + ed_p + (Xq_p - Xl) * I_q)   #2.21c ψ_kq

    #Update inner_vars
    inner_vars[τe_var] = τ_e
    inner_vars[Xad_Ifd_var] = Xad_Ifd

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [I_d; I_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.SalientPoleQuadratic, S, A, TG, P},
    },
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)

    #Obtain indices for component w/r to device
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, typeof(machine))

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    eq_p = internal_states[1]
    ψ_kd = internal_states[2]
    ψq_pp = internal_states[3]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, typeof(machine))
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var] #E_fd: Field voltage

    #Get parameters
    Td0_p = PSY.get_Td0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = Xd_pp
    Xl = PSY.get_Xl(machine)
    γ_d2 = PSY.get_γ_d2(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Currents
    I_d, I_q, τ_e = _stator_currents(machine, internal_states, V_dq)
    Se = saturation_function(machine, eq_p)
    Xad_Ifd =
        eq_p + Se * eq_p + (Xd - Xd_p) * (I_d + γ_d2 * (eq_p - ψ_kd - (Xd_p - Xl) * I_d))

    #Compute ODEs
    output_ode[local_ix[1]] = (1.0 / Td0_p) * (Vf - Xad_Ifd)                        #2.34b eq_p
    output_ode[local_ix[2]] = (1.0 / Td0_pp) * (-ψ_kd + eq_p - (Xd_p - Xl) * I_d)   #2.34c ψ_kd
    output_ode[local_ix[3]] = (1.0 / Tq0_pp) * (-ψq_pp - (Xq - Xq_pp) * I_q)        #2.35b ψq_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e
    inner_vars[Xad_Ifd_var] = Xad_Ifd

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [I_d; I_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicGenerator{PSY.SalientPoleExponential, S, A, TG, P},
    },
    h,
    t,
) where {
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    Sbase = get_system_base_power(dynamic_device)

    #Obtain indices for component w/r to device
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, typeof(machine))

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    eq_p = internal_states[1]
    ψ_kd = internal_states[2]
    ψq_pp = internal_states[3]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, typeof(machine))
    δ = device_states[external_ix[1]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var] #E_fd: Field voltage

    #Get parameters
    Td0_p = PSY.get_Td0_p(machine)
    Td0_pp = PSY.get_Td0_pp(machine)
    Tq0_pp = PSY.get_Tq0_pp(machine)
    Xd = PSY.get_Xd(machine)
    Xq = PSY.get_Xq(machine)
    Xd_p = PSY.get_Xd_p(machine)
    Xd_pp = PSY.get_Xd_pp(machine)
    Xq_pp = Xd_pp
    Xl = PSY.get_Xl(machine)
    γ_d2 = PSY.get_γ_d2(machine)
    γ_qd = (Xq - Xl) / (Xd - Xl)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Additional Fluxes
    ψd_pp, _ = _subtransient_flux(machine, internal_states)
    ψ_pp = sqrt(ψd_pp^2 + ψq_pp^2)

    #Currents
    I_d, I_q, τ_e = _stator_currents(machine, internal_states, V_dq)
    Se = saturation_function(machine, ψ_pp)
    Xad_Ifd =
        eq_p + Se * ψd_pp + (Xd - Xd_p) * (I_d + γ_d2 * (eq_p - ψ_kd - (Xd_p - Xl) * I_d))

    #Compute ODEs
    output_ode[local_ix[1]] = (1.0 / Td0_p) * (Vf - Xad_Ifd)                        #2.34b eq_p
    output_ode[local_ix[2]] = (1.0 / Td0_pp) * (-ψ_kd + eq_p - (Xd_p - Xl) * I_d)   #2.34c ψ_kd
    output_ode[local_ix[3]] =
        (1.0 / Tq0_pp) * (-ψq_pp + (Xq - Xq_pp) * I_q - Se * γ_qd * ψq_pp)        #2.35b ψq_pp

    #Update inner_vars
    inner_vars[τe_var] = τ_e
    inner_vars[Xad_Ifd_var] = Xad_Ifd

    #Compute current from the generator to the grid
    I_RI = (basepower / Sbase) * dq_ri(δ) * [I_d; I_q]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

#Not already implemented:
#=
"""
Model of 5-state (FullOrderMachine) synchronous machine in Julia.
Refer to Power System Dynamics: Stability and Control, by J. Machowski, J. Bialek and J. Bumby,
or Power System Stability and Control by P. Kundur, for the equations
"""

function mdl_machine_ode!(
    device_states,
    output_ode,
inner_vars,
current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.FullMachine, S, A, TG, P}},
    h,
    t,
) where {S <: PSY.Shaft, A <: PSY.ExcitationSystemDynamics, TG <: PSY.TurbineGovernorDynamics, P <: PSY.PowerSystemStabilizerDynamics}

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.FullMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    ψd = internal_states[1]
    ψq = internal_states[2]
    ψf = internal_states[3]
    ψ1d = internal_states[4]
    ψ1q = internal_states[5]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.FullMachine)
    δ = device_states[external_ix[1]]
    ω = device_states[external_ix[2]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]
    #ψd = inner_vars[ψd_var]
    #ψq = inner_vars[ψq_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    R_f = PSY.get_R_f(machine)
    R_1d = PSY.get_R_1d(machine)
    R_1q = PSY.get_R_1q(machine)
    inv_d_fluxlink = PSY.get_inv_d_fluxlink(machine)
    inv_q_fluxlink = PSY.get_inv_q_fluxlink(machine)
    basepower = PSY.get_base_power(dynamic_device)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric currents] using Flux Linkage equations
    i_df1d = inv_d_fluxlink * [ψd; ψf; ψ1d]  #11.18 in Machowski (3.127, 3.130 and 3.131 in Kundur)
    i_q1q = inv_q_fluxlink * [ψq; ψ1q]        #11.19 in Machowski (3.128 and 3.132 in Kundur)

    #Compute ODEs
    output_ode[local_ix[1]] = 2 * pi * f0 * (ψq * ω + R * i_df1d[1] + V_dq[1])  #11.32 in Machowski or 3.120 in Kundur
    output_ode[local_ix[2]] = 2 * pi * f0 * (-ψd * ω + R * i_q1q[1] + V_dq[2])
    output_ode[local_ix[3]] = -R_f * i_df1d[2] + Vf      #11.33 in Machowski or 3.123 in Kundur
    output_ode[local_ix[4]] = -R_1d * i_df1d[3]           #11.33 in Machowski or 3.124 in Kundur
    output_ode[local_ix[5]] = -R_1q * i_q1q[2]            #11.33 in Machowski or 3.125 in Kundur

    #Update stator fluxes and torque
    #ψd = (1.0/ω)*(R*i_q1q[1] + V_dq[2])         #11.32 in Machowski or 3.121 in Kundur
    #ψq = (1.0/ω)*(-R*i_df1d[1] - V_dq[1])       #11.32 in Machowski or 3.120 in Kundur
    τ_e = ψd * i_q1q[1] - ψq * i_df1d[1]            #15.6 in Milano or 3.117 in Kundur

    #Update inner_vars
    inner_vars[τe_var] = τ_e
    inner_vars[ψd_var] = ψd
    inner_vars[ψq_var] = ψq

    #Compute current from the generator to the grid
    I_RI = basepower * dq_ri(δ) * [i_df1d[1]; i_q1q[1]]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end

"""
Model of 3-state (FullOrderMachine) synchronous machine in Julia.
Refer to Power System Dynamics: Stability and Control, by J. Machowski, J. Bialek and J. Bumby,
or Power System Stability and Control by P. Kundur, for the equations
"""

function mdl_machine_ode!(
    device_states,
    output_ode,
inner_vars,
current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{PSY.SimpleFullMachine, S, A, TG, P}},
    h,
    t,
) where {S <: PSY.Shaft, A <: PSY.ExcitationSystemDynamics, TG <: PSY.TurbineGovernorDynamics, P <: PSY.PowerSystemStabilizerDynamics}

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.SimpleFullMachine)

    #Define internal states for component
    internal_states = @view device_states[local_ix]
    ψf = internal_states[1]
    ψ1d = internal_states[2]
    ψ1q = internal_states[3]

    #Obtain external states inputs for component
    external_ix = get_input_port_ix(dynamic_device, PSY.SimpleFullMachine)
    δ = device_states[external_ix[1]]
    ω = device_states[external_ix[2]]

    #Obtain inner variables for component
    V_tR = inner_vars[VR_gen_var]
    V_tI = inner_vars[VI_gen_var]
    Vf = inner_vars[Vf_var]
    ψd = inner_vars[ψd_var]
    ψq = inner_vars[ψq_var]

    #Get parameters
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    R = PSY.get_R(machine)
    R_f = PSY.get_R_f(machine)
    R_1d = PSY.get_R_1d(machine)
    R_1q = PSY.get_R_1q(machine)
    inv_d_fluxlink = PSY.get_inv_d_fluxlink(machine)
    inv_q_fluxlink = PSY.get_inv_q_fluxlink(machine)
    BaseMVA = PSY.get_MVABase(machine)

    #RI to dq transformation
    V_dq = ri_dq(δ) * [V_tR; V_tI]

    #Obtain electric currents] using Flux Linkage equations
    i_df1d = inv_d_fluxlink * [ψd; ψf; ψ1d]  #11.18 in Machowski (3.127, 3.130 and 3.131 in Kundur)
    i_q1q = inv_q_fluxlink * [ψq; ψ1q]        #11.19 in Machowski (3.128 and 3.132 in Kundur)

    #Compute ODEs
    output_ode[local_ix[1]] = -R_f * i_df1d[2] + Vf      #11.33 in Machowski or 3.123 in Kundur
    output_ode[local_ix[2]] = -R_1d * i_df1d[3]           #11.33 in Machowski or 3.124 in Kundur
    output_ode[local_ix[3]] = -R_1q * i_q1q[2]            #11.33 in Machowski or 3.125 in Kundur

    #Update stator fluxes and torque
    ψd = (1.0 / ω) * (R * i_q1q[1] + V_dq[2])         #11.32 in Machowski or 3.121 in Kundur
    ψq = (1.0 / ω) * (-R * i_df1d[1] - V_dq[1])       #11.32 in Machowski or 3.120 in Kundur
    τ_e = ψd * i_q1q[1] - ψq * i_df1d[1]            #15.6 in Milano or 3.117 in Kundur

    #Update inner_vars
    inner_vars[τe_var] = τ_e
    inner_vars[ψd_var] = ψd
    inner_vars[ψq_var] = ψq

    #Compute current from the generator to the grid
    I_RI = (BaseMVA / Sbase) * dq_ri(δ) * [i_df1d[1]; i_q1q[1]]

    #Update current
    current_r[1] += I_RI[1]
    current_i[1] += I_RI[2]

    return
end
=#

#####################################################
##### Machines with saturated inductances ###########
#####################################################

# The reactances of GENTPJ and GENQEC depend on the saturation, the saturation on the current, and
# the current on the reactances. The saturation is an algebraic state, so there is no iteration.
const SaturatedMachine = Union{PSY.GENTPJ, PSY.GENQEC}

_saturation(machine::PSY.GENTPJ, flux) =
    _saturation(PSY.get_saturation_coeffs(machine), 1, flux)
_saturation(machine::PSY.GENQEC, flux) =
    _saturation(PSY.get_saturation_coeffs(machine), PSY.get_sat_flag(machine), flux)
function _saturation((A, B), sat_flag, flux)
    sat_flag == 0 && return B * flux^A
    flux > A || return zero(flux)
    return B * (flux - A)^2 / (sat_flag == 1 ? flux : one(flux))
end

# Flux that saturates the machine, from the voltage and the current of its terminal
_saturating_flux(machine::PSY.GENTPJ, V_dq, i_d, i_q) =
    _air_gap_flux(machine, V_dq, i_d, i_q) +
    PSY.get_Kis(machine) * _magnitude(complex(i_d, i_q))
_saturating_flux(machine::PSY.GENQEC, V_dq, i_d, i_q) =
    _air_gap_flux(machine, V_dq, i_d, i_q)
_air_gap_flux(machine, V_dq, i_d, i_q) =
    _magnitude(
        complex(V_dq...) +
        complex(PSY.get_R(machine), PSY.get_Xl(machine)) * complex(i_d, i_q),
    )

# Factors that divide the inductances of the axes d and q
_saturation_factors(machine::PSY.GENTPJ, Sat) =
    (1.0 + Sat, 1.0 + PSY.get_Xq(machine) / PSY.get_Xd(machine) * Sat)
_saturation_factors(::PSY.GENQEC, Sat) = (1.0 + Sat, 1.0 + Sat)

_subtransient_flux(::PSY.GENTPJ, states) = (states[3], states[4])
function _subtransient_flux(machine::PSY.GENQEC, states)
    eq_p, ed_p, ψ_kd, ψ_kq = states
    γ_d1 =
        (PSY.get_Xd_pp(machine) - PSY.get_Xl(machine)) /
        (PSY.get_Xd_p(machine) - PSY.get_Xl(machine))
    γ_q1 =
        (PSY.get_Xq_pp(machine) - PSY.get_Xl(machine)) /
        (PSY.get_Xq_p(machine) - PSY.get_Xl(machine))
    return γ_d1 * eq_p + (1.0 - γ_d1) * ψ_kd, γ_q1 * ed_p + (1.0 - γ_q1) * ψ_kq
end

function _stator_currents(machine::SaturatedMachine, states, V_dq)
    eq_pp, ed_pp = _subtransient_flux(machine, states)
    Sd, Sq = _saturation_factors(machine, states[5])
    R, Xl = PSY.get_R(machine), PSY.get_Xl(machine)
    Xd = Xl + (PSY.get_Xd_pp(machine) - Xl) / Sd
    Xq = Xl + (PSY.get_Xq_pp(machine) - Xl) / Sq
    ΔV_d, ΔV_q = V_dq[1] - ed_pp, eq_pp - V_dq[2]
    i_d = (Xq * ΔV_q - R * ΔV_d) / (R^2 + Xd * Xq)
    i_q = (Xd * ΔV_d + R * ΔV_q) / (R^2 + Xd * Xq)
    τ_e = i_d * (V_dq[1] + i_d * R) + i_q * (V_dq[2] + i_q * R)
    return i_d, i_q, τ_e
end

function _machine_field_current(machine::PSY.GENTPJ, states, i_d)
    eq_p, _, eq_pp, _, Sat = states
    ratio =
        (PSY.get_Xd(machine) - PSY.get_Xd_p(machine)) /
        (PSY.get_Xd_p(machine) - PSY.get_Xd_pp(machine))
    return (1.0 + Sat) * (eq_p + ratio * (eq_p - eq_pp))
end

function _machine_field_current(machine::PSY.GENQEC, states, i_d)
    eq_p, _, ψ_kd, _, Sat = states
    Xd_p, Xl = PSY.get_Xd_p(machine), PSY.get_Xl(machine)
    i_kd = (1.0 + Sat) * (eq_p - ψ_kd) - (Xd_p - Xl) * i_d
    i_net = i_d + (Xd_p - PSY.get_Xd_pp(machine)) / (Xd_p - Xl)^2 * i_kd
    return ((1.0 + Sat) * eq_p + (PSY.get_Xd(machine) - Xd_p) * i_net) /
           _field_factor(machine, i_d)
end

_field_factor(::PSY.GENTPJ, i_d) = 1.0
_field_factor(machine::PSY.GENQEC, i_d) = 1.0 - clamp(PSY.get_Kw(machine) * i_d, -0.4, 0.4)

# Derivatives of `ed_p` and of the two damper states, times their time constants
function _damper_derivatives(machine::PSY.GENTPJ, states, i_d, i_q)
    eq_p, ed_p, eq_pp, ed_pp, Sat = states
    Sd, Sq = _saturation_factors(machine, Sat)
    ratio =
        (PSY.get_Xq(machine) - PSY.get_Xq_p(machine)) /
        (PSY.get_Xq_p(machine) - PSY.get_Xq_pp(machine))
    return -Sq * (ed_p + ratio * (ed_p - ed_pp)),
    Sd * (eq_p - eq_pp) - (PSY.get_Xd_p(machine) - PSY.get_Xd_pp(machine)) * i_d,
    Sq * (ed_p - ed_pp) + (PSY.get_Xq_p(machine) - PSY.get_Xq_pp(machine)) * i_q
end

function _damper_derivatives(machine::PSY.GENQEC, states, i_d, i_q)
    eq_p, ed_p, ψ_kd, ψ_kq, Sat = states
    S = 1.0 + Sat
    Xq_p, Xl = PSY.get_Xq_p(machine), PSY.get_Xl(machine)
    i_kq = S * (ed_p - ψ_kq) + (Xq_p - Xl) * i_q
    i_net = -i_q + (Xq_p - PSY.get_Xq_pp(machine)) / (Xq_p - Xl)^2 * i_kq
    return -S * ed_p - (PSY.get_Xq(machine) - Xq_p) * i_net,
    S * (eq_p - ψ_kd) - (PSY.get_Xd_p(machine) - Xl) * i_d,
    i_kq
end

function mass_matrix_machine_entries!(
    mass_matrix,
    machine::SaturatedMachine,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    constants = (
        PSY.get_Td0_p(machine),
        PSY.get_Tq0_p(machine),
        PSY.get_Td0_pp(machine),
        PSY.get_Tq0_pp(machine),
        0.0,
    )
    for (state, T) in zip(PSY.get_states(machine), constants)
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

function mdl_machine_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_r::AbstractArray{<:ACCEPTED_REAL_TYPES},
    current_i::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, A, TG, P}},
    h,
    t,
) where {
    M <: SaturatedMachine,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    machine = PSY.get_synchronous_machine_dynamics(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, M)
    states = @view device_states[local_ix]
    V_R, V_I = inner_vars[VR_gen_var], inner_vars[VI_gen_var]
    # These are `ri_dq` and `dq_ri` without their matrices
    s, c = sincos(device_states[first(get_input_port_ix(dynamic_device, M))])
    V_dq = (s * V_R - c * V_I, c * V_R + s * V_I)
    i_d, i_q, τ_e = _stator_currents(machine, states, V_dq)
    Xad_Ifd = _machine_field_current(machine, states, i_d)
    dampers = _damper_derivatives(machine, states, i_d, i_q)
    flux = _saturating_flux(machine, V_dq, i_d, i_q)

    output_ode[local_ix[1]] = inner_vars[Vf_var] - Xad_Ifd
    output_ode[local_ix[2]] = dampers[1]
    output_ode[local_ix[3]] = dampers[2]
    output_ode[local_ix[4]] = dampers[3]
    output_ode[local_ix[5]] = _saturation(machine, flux) - states[5]

    inner_vars[τe_var] = τ_e
    inner_vars[Xad_Ifd_var] = Xad_Ifd
    scale = PSY.get_base_power(dynamic_device) / get_system_base_power(dynamic_device)
    current_r[1] += scale * (s * i_d + c * i_q)
    current_i[1] += scale * (s * i_q - c * i_d)
    return
end
