function initialize_shaft!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, PSY.SingleMass, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
} end

function initialize_shaft!(
    device_states,
    static::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, PSY.FiveMassShaft, A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    A <: PSY.ExcitationSystemDynamics,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    shaft_ix = get_local_state_ix(dynamic_device, PSY.FiveMassShaft)
    shaft_states = @view device_states[shaft_ix]
    δ0 = shaft_states[1]
    δ = δ0
    ω = shaft_states[2]
    ω_hp = ω
    ω_ip = ω
    ω_lp = ω
    ω_ex = ω

    #Obtain parameters
    shaft = PSY.get_shaft(dynamic_device)
    K_hp = PSY.get_K_hp(shaft)
    K_ip = PSY.get_K_ip(shaft)
    K_lp = PSY.get_K_lp(shaft)

    #Obtain inner vars
    τe = inner_vars[τe_var]

    # All the masses have the same speed, so only the springs give torque
    δ_lp = δ + τe / K_lp
    δ_ip = δ_lp + τe / K_ip
    δ_hp = δ_ip + τe / K_hp
    inner_vars[τm_var] = τe #τm
    shaft_states[3] = δ_hp #δ_hp
    shaft_states[4] = ω #ω_hp
    shaft_states[5] = δ_ip #δ_ip
    shaft_states[6] = ω #ω_ip
    shaft_states[7] = δ_lp #δ_lp
    shaft_states[8] = ω #ω_lp
    shaft_states[9] = δ #δ_ex
    shaft_states[10] = ω #ω_ex
    return
end
