# Draft of the PowerSystems struct ESST3A and its PSID methods.
# When PowerSystems has the struct, the methods move to src/ and this file is deleted.

# It uses the constants IS, PSY and PSID of runtests.jl.

using PowerSimulationsDynamics: DynamicWrapper, SimulationResults, ACCEPTED_REAL_TYPES

"""
    mutable struct ESST3A <: PSY.ExcitationSystemDynamics

IEEE Type ST3A static exciter: a voltage regulator, an inner field voltage regulator, and a
controlled rectifier with a compound source, which uses the voltage and the current of the
terminal. ESST3A in PSS/E.

Diagram: <https://www.powerworld.com/WebHelp/Content/TransientModels_HTML/Exciter%20ESST3A.htm>.
The gate for an underexcitation limiter is not in the model.

# Arguments
- `Tr::Float64`: Voltage measurement time constant (s), validation range: `(0, nothing)`
- `Vi_lim::MinMax`: Limits of the voltage error `(Vi_min, Vi_max)` (pu)
- `Km::Float64`: Gain of the inner regulator, above zero
- `Tc::Float64`: Lead time constant of the regulator (s), validation range: `(0, nothing)`
- `Tb::Float64`: Lag time constant of the regulator (s), validation range: `(0, nothing)`
- `Ka::Float64`: Gain of the regulator, above zero
- `Ta::Float64`: Time constant of the regulator (s), validation range: `(0, nothing)`
- `Vr_lim::MinMax`: Limits of the regulator output `(Vr_min, Vr_max)` (pu)
- `Kg::Float64`: Feedback gain of the inner regulator, validation range: `(0, nothing)`
- `Kp::Float64`: Gain of the voltage in the source, validation range: `(0, nothing)`
- `Ki::Float64`: Gain of the current in the source, validation range: `(0, nothing)`
- `VB_max::Float64`: Maximum source voltage (pu), validation range: `(0, nothing)`
- `Kc::Float64`: Rectifier loading factor, validation range: `(0, nothing)`
- `Xl::Float64`: Reactance of the source (pu), validation range: `(0, nothing)`
- `VG_max::Float64`: Maximum feedback voltage of the inner regulator (pu), validation range: `(0, nothing)`
- `thetap::Float64`: Phase angle of the voltage gain `Kp` (degrees), validation range: `(-90, 90)`
- `Tm::Float64`: Time constant of the inner regulator (s), above zero
- `Vm_lim::MinMax`: Limits of the inner regulator output `(Vm_min, Vm_max)` (pu)
- `V_ref::Float64`: (default: `1.0`) Voltage reference (pu), set by the initialization
- `thetap_rad::Float64`: `thetap` in radians
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    Vt: measured terminal voltage,
    Vr1: lead-lag block,
    Vr2: regulator output,
    Vm: inner regulator output
- `n_states::Int`: 4 states
- `states_types::Vector{StateTypes.Value}`: All the states are hybrid
- `internal::InfrastructureSystemsInternal`
"""
mutable struct ESST3A <: PSY.ExcitationSystemDynamics
    Tr::Float64
    Vi_lim::PSY.MinMax
    Km::Float64
    Tc::Float64
    Tb::Float64
    Ka::Float64
    Ta::Float64
    Vr_lim::PSY.MinMax
    Kg::Float64
    Kp::Float64
    Ki::Float64
    VB_max::Float64
    Kc::Float64
    Xl::Float64
    VG_max::Float64
    thetap::Float64
    Tm::Float64
    Vm_lim::PSY.MinMax
    V_ref::Float64
    thetap_rad::Float64
    ext::Dict{String, Any}
    states::Vector{Symbol}
    n_states::Int
    states_types::Vector{PSY.StateTypes.Value}
    internal::IS.InfrastructureSystemsInternal
end

function ESST3A(;
    Tr,
    Vi_lim,
    Km,
    Tc,
    Tb,
    Ka,
    Ta,
    Vr_lim,
    Kg,
    Kp,
    Ki,
    VB_max,
    Kc,
    Xl,
    VG_max,
    thetap,
    Tm,
    Vm_lim,
    V_ref = 1.0,
    ext = Dict{String, Any}(),
    internal = IS.InfrastructureSystemsInternal(),
)
    return ESST3A(
        Tr,
        Vi_lim,
        Km,
        Tc,
        Tb,
        Ka,
        Ta,
        Vr_lim,
        Kg,
        Kp,
        Ki,
        VB_max,
        Kc,
        Xl,
        VG_max,
        thetap,
        Tm,
        Vm_lim,
        V_ref,
        deg2rad(thetap),
        ext,
        [:Vt, :Vr1, :Vr2, :Vm],
        4,
        fill(PSY.StateTypes.Hybrid, 4),
        internal,
    )
end

# Getters of names that PowerSystems already has
PSY.get_Tr(value::ESST3A) = value.Tr
PSY.get_Vi_lim(value::ESST3A) = value.Vi_lim
PSY.get_Tc(value::ESST3A) = value.Tc
PSY.get_Tb(value::ESST3A) = value.Tb
PSY.get_Ka(value::ESST3A) = value.Ka
PSY.get_Ta(value::ESST3A) = value.Ta
PSY.get_Vr_lim(value::ESST3A) = value.Vr_lim
PSY.get_Kg(value::ESST3A) = value.Kg
PSY.get_Kp(value::ESST3A) = value.Kp
PSY.get_Ki(value::ESST3A) = value.Ki
PSY.get_VB_max(value::ESST3A) = value.VB_max
PSY.get_Kc(value::ESST3A) = value.Kc
PSY.get_Xl(value::ESST3A) = value.Xl
PSY.get_thetap(value::ESST3A) = value.thetap
PSY.get_Tm(value::ESST3A) = value.Tm
PSY.get_Vm_lim(value::ESST3A) = value.Vm_lim
PSY.get_V_ref(value::ESST3A) = value.V_ref
PSY.get_thetap_rad(value::ESST3A) = value.thetap_rad
PSY.get_ext(value::ESST3A) = value.ext
PSY.get_states(value::ESST3A) = value.states
PSY.get_n_states(value::ESST3A) = value.n_states
PSY.get_states_types(value::ESST3A) = value.states_types
PSY.get_internal(value::ESST3A) = value.internal
PSY.set_V_ref!(value::ESST3A, val) = value.V_ref = val

# Getters of new names
get_Km(value::ESST3A) = value.Km
get_VG_max(value::ESST3A) = value.VG_max

######################################## Equations #########################################

function PSID.mass_matrix_avr_entries!(
    mass_matrix,
    avr::ESST3A,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vt], global_index[:Vt]] = PSY.get_Tr(avr)
    mass_matrix[global_index[:Vr1], global_index[:Vr1]] = PSY.get_Tb(avr)
    mass_matrix[global_index[:Vr2], global_index[:Vr2]] = PSY.get_Ta(avr)
    mass_matrix[global_index[:Vm], global_index[:Vm]] = PSY.get_Tm(avr)
    return
end

function PSID._compound_source_voltage(avr::ESST3A, V, I)
    Kp = PSY.get_Kp(avr) * cis(deg2rad(PSY.get_thetap(avr)))
    return PSID._compound_source_voltage(Kp, PSY.get_Ki(avr), PSY.get_Xl(avr), V, I)
end

# Voltage of the rectifier bridge
_source_voltage(avr::ESST3A, V_E, Ifd) =
    min(PSID.rectified_voltage(V_E, PSY.get_Kc(avr) * Ifd), PSY.get_VB_max(avr))

function PSID.mdl_avr_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, ESST3A, TG, P}},
    h,
    t,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    local_ix = PSID.get_local_state_ix(dynamic_device, ESST3A)
    Vt, Vr1, Vr2, Vm = @view device_states[local_ix]
    Ifd = inner_vars[PSID.Xad_Ifd_var]
    V_th = hypot(inner_vars[PSID.VR_gen_var], inner_vars[PSID.VI_gen_var])
    V_E = PSID._compound_source_voltage(avr, device_states, inner_vars, dynamic_device)

    Vr_min, Vr_max = PSY.get_Vr_lim(avr)
    Vm_min, Vm_max = PSY.get_Vm_lim(avr)
    Efd = _source_voltage(avr, V_E, Ifd) * clamp(Vm, Vm_min, Vm_max)

    _, dVt_dt = PSID.low_pass_mass_matrix(V_th, Vt, 1.0, PSY.get_Tr(avr))
    V_error = PSID.get_V_ref(dynamic_device) + inner_vars[PSID.V_pss_var] - Vt
    y_ll, dVr1_dt = PSID.lead_lag_mass_matrix(
        clamp(V_error, PSY.get_Vi_lim(avr)...),
        Vr1,
        1.0,
        PSY.get_Tc(avr),
        PSY.get_Tb(avr),
    )
    Vr, dVr2_dt = PSID.low_pass_nonwindup_mass_matrix(
        y_ll,
        Vr2,
        PSY.get_Ka(avr),
        PSY.get_Ta(avr),
        Vr_min,
        Vr_max,
    )
    _, dVm_dt = PSID.low_pass_nonwindup_mass_matrix(
        Vr - min(PSY.get_Kg(avr) * Efd, get_VG_max(avr)),
        Vm,
        get_Km(avr),
        PSY.get_Tm(avr),
        Vm_min,
        Vm_max,
    )

    output_ode[local_ix[1]] = dVt_dt
    output_ode[local_ix[2]] = dVr1_dt
    output_ode[local_ix[3]] = dVr2_dt
    output_ode[local_ix[4]] = dVm_dt

    inner_vars[PSID.Vf_var] = Efd
    return
end

###################################### Initialization ######################################

function PSID.initialize_avr!(
    device_states,
    ::PSY.StaticInjection,
    dynamic_device::DynamicWrapper{PSY.DynamicGenerator{M, S, ESST3A, TG, P}},
    inner_vars::AbstractVector,
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    TG <: PSY.TurbineGovernorDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
}
    avr = PSY.get_excitation_system_dynamics(dynamic_device)
    name = PSY.get_name(dynamic_device)
    Efd0 = inner_vars[PSID.Vf_var]
    Ifd0 = inner_vars[PSID.Xad_Ifd_var]
    Vt0 = hypot(inner_vars[PSID.VR_gen_var], inner_vars[PSID.VI_gen_var])
    Ka, Km = PSY.get_Ka(avr), get_Km(avr)
    PSID._check_positive(name, "Ka", Ka)
    PSID._check_positive(name, "Km", Km)
    PSID._check_positive(name, "Tm", PSY.get_Tm(avr))

    # The start of the machine comes before that of the exciter
    V_E0 = PSID._compound_source_voltage(avr, device_states, inner_vars, dynamic_device)
    V_B0 = _source_voltage(avr, V_E0, Ifd0)
    V_B0 > 0.0 || PSID._error_no_rectifier_voltage(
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
    PSID.check_start_limits(dynamic_device, "inner regulator output Vm", Vm0, limits)
    Vr20 = Vm0 / Km + min(PSY.get_Kg(avr) * Efd0, get_VG_max(avr))
    limits = PSY.get_Vr_lim(avr)
    PSID.check_start_limits(dynamic_device, "regulator output Vr", Vr20, limits)
    Vi0 = Vr20 / Ka
    PSID.check_start_limits(dynamic_device, "voltage error Vi", Vi0, PSY.get_Vi_lim(avr))
    lead, lag = ("Tc", PSY.get_Tc(avr)), ("Tb", PSY.get_Tb(avr))
    Vr10 = PSID._lead_lag_start(name, Vi0, lead, lag)

    V_ref = Vt0 + Vi0
    PSY.set_V_ref!(avr, V_ref)
    PSID.set_V_ref(dynamic_device, V_ref)
    avr_states = @view device_states[PSID.get_local_state_ix(dynamic_device, ESST3A)]
    avr_states .= (Vt0, Vr10, Vr20, Vm0)
    return
end

######################################### Results ##########################################

function PSID._field_voltage(
    avr::ESST3A,
    name::String,
    res::SimulationResults,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool = true,
)
    ts, Vm = PSID.post_proc_state_series(res, (name, :Vm), dt, unique_timestamps)
    _, Ifd = PSID.post_proc_field_current_series(res, name, dt, unique_timestamps)
    V, I = PSID._terminal_phasor_series(res, name, dt, unique_timestamps)
    V_E = PSID._compound_source_voltage.(Ref(avr), V, I)
    V_B = _source_voltage.(Ref(avr), V_E, Ifd)
    return ts, V_B .* clamp.(Vm, PSY.get_Vm_lim(avr)...)
end
