# Draft of the PowerSystems struct REGFM_A1 and its PSID methods.
# When PowerSystems has the struct, the methods move to src/ and this file is deleted.

# It uses the constants IS, PSY and PSID of runtests.jl.

include(joinpath(@__DIR__, "GridFormingSource.jl"))

"""
    mutable struct REGFM_A1 <: PSY.DynamicInjection

WECC generic model of a grid-forming inverter with droop control: a voltage source behind a
reactance, with P-f and Q-V droop, power limits and a transient current limit.

Equations: Figures 3 and 4 and equations (4) to (9) of W. Du et al., *Model Specification of
Droop-Controlled, Grid-Forming Inverters (REGFM_A1)*, PNNL-35110, 2023,
<https://www.osti.gov/servlets/purl/2229442>. Checked against the specification.

It is also a model of a battery without its DC side: give `P_lim` a negative `Pmin`, and negative power is charging.
The droop, the limits and the current limit are the same for both signs. There is no state of charge, so nothing stops a full or an empty battery.

# Arguments
- `name::String`: Name of the static injection device
- `TPf::Float64`: Time constant of the P measurement filter (s), validation range: `(0, nothing)`
- `TQf::Float64`: Time constant of the Q measurement filter (s), validation range: `(0, nothing)`
- `TVf::Float64`: Time constant of the V measurement filter (s), validation range: `(0, nothing)`
- `XL::Float64`: Coupling reactance (pu), above zero
- `ImaxF::Float64`: Maximum transient output current (pu), zero for no limit, validation range: `(0, nothing)`. The limit is smooth in a band of 0.1 % on each side of `ImaxF`, which changes the current by at most 0.025 % of `ImaxF`. A start must be below the band, and a run from given states does not check this
- `E_lim::MinMax`: Limits of the voltage controller output `(Emin, Emax)` (pu)
- `P_lim::MinMax`: Active power limits `(Pmin, Pmax)` (pu)
- `Q_lim::MinMax`: Reactive power limits `(Qmin, Qmax)` (pu)
- `mp::Float64`: P-f droop gain (pu), validation range: `(0, nothing)`
- `mq::Float64`: Q-V droop gain (pu), validation range: `(0, nothing)`
- `kpv::Float64`: Proportional gain of the voltage controller (pu), validation range: `(0, nothing)`
- `kiv::Float64`: Integral gain of the voltage controller (pu/s), above zero
- `kppmax::Float64`: Proportional gain of the P limit controllers (pu), validation range: `(0, nothing)`
- `kipmax::Float64`: Integral gain of the P limit controllers (pu/s), validation range: `(0, nothing)`
- `kpqmax::Float64`: Proportional gain of the Q limit controllers (pu), validation range: `(0, nothing)`
- `kiqmax::Float64`: Integral gain of the Q limit controllers (pu/s), validation range: `(0, nothing)`
- `VFlag::Bool`: `true`: control the terminal voltage; `false`: the droop sets the internal voltage
- `QVFlag::Bool`: `true`: the plant control moves `V_ref`, and `Q_ref` starts at zero; `false`: it moves `Q_ref`, which starts at the reactive power
- `Re::Float64`: (default: `0.0`) Coupling resistance (pu), validation range: `(0, nothing)`
- `P_ref::Float64`: (default: `1.0`) Active power reference (pu), set by the initialization
- `V_ref::Float64`: (default: `1.0`) Voltage reference (pu), set by the initialization
- `Q_ref::Float64`: (default: `0.0`) Reactive power reference (pu), set by the initialization
- `frequency_ref::Float64`: (default: `DEFAULT_SYSTEM_FREQUENCY`) Rated frequency, equal to the system frequency (Hz)
- `base_power::Float64`: (default: `100.0`) Base power (MVA) of all per unit values, equal to that of the static injection device
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    Pinv, Qinv, Vinv: filtered measurements,
    δ_droop: angle of the internal voltage,
    x_Pmax, x_Pmin, x_Qmax, x_Qmin: integrators of the limit controllers,
    x_E: integrator of the voltage controller, only with `VFlag = true`
- `n_states::Int`: 9 states, or 8 with `VFlag = false`
- `internal::InfrastructureSystemsInternal`
"""
mutable struct REGFM_A1 <: PSY.DynamicInjection
    name::String
    TPf::Float64
    TQf::Float64
    TVf::Float64
    XL::Float64
    ImaxF::Float64
    E_lim::PSY.MinMax
    P_lim::PSY.MinMax
    Q_lim::PSY.MinMax
    mp::Float64
    mq::Float64
    kpv::Float64
    kiv::Float64
    kppmax::Float64
    kipmax::Float64
    kpqmax::Float64
    kiqmax::Float64
    VFlag::Bool
    QVFlag::Bool
    Re::Float64
    P_ref::Float64
    V_ref::Float64
    Q_ref::Float64
    frequency_ref::Float64
    base_power::Float64
    ext::Dict{String, Any}
    states::Vector{Symbol}
    n_states::Int
    internal::IS.InfrastructureSystemsInternal
end

function get_REGFM_A1_states(VFlag::Bool)
    states =
        [:Pinv, :Qinv, :Vinv, :δ_droop, :x_Pmax, :x_Pmin, :x_Qmax, :x_Qmin]
    VFlag && push!(states, :x_E)
    return states, length(states)
end

function REGFM_A1(;
    name,
    TPf,
    TQf,
    TVf,
    XL,
    ImaxF,
    E_lim,
    P_lim,
    Q_lim,
    mp,
    mq,
    kpv,
    kiv,
    kppmax,
    kipmax,
    kpqmax,
    kiqmax,
    VFlag,
    QVFlag,
    Re = 0.0,
    P_ref = 1.0,
    V_ref = 1.0,
    Q_ref = 0.0,
    frequency_ref = PSY.DEFAULT_SYSTEM_FREQUENCY,
    base_power = 100.0,
    ext = Dict{String, Any}(),
    states = get_REGFM_A1_states(VFlag)[1],
    n_states = get_REGFM_A1_states(VFlag)[2],
    internal = IS.InfrastructureSystemsInternal(),
)
    return REGFM_A1(
        name,
        TPf,
        TQf,
        TVf,
        XL,
        ImaxF,
        E_lim,
        P_lim,
        Q_lim,
        mp,
        mq,
        kpv,
        kiv,
        kppmax,
        kipmax,
        kpqmax,
        kiqmax,
        VFlag,
        QVFlag,
        Re,
        P_ref,
        V_ref,
        Q_ref,
        frequency_ref,
        base_power,
        ext,
        states,
        n_states,
        internal,
    )
end

# Getters of names that PowerSystems already has
PSY.get_name(value::REGFM_A1) = value.name
PSY.get_E_lim(value::REGFM_A1) = value.E_lim
PSY.get_P_lim(value::REGFM_A1) = value.P_lim
PSY.get_Q_lim(value::REGFM_A1) = value.Q_lim
PSY.get_kpv(value::REGFM_A1) = value.kpv
PSY.get_kiv(value::REGFM_A1) = value.kiv
PSY.get_P_ref(value::REGFM_A1) = value.P_ref
PSY.get_V_ref(value::REGFM_A1) = value.V_ref
PSY.get_Q_ref(value::REGFM_A1) = value.Q_ref
PSY.get_frequency_ref(value::REGFM_A1) = value.frequency_ref
PSY._get_base_power(value::REGFM_A1) = value.base_power
PSY.get_ext(value::REGFM_A1) = value.ext
PSY.get_states(value::REGFM_A1) = value.states
PSY.get_n_states(value::REGFM_A1) = value.n_states
PSY.get_internal(value::REGFM_A1) = value.internal
PSY.set_P_ref!(value::REGFM_A1, val) = value.P_ref = val
PSY.set_V_ref!(value::REGFM_A1, val) = value.V_ref = val
PSY.set_Q_ref!(value::REGFM_A1, val) = value.Q_ref = val

# Getters of new names
get_TPf(value::REGFM_A1) = value.TPf
get_TQf(value::REGFM_A1) = value.TQf
get_TVf(value::REGFM_A1) = value.TVf
get_XL(value::REGFM_A1) = value.XL
get_Re(value::REGFM_A1) = value.Re
get_ImaxF(value::REGFM_A1) = value.ImaxF
get_mp(value::REGFM_A1) = value.mp
get_mq(value::REGFM_A1) = value.mq
get_kppmax(value::REGFM_A1) = value.kppmax
get_kipmax(value::REGFM_A1) = value.kipmax
get_kpqmax(value::REGFM_A1) = value.kpqmax
get_kiqmax(value::REGFM_A1) = value.kiqmax
get_VFlag(value::REGFM_A1) = value.VFlag
get_QVFlag(value::REGFM_A1) = value.QVFlag

######################################## Equations #########################################

# The controller of the upper limit can only lower the output, the other can only raise it.
function _power_limiter(
    power::T,
    x_max::T,
    x_min::T,
    limits::PSY.MinMax,
    kp::Float64,
    ki::Float64,
) where {T <: ACCEPTED_REAL_TYPES}
    y_max, dx_max_dt = _limited_pi(limits.max - power, x_max, kp, ki, -Inf, 0.0)
    y_min, dx_min_dt = _limited_pi(limits.min - power, x_min, kp, ki, 0.0, Inf)
    return y_max + y_min, dx_max_dt, dx_min_dt
end

# Figure 3 (a): frequency deviation in per unit
function _frequency_droop(device::REGFM_A1, Pinv, x_Pmax, x_Pmin, P_ref)
    y, dx_max_dt, dx_min_dt = _power_limiter(
        Pinv,
        x_Pmax,
        x_Pmin,
        PSY.get_P_lim(device),
        get_kppmax(device),
        get_kipmax(device),
    )
    return get_mp(device) * (P_ref - Pinv) + y, dx_max_dt, dx_min_dt
end

# Figure 3 (b), up to the switch of VFlag
function _voltage_droop(device::REGFM_A1, Qinv, x_Qmax, x_Qmin, V_ref, Q_ref)
    y, dx_max_dt, dx_min_dt = _power_limiter(
        Qinv,
        x_Qmax,
        x_Qmin,
        PSY.get_Q_lim(device),
        get_kpqmax(device),
        get_kiqmax(device),
    )
    return V_ref + get_mq(device) * (Q_ref - Qinv) + y, dx_max_dt, dx_min_dt
end

PSID.get_inner_vars_count(::REGFM_A1) = 0

# Without initialization, the start uses the references of the component, as `Q_ref` can be zero.
PSID._start_Q_ref(device::REGFM_A1, static, op, ω_ref) = PSY.get_Q_ref(device)

PSID.is_valid(device::REGFM_A1) = _check_coupling_reactance(device)

function PSID.device_mass_matrix_entries!(
    mass_matrix::AbstractArray,
    wrapper::DynamicWrapper{REGFM_A1},
)
    device = PSID.get_device(wrapper)
    global_index = PSID.get_global_index(wrapper)
    mass_matrix[global_index[:Pinv], global_index[:Pinv]] = get_TPf(device)
    mass_matrix[global_index[:Qinv], global_index[:Qinv]] = get_TQf(device)
    mass_matrix[global_index[:Vinv], global_index[:Vinv]] = get_TVf(device)
    return
end

function PSID.device!(
    device_states::AbstractArray{T},
    output_ode::AbstractArray{T},
    voltage_r::T,
    voltage_i::T,
    current_r::AbstractArray{T},
    current_i::AbstractArray{T},
    global_vars::AbstractArray{T},
    ::AbstractArray{T},
    wrapper::DynamicWrapper{REGFM_A1},
    h,
    t,
) where {T <: ACCEPTED_REAL_TYPES}
    if PSID.get_connection_status(wrapper) < 1.0
        output_ode .= .-device_states
        return
    end
    device = PSID.get_device(wrapper)
    ω_sys = global_vars[PSID.GLOBAL_VAR_SYS_FREQ_INDEX]
    ω0 = 2 * π * PSID.get_system_base_frequency(wrapper)

    Pinv, Qinv, Vinv, δ_droop = @view device_states[1:4]
    x_Pmax, x_Pmin, x_Qmax, x_Qmin = @view device_states[5:8]

    # Droops with the power limits
    Δω, dx_Pmax_dt, dx_Pmin_dt =
        _frequency_droop(device, Pinv, x_Pmax, x_Pmin, PSID.get_P_ref(wrapper))
    V_cmd, dx_Qmax_dt, dx_Qmin_dt = _voltage_droop(
        device,
        Qinv,
        x_Qmax,
        x_Qmin,
        PSID.get_V_ref(wrapper),
        PSID.get_Q_ref(wrapper),
    )

    # Internal voltage
    E_min, E_max = PSY.get_E_lim(device)
    if get_VFlag(device)
        E, output_ode[9] = _limited_pi(
            V_cmd - Vinv,
            device_states[9],
            PSY.get_kpv(device),
            PSY.get_kiv(device),
            E_min,
            E_max,
        )
    else
        E = clamp(V_cmd, E_min, E_max)
    end

    # The measurements see the current after its limit
    ω = Δω + PSID.get_ω_ref(wrapper)
    V_t = complex(voltage_r, voltage_i)
    I = complex(_output_current(device, E, δ_droop, voltage_r, voltage_i)...)
    S = V_t * conj(I)
    P, Q, V = real(S), imag(S), _magnitude(V_t)

    output_ode[1] = PSID.low_pass_mass_matrix(P, Pinv, 1.0, get_TPf(device))[2]
    output_ode[2] = PSID.low_pass_mass_matrix(Q, Qinv, 1.0, get_TQf(device))[2]
    output_ode[3] = PSID.low_pass_mass_matrix(V, Vinv, 1.0, get_TVf(device))[2]
    output_ode[4] = ω0 * (ω - ω_sys)
    output_ode[5] = dx_Pmax_dt
    output_ode[6] = dx_Pmin_dt
    output_ode[7] = dx_Qmax_dt
    output_ode[8] = dx_Qmin_dt

    base_power_ratio = PSY.get_base_power(device) / PSID.get_system_base_power(wrapper)
    current_r[1] += real(I) * base_power_ratio
    current_i[1] += imag(I) * base_power_ratio
    return
end

###################################### Initialization ######################################

_coupling_impedance(device::REGFM_A1) = complex(get_Re(device), get_XL(device))

function PSID.initialize_dynamic_device!(
    wrapper::DynamicWrapper{REGFM_A1},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    device = PSID.get_device(wrapper)
    P0, Q0 = PSID.get_model_power(op, static)
    Vm, θ = PSID.get_voltage(op, PSY.get_bus(static))
    V0 = Vm * cis(θ)
    I0 = conj(complex(P0, Q0) / V0)
    E0 = V0 + _coupling_impedance(device) * I0

    _check_initial_value(device, "active power", P0, PSY.get_P_lim(device))
    _check_initial_value(device, "reactive power", Q0, PSY.get_Q_lim(device))
    _check_initial_value(device, "internal voltage", abs(E0), PSY.get_E_lim(device))
    _check_initial_current(device, abs(I0))

    V_control = get_VFlag(device) ? Vm : abs(E0)
    Q_ref = get_QVFlag(device) ? 0.0 : Q0
    V_ref = V_control + get_mq(device) * (Q0 - Q_ref)
    _set_references!(wrapper, P0, V_ref, Q_ref)

    device_states = zeros(PSY.get_n_states(device))
    device_states[1:4] .= (P0, Q0, Vm, angle(E0))
    if get_VFlag(device)
        device_states[9] = abs(E0)
    end
    return device_states
end

##################################### Frame and checks #####################################

# The frequency of the droop is not a state, so it cannot turn the frame of the network.
PSID._get_frequency_state(::DynamicWrapper{REGFM_A1}) = 0
PSID._get_angle_state(wrapper::DynamicWrapper{REGFM_A1}) =
    PSID.get_global_index(wrapper)[:δ_droop]

##################################### Post-processing ######################################

# Current in per unit on the base of the device
function _current_series(res, device, V_R, V_I, dt, unique_timestamps)
    name = PSY.get_name(device)
    state(s) = PSID.post_proc_state_series(res, (name, s), dt, unique_timestamps)
    ts, δ_droop = state(:δ_droop)
    _, Qinv = state(:Qinv)
    _, x_Qmax = state(:x_Qmax)
    _, x_Qmin = state(:x_Qmin)
    V_ref = PSID._reference_series(res, name, :V_ref, PSY.get_V_ref(device), ts)
    Q_ref = PSID._reference_series(res, name, :Q_ref, PSY.get_Q_ref(device), ts)
    V_cmd =
        first.(
            _voltage_droop.(Ref(device), Qinv, x_Qmax, x_Qmin, V_ref, Q_ref),
        )
    E_min, E_max = PSY.get_E_lim(device)
    if get_VFlag(device)
        _, Vinv = state(:Vinv)
        _, x_E = state(:x_E)
        kpv, kiv = PSY.get_kpv(device), PSY.get_kiv(device)
        E = first.(_limited_pi.(V_cmd .- Vinv, x_E, kpv, kiv, E_min, E_max))
    else
        E = clamp.(V_cmd, E_min, E_max)
    end
    return ts, _output_current.(Ref(device), E, δ_droop, V_R, V_I)
end

function PSID.compute_output_current(
    res::SimulationResults,
    device::REGFM_A1,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool = true,
)
    ts, unit_current = _current_series(res, device, V_R, V_I, dt, unique_timestamps)
    ratio = _base_power_ratio(device, res)
    return ts, ratio .* first.(unit_current), ratio .* last.(unit_current)
end

# The internal voltage behind the coupling impedance turns at the frequency of the droop.
PSID._internal_impedance(device::REGFM_A1) = _coupling_impedance(device)

function PSID.compute_frequency(
    res::SimulationResults,
    device::REGFM_A1,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(device)
    state(s) = PSID.post_proc_state_series(res, (name, s), dt, unique_timestamps)
    ts, Pinv = state(:Pinv)
    _, x_Pmax = state(:x_Pmax)
    _, x_Pmin = state(:x_Pmin)
    P_ref = PSID._reference_series(res, name, :P_ref, PSY.get_P_ref(device), ts)
    ω0 = PSID._frequency_ref_pu(device, PSY.get_frequency(PSID.get_system(res)))
    ω_ref = PSID._reference_series(res, name, :ω_ref, ω0, ts)
    Δω = first.(_frequency_droop.(Ref(device), Pinv, x_Pmax, x_Pmin, P_ref))
    return ts, ω_ref .+ Δω
end
