# Draft of the PowerSystems struct REGFM_B1 and its PSID methods.
# When PowerSystems has the struct, the methods move to src/ and this file is deleted.

# It uses the constants IS, PSY and PSID of runtests.jl.

include(joinpath(@__DIR__, "GridFormingSource.jl"))

"""
    mutable struct REGFM_B1 <: PSY.DynamicInjection

WECC generic model of a grid-forming inverter with virtual synchronous machine control: a voltage
source behind an impedance, with a swing equation, a PLL as the reference of its angle, limits of
the active and reactive current in steady state, and a transient current limit.

Equations: Figures 2 to 7 and equations (1) to (13) of W. Du et al., *Virtual Synchronous Machine
Grid-Forming Inverter Model Specification (REGFM_B1)*, UNIFI-2024-6-1, 2024,
<https://www.osti.gov/servlets/purl/2376832>. Checked against the specification.

With `ESFlag = true` it is also a model of a battery without its DC side, and negative power is
charging. There is no state of charge, so nothing stops a full or an empty battery.

# Arguments
- `name::String`: Name of the static injection device
- `wFlag::Bool`: Input of the P-f droop. `true`: frequency of the PLL; `false`: virtual speed
- `VdrpFlag::Bool`: Input of the Q-V droop. `true`: reactive current; `false`: reactive power
- `QVFlag::Bool`: `true`: the plant control moves `V_ref`, and `Q_ref` starts at zero; `false`: it moves `Q_ref`, which starts at the reactive power. No effect with `VdrpFlag = true`
- `PQFlag::Bool`: Priority in the steady-state current limit. `true`: active; `false`: reactive
- `FFlag::Bool`: `true`: the P-f droop is on
- `ESFlag::Bool`: `true`: energy storage, which can take active power from the network
- `Re::Float64`: Coupling resistance (pu), validation range: `(0, nothing)`
- `XL::Float64`: Coupling reactance (pu), above zero
- `mq::Float64`: Q-V droop gain (pu). With `VdrpFlag = true` it is a virtual impedance
- `kpv::Float64`: Proportional gain of the voltage controller (pu), validation range: `(0, nothing)`
- `kiv::Float64`: Integral gain of the voltage controller (pu/s), above zero
- `mp::Float64`: P-f droop gain (pu), above zero with `FFlag = true`
- `dw_lim::MinMax`: Limits of the deviation of the virtual speed (pu), below and above zero
- `kpPLL::Float64`: Proportional gain of the PLL (pu), above zero
- `kiPLL::Float64`: Integral gain of the PLL (pu/s), validation range: `(0, nothing)`
- `dwPLL_lim::MinMax`: Limits of the frequency deviation of the PLL (pu), below and above zero
- `Tp::Float64`: Time constant of the P-f droop (s), validation range: `(0, nothing)`
- `H::Float64`: Inertia constant (s), above zero
- `D1::Float64`: Damping (pu), validation range: `(0, nothing)`
- `D2::Float64`: Transient damping (pu), validation range: `(0, nothing)`
- `wD::Float64`: Corner of the transient damping (1/s), validation range: `(0, nothing)`. At zero, `D2` is a permanent damping
- `ImaxSS::Float64`: Current limit in steady state (pu), up to `1/XL`. Zero or less means `1/XL`
- `kf::Float64`: Part of `ImaxSS` for the current with priority, validation range: `(0, 1)`. Zero means 1
- `kI::Float64`: Integral gain of the active current limit (pu/s), above zero
- `ImaxF::Float64`: Transient current limit (pu), at least `ImaxSS`. Zero means no limit. The limit is smooth in a band of 0.1 % on each side of `ImaxF`, which changes the current by at most 0.025 % of `ImaxF`. A start must be below the band, and a run from given states does not check this
- `TPf::Float64`: Time constant of the P measurement filter (s), validation range: `(0, nothing)`
- `TQf::Float64`: Time constant of the Q measurement filter (s), validation range: `(0, nothing)`
- `TVf::Float64`: Time constant of the V measurement filter (s), validation range: `(0, nothing)`. The simulation uses at least 0.001 s, because the limits need a delay
- `TIf::Float64`: Time constant of the current measurement filter (s), validation range: `(0, nothing)`. The simulation uses at least 0.001 s, because the limits need a delay
- `Ke::Float64`: Factor of the limit of negative active current, validation range: `(0, 1)`
- `VPLLfrz::Float64`: Voltage below which the PLL holds its states (pu). Zero or less means never
- `P_ref::Float64`: (default: `1.0`) Active power reference (pu), set by the initialization
- `V_ref::Float64`: (default: `1.0`) Voltage reference (pu), set by the initialization
- `Q_ref::Float64`: (default: `0.0`) Reactive power reference (pu), set by the initialization
- `frequency_ref::Float64`: (default: `DEFAULT_SYSTEM_FREQUENCY`) Rated frequency, equal to the system frequency (Hz)
- `base_power::Float64`: (default: `100.0`) Base power (MVA) of all per unit values, equal to that of the static injection device
- `ext::Dict{String, Any}`: (default: `Dict{String, Any}()`)
- `states::Vector{Symbol}`: The states are
    Pinv, Idinv, Iqinv, Qinv, Vinv: filtered measurements, with the current in the frame of the PLL,
    ΔP: power of the P-f droop,
    ω_m: virtual speed,
    x_D2: slow part of the speed deviation, for the transient damping,
    δ_IT: angle of the internal voltage ahead of the PLL,
    x_E: integrator of the voltage controller,
    x_PLL: integrator of the PLL,
    δ_PLL: angle of the PLL,
    δ_ITmax, δ_ITmin: limits of δ_IT from the active current limit
- `n_states::Int`: 14 states
- `internal::InfrastructureSystemsInternal`
"""
Base.@kwdef mutable struct REGFM_B1 <: PSY.DynamicInjection
    name::String
    wFlag::Bool
    VdrpFlag::Bool
    QVFlag::Bool
    PQFlag::Bool
    FFlag::Bool
    ESFlag::Bool
    Re::Float64
    XL::Float64
    mq::Float64
    kpv::Float64
    kiv::Float64
    mp::Float64
    dw_lim::PSY.MinMax
    kpPLL::Float64
    kiPLL::Float64
    dwPLL_lim::PSY.MinMax
    Tp::Float64
    H::Float64
    D1::Float64
    D2::Float64
    wD::Float64
    ImaxSS::Float64
    kf::Float64
    kI::Float64
    ImaxF::Float64
    TPf::Float64
    TQf::Float64
    TVf::Float64
    TIf::Float64
    Ke::Float64
    VPLLfrz::Float64
    P_ref::Float64 = 1.0
    V_ref::Float64 = 1.0
    Q_ref::Float64 = 0.0
    frequency_ref::Float64 = PSY.DEFAULT_SYSTEM_FREQUENCY
    base_power::Float64 = 100.0
    ext::Dict{String, Any} = Dict{String, Any}()
    states::Vector{Symbol} = [
        :Pinv,
        :Idinv,
        :Iqinv,
        :Qinv,
        :Vinv,
        :ΔP,
        :ω_m,
        :x_D2,
        :δ_IT,
        :x_E,
        :x_PLL,
        :δ_PLL,
        :δ_ITmax,
        :δ_ITmin,
    ]
    n_states::Int = 14
    internal::IS.InfrastructureSystemsInternal = IS.InfrastructureSystemsInternal()
end

# Getters of names that PowerSystems already has
PSY.get_name(value::REGFM_B1) = value.name
PSY.get_kpv(value::REGFM_B1) = value.kpv
PSY.get_kiv(value::REGFM_B1) = value.kiv
PSY.get_Tp(value::REGFM_B1) = value.Tp
PSY.get_H(value::REGFM_B1) = value.H
PSY.get_Ke(value::REGFM_B1) = value.Ke
PSY.get_P_ref(value::REGFM_B1) = value.P_ref
PSY.get_V_ref(value::REGFM_B1) = value.V_ref
PSY.get_Q_ref(value::REGFM_B1) = value.Q_ref
PSY.get_frequency_ref(value::REGFM_B1) = value.frequency_ref
PSY._get_base_power(value::REGFM_B1) = value.base_power
PSY.get_ext(value::REGFM_B1) = value.ext
PSY.get_states(value::REGFM_B1) = value.states
PSY.get_n_states(value::REGFM_B1) = value.n_states
PSY.get_internal(value::REGFM_B1) = value.internal
PSY.set_P_ref!(value::REGFM_B1, val) = value.P_ref = val
PSY.set_V_ref!(value::REGFM_B1, val) = value.V_ref = val
PSY.set_Q_ref!(value::REGFM_B1, val) = value.Q_ref = val

# Getters of new names
get_wFlag(value::REGFM_B1) = value.wFlag
get_VdrpFlag(value::REGFM_B1) = value.VdrpFlag
get_QVFlag(value::REGFM_B1) = value.QVFlag
get_PQFlag(value::REGFM_B1) = value.PQFlag
get_FFlag(value::REGFM_B1) = value.FFlag
get_ESFlag(value::REGFM_B1) = value.ESFlag
get_Re(value::REGFM_B1) = value.Re
get_XL(value::REGFM_B1) = value.XL
get_mq(value::REGFM_B1) = value.mq
get_mp(value::REGFM_B1) = value.mp
get_dw_lim(value::REGFM_B1) = value.dw_lim
get_kpPLL(value::REGFM_B1) = value.kpPLL
get_kiPLL(value::REGFM_B1) = value.kiPLL
get_dwPLL_lim(value::REGFM_B1) = value.dwPLL_lim
get_D1(value::REGFM_B1) = value.D1
get_D2(value::REGFM_B1) = value.D2
get_wD(value::REGFM_B1) = value.wD
get_ImaxSS(value::REGFM_B1) = value.ImaxSS
get_kf(value::REGFM_B1) = value.kf
get_kI(value::REGFM_B1) = value.kI
get_ImaxF(value::REGFM_B1) = value.ImaxF
get_TPf(value::REGFM_B1) = value.TPf
get_TQf(value::REGFM_B1) = value.TQf
get_TVf(value::REGFM_B1) = value.TVf
get_TIf(value::REGFM_B1) = value.TIf
get_VPLLfrz(value::REGFM_B1) = value.VPLLfrz

######################################## Equations #########################################

# Without a delay of the current, its limit depends on the current that it limits, and the equations
# have no continuous solution.
# With a filter faster than the approach, the speed of a limit pushes the integrator away from it.
const MIN_LIMIT_FILTER_TIME = LIMIT_APPROACH_TIME
_current_filter_time(device::REGFM_B1) = max(get_TIf(device), MIN_LIMIT_FILTER_TIME)
_voltage_filter_time(device::REGFM_B1) = max(get_TVf(device), MIN_LIMIT_FILTER_TIME)

# Table 1: zero or less means 1 / XL
_steady_current_limit(device::REGFM_B1) =
    get_ImaxSS(device) > 0.0 ? get_ImaxSS(device) : 1 / get_XL(device)
# Table 1: zero means 1
_priority_factor(device::REGFM_B1) = iszero(get_kf(device)) ? 1.0 : get_kf(device)
# Equation (12)
_max_angle(device::REGFM_B1) =
    asin(min(get_XL(device) * _steady_current_limit(device), 1.0))

# Figure 5: limits of the active and the reactive current
function _current_limits(device::REGFM_B1, Idinv::T, Iqinv::T) where {T}
    I_max = _steady_current_limit(device)
    first_limit = T(_priority_factor(device) * I_max)
    rest = _remaining_current(I_max, get_PQFlag(device) ? Idinv : Iqinv)
    return get_PQFlag(device) ? (first_limit, rest) : (rest, first_limit)
end

# Figure 3, with the limits of equations (10) and (11): internal voltage, derivative of its
# integrator without the limits, and the two limits
function _internal_voltage(device::REGFM_B1, x, Iq_max, V_ref, Q_ref)
    _, Idinv, Iqinv, Qinv, Vinv = x
    X = get_XL(device)
    V_cmd = V_ref + get_mq(device) * (get_VdrpFlag(device) ? Iqinv : Q_ref - Qinv)
    E_min = _magnitude(complex(Vinv - Iq_max * X, Idinv * X))
    E_max = _magnitude(complex(Vinv + Iq_max * X, Idinv * X))
    u, kiv = V_cmd - Vinv, PSY.get_kiv(device)
    E, _ = _limited_pi(u, x[10], PSY.get_kpv(device), kiv, E_min, E_max)
    return E, kiv * u, E_min, E_max
end

# Speeds of the two limits, from those of `Idinv` and `Vinv`
function _voltage_limit_speeds(device::REGFM_B1, x, Iq_max::T, dId_dt, dV_dt) where {T}
    X = get_XL(device)
    # With reactive priority, `Iq_max` is constant. With active priority, its speed goes to infinity
    # where it reaches zero, and that would trap the solver.
    top_speed = _steady_current_limit(device) / LIMIT_APPROACH_TIME
    is_constant = !get_PQFlag(device) || iszero(Iq_max)
    dIq_max_dt =
        is_constant ? zero(T) : clamp(-x[2] * dId_dt / Iq_max, -top_speed, top_speed)
    return map((-X, X)) do X_q
        E = complex(x[5] + X_q * Iq_max, X * x[2])
        dE_dt = complex(dV_dt + X_q * dIq_max_dt, X * dId_dt)
        size = _magnitude(E)
        return iszero(size) ? zero(T) : real(conj(E) * dE_dt) / size
    end
end

# Figure 4: frequency deviation, derivative of its integrator, and speed of the angle of the PLL.
# At low voltage the angle stops, but the output keeps the part of the integrator.
function _pll(device::REGFM_B1, x, V)
    is_frozen = _magnitude(V) < get_VPLLfrz(device)
    Vq = imag(V * cis(-x[12]))
    Δω_PLL, dx_PLL_dt = _limited_pi(
        is_frozen ? zero(Vq) : Vq,
        x[11],
        get_kpPLL(device),
        get_kiPLL(device),
        get_dwPLL_lim(device)...,
    )
    return Δω_PLL, dx_PLL_dt, is_frozen ? zero(Δω_PLL) : Δω_PLL
end

# Figure 6 and the integrator of δ_IT in Figure 2: angle ahead of the PLL, its speed, and the
# derivatives of δ_IT, δ_ITmax and δ_ITmin
function _internal_angle(
    device::REGFM_B1,
    x::AbstractArray{T},
    Id_max,
    Δω_PLL,
    ω0,
) where {T}
    Idinv, δ_IT = x[2], x[9]
    δ_max, kI = _max_angle(device), get_kI(device)
    upper, dδ_ITmax_dt = _limited_pi(Id_max - Idinv, x[13], 0.0, kI, 0.0, δ_max)
    lower, dδ_ITmin_dt =
        _limited_pi(-PSY.get_Ke(device) * Id_max - Idinv, x[14], 0.0, kI, -δ_max, 0.0)
    lower, dlower_dt =
        get_ESFlag(device) ? (lower, dδ_ITmin_dt) : (zero(T), zero(T))
    dδ_IT_dt = _limited_derivative(
        ω0 * (x[7] - 1.0 - Δω_PLL),
        δ_IT,
        lower,
        upper,
        dlower_dt,
        dδ_ITmax_dt,
    )
    dδ_dt = δ_IT > upper ? dδ_ITmax_dt : (δ_IT < lower ? dlower_dt : dδ_IT_dt)
    return PSID._clamp(δ_IT, lower, upper), dδ_dt, dδ_IT_dt, dδ_ITmax_dt, dδ_ITmin_dt
end

# Figure 2, up to the virtual speed: derivatives of ΔP, multiplied by Tp, of ω_m and of x_D2
function _swing(device::REGFM_B1, x::AbstractArray{T}, Δω_PLL, P_ref, ω_ref) where {T}
    Pinv, ΔP, ω_m, x_D2 = x[1], x[6], x[7], x[8]
    Δω = ω_m - 1.0
    droop = if get_FFlag(device)
        (ω_ref - (get_wFlag(device) ? 1.0 + Δω_PLL : ω_m)) / get_mp(device)
    else
        zero(T)
    end
    damping = get_D1(device) * Δω + get_D2(device) * (Δω - x_D2)
    P_cmd = P_ref + (get_FFlag(device) ? ΔP : zero(T))
    limits = get_dw_lim(device)
    _, dω_m_dt = _limited_pi(
        P_cmd - Pinv - damping,
        ω_m,
        0.0,
        1 / (2 * PSY.get_H(device)),
        1.0 + limits.min,
        1.0 + limits.max,
    )
    return PSID.low_pass_mass_matrix(droop, ΔP, 1.0, PSY.get_Tp(device))[2],
    dω_m_dt,
    get_wD(device) * (Δω - x_D2)
end

PSID.get_inner_vars_count(::REGFM_B1) = 0

# Without initialization, the start uses the references of the component, as `Q_ref` can be zero.
PSID._start_Q_ref(device::REGFM_B1, static, op, ω_ref) = PSY.get_Q_ref(device)

function PSID.is_valid(device::REGFM_B1)
    _check_coupling_reactance(device)
    require(is_right, text) = _check_parameter(device, is_right, text)
    XL, ImaxSS = get_XL(device), get_ImaxSS(device)
    require(PSY.get_H(device) > 0.0, "an inertia constant `H` above zero")
    require(!get_FFlag(device) || get_mp(device) > 0.0, "a droop gain `mp` above zero")
    require(XL * ImaxSS <= 1.0, "a current limit `ImaxSS` up to `1 / XL`")
    ImaxF = get_ImaxF(device)
    require(iszero(ImaxF) || ImaxSS <= ImaxF, "a current limit `ImaxSS` up to `ImaxF`")
    require(0.0 <= get_kf(device) <= 1.0, "a factor `kf` between 0 and 1")
    require(0.0 <= PSY.get_Ke(device) <= 1.0, "a factor `Ke` between 0 and 1")
    require(PSY.get_kiv(device) > 0.0, "a gain `kiv` above zero")
    require(get_kpPLL(device) > 0.0, "a gain `kpPLL` above zero")
    require(get_kI(device) > 0.0, "a gain `kI` above zero")
    require(get_wD(device) >= 0.0, "a corner `wD` of zero or more")
    for (name, limits) in
        (("dw_lim", get_dw_lim(device)), ("dwPLL_lim", get_dwPLL_lim(device)))
        require(limits.min < 0.0 < limits.max, "limits `$name` below and above zero")
    end
    if iszero(get_kf(device))
        @warn "$(_label(device)) has `kf = 0`, and the simulation uses 1."
    end
    for (name, T) in (("TIf", get_TIf(device)), ("TVf", get_TVf(device)))
        T < MIN_LIMIT_FILTER_TIME &&
            @warn "$(_label(device)) has `$name = $T`, and the simulation uses $MIN_LIMIT_FILTER_TIME s. The limits need a delay."
    end
    if iszero(get_wD(device)) && !iszero(get_D2(device))
        @warn "$(_label(device)) has `wD = 0`, so `D2` is a permanent damping, and it changes the droop."
    end
    return
end

function PSID.device_mass_matrix_entries!(
    mass_matrix::AbstractArray,
    wrapper::DynamicWrapper{REGFM_B1},
)
    device = PSID.get_device(wrapper)
    global_index = PSID.get_global_index(wrapper)
    for (state, T) in (
        (:Pinv, get_TPf(device)),
        (:Idinv, _current_filter_time(device)),
        (:Iqinv, _current_filter_time(device)),
        (:Qinv, get_TQf(device)),
        (:Vinv, _voltage_filter_time(device)),
        (:ΔP, PSY.get_Tp(device)),
    )
        mass_matrix[global_index[state], global_index[state]] = T
    end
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
    wrapper::DynamicWrapper{REGFM_B1},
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
    x = device_states
    δ_PLL = x[12]
    V = complex(voltage_r, voltage_i)

    # Internal voltage
    Id_max, Iq_max = _current_limits(device, x[2], x[3])
    E, dx_E_dt, E_min, E_max = _internal_voltage(
        device,
        x,
        Iq_max,
        PSID.get_V_ref(wrapper),
        PSID.get_Q_ref(wrapper),
    )
    Δω_PLL, dx_PLL_dt, speed_PLL = _pll(device, x, V)
    δ, _, dδ_IT_dt, dδ_ITmax_dt, dδ_ITmin_dt =
        _internal_angle(device, x, Id_max, Δω_PLL, ω0)
    dΔP, dω_m_dt, dx_D2_dt =
        _swing(device, x, Δω_PLL, PSID.get_P_ref(wrapper), PSID.get_ω_ref(wrapper))

    # The measurements see the current after its limit
    I = complex(_output_current(device, E, δ_PLL + δ, voltage_r, voltage_i)...)
    S = V * conj(I)
    I_dq = I * cis(-δ_PLL)
    lag(u, y, T) = PSID.low_pass_mass_matrix(u, y, 1.0, T)[2]
    TIf, TVf = _current_filter_time(device), _voltage_filter_time(device)

    output_ode[1] = lag(real(S), x[1], get_TPf(device))
    output_ode[2] = lag(real(I_dq), x[2], TIf)
    output_ode[3] = lag(imag(I_dq), x[3], TIf)
    output_ode[4] = lag(imag(S), x[4], get_TQf(device))
    output_ode[5] = lag(_magnitude(V), x[5], TVf)
    output_ode[6] = dΔP
    output_ode[7] = dω_m_dt
    output_ode[8] = dx_D2_dt
    output_ode[9] = dδ_IT_dt
    limit_speeds =
        _voltage_limit_speeds(device, x, Iq_max, output_ode[2] / TIf, output_ode[5] / TVf)
    output_ode[10] = _limited_derivative(dx_E_dt, x[10], E_min, E_max, limit_speeds...)
    output_ode[11] = dx_PLL_dt
    output_ode[12] = ω0 * (speed_PLL + 1.0 - ω_sys)
    output_ode[13] = dδ_ITmax_dt
    output_ode[14] = dδ_ITmin_dt

    base_power_ratio = PSY.get_base_power(device) / PSID.get_system_base_power(wrapper)
    current_r[1] += real(I) * base_power_ratio
    current_i[1] += imag(I) * base_power_ratio
    return
end

###################################### Initialization ######################################

function PSID.initialize_dynamic_device!(
    wrapper::DynamicWrapper{REGFM_B1},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    device = PSID.get_device(wrapper)
    P0, Q0 = PSID.get_model_power(op, static)
    Vm, θ = PSID.get_voltage(op, PSY.get_bus(static))
    # Voltage and current in the frame of the PLL, which has the angle of the voltage
    I0 = complex(P0, -Q0) / Vm
    E0 = Vm + PSID._internal_impedance(device) * I0
    Id0, Iq0 = reim(I0)

    Id_max, Iq_max = _current_limits(device, Id0, Iq0)
    δ_max = _max_angle(device)
    Id_lim = (min = -PSY.get_Ke(device) * Id_max, max = Id_max)
    δ_lim = (min = get_ESFlag(device) ? -δ_max : 0.0, max = δ_max)
    E_lim = map(
        Iq -> abs(complex(Vm + Iq * get_XL(device), Id0 * get_XL(device))),
        (min = -Iq_max, max = Iq_max),
    )
    _check_initial_value(device, "active current", Id0, Id_lim)
    _check_initial_value(device, "angle ahead of the PLL", angle(E0), δ_lim, "rad")
    _check_initial_value(device, "internal voltage", abs(E0), E_lim)
    _check_initial_current(device, abs(I0))

    if get_VdrpFlag(device)
        _set_references!(wrapper, P0, Vm - get_mq(device) * Iq0, 0.0)
    else
        Q_ref = get_QVFlag(device) ? 0.0 : Q0
        _set_references!(wrapper, P0, Vm + get_mq(device) * (Q0 - Q_ref), Q_ref)
    end
    return [
        P0,
        Id0,
        Iq0,
        Q0,
        Vm,
        0.0,
        1.0,
        0.0,
        angle(E0),
        abs(E0),
        0.0,
        θ,
        δ_max,
        -δ_max,
    ]
end

##################################### Frame and checks #####################################

PSID._get_frequency_state(wrapper::DynamicWrapper{REGFM_B1}) =
    PSID.get_global_index(wrapper)[:ω_m]

# The angle of the internal voltage is the sum of two states.
PSID._get_angle_state(wrapper::DynamicWrapper{REGFM_B1}) =
    PSID.get_global_index(wrapper)[:δ_PLL]
PSID._get_angle(wrapper::DynamicWrapper{REGFM_B1}, x) =
    x[PSID.get_global_index(wrapper)[:δ_PLL]] + x[PSID.get_global_index(wrapper)[:δ_IT]]

##################################### Post-processing ######################################

# States of the device at each time
function _states_series(res::SimulationResults, device::REGFM_B1, dt, unique_timestamps)
    name = PSY.get_name(device)
    series = map(PSY.get_states(device)) do state
        PSID.post_proc_state_series(res, (name, state), dt, unique_timestamps)
    end
    return first(first(series)),
    [getindex.(last.(series), k) for k in eachindex(first(first(series)))]
end

function PSID.compute_output_current(
    res::SimulationResults,
    device::REGFM_B1,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool = true,
)
    name = PSY.get_name(device)
    ts, states = _states_series(res, device, dt, unique_timestamps)
    V_ref = PSID._reference_series(res, name, :V_ref, PSY.get_V_ref(device), ts)
    Q_ref = PSID._reference_series(res, name, :Q_ref, PSY.get_Q_ref(device), ts)
    ratio = _base_power_ratio(device, res)
    current = map(eachindex(ts)) do k
        x, V = states[k], complex(V_R[k], V_I[k])
        Id_max, Iq_max = _current_limits(device, x[2], x[3])
        E, _ = _internal_voltage(device, x, Iq_max, V_ref[k], Q_ref[k])
        # The rated speed acts only on derivatives.
        δ, _ = _internal_angle(device, x, Id_max, first(_pll(device, x, V)), 1.0)
        return ratio .* _output_current(device, E, x[12] + δ, V_R[k], V_I[k])
    end
    return ts, first.(current), last.(current)
end

PSID._internal_impedance(device::REGFM_B1) = complex(get_Re(device), get_XL(device))
# At the active current limit, `ω_m` is not the speed of the internal voltage.
PSID._inertias(device::REGFM_B1) = ((nothing, PSY.get_H(device)),)
# The integrator of the PLL has this speed in the long run, and it does not jump at an event.
PSID._get_frame_speed(wrapper::PSID.DynamicWrapper{REGFM_B1}, ::Nothing) =
    (PSID.get_global_index(wrapper)[:x_PLL], 1.0)

# Speed of the internal voltage. It is the virtual speed `ω_m` while the angle is free, and the
# speed of the PLL plus that of the limit while the active current limit holds the angle.
function PSID.compute_frequency(
    res::SimulationResults,
    device::REGFM_B1,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(device)
    _, V_R, V_I, _, _ =
        PSID.post_proc_voltage_current_series(res, name, dt, unique_timestamps)
    ts, states = _states_series(res, device, dt, unique_timestamps)
    ω0 = 2 * π * PSY.get_frequency(PSID.get_system(res))
    ω = map(states, V_R, V_I) do x, V_r, V_i
        Id_max, _ = _current_limits(device, x[2], x[3])
        Δω_PLL, _, speed_PLL = _pll(device, x, complex(V_r, V_i))
        _, dδ_dt = _internal_angle(device, x, Id_max, Δω_PLL, ω0)
        return 1.0 + speed_PLL + dδ_dt / ω0
    end
    return ts, ω
end
