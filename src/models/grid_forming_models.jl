# Half width of the band around `ImaxF` where the limit is smooth, as a share of `ImaxF`
const CURRENT_LIMIT_BAND = 1e-3

# The limit cuts the magnitude of the current and keeps its angle. Zero means no limit.
# In the band the slope goes from 1 to 0, so a solver can follow a current that moves across it.
function _limited_source_current(device, E, δ, V_R, V_I)
    R, X, I_max = PSY.get_Re(device), PSY.get_XL(device), PSY.get_ImaxF(device)
    ΔV_R = E * cos(δ) - V_R
    ΔV_I = E * sin(δ) - V_I
    Z2 = R^2 + X^2
    I_R = (R * ΔV_R + X * ΔV_I) / Z2
    I_I = (R * ΔV_I - X * ΔV_R) / Z2
    I2 = I_R^2 + I_I^2
    I_low, I_high = (1 - CURRENT_LIMIT_BAND) * I_max, (1 + CURRENT_LIMIT_BAND) * I_max
    (iszero(I_max) || I2 <= I_low^2) && return I_R, I_I
    I = sqrt(I2)
    I_band = min(I, I_high)
    ratio = (I_band - (I_band - I_low)^2 / (2 * (I_high - I_low))) / I
    return ratio * I_R, ratio * I_I
end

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
function _frequency_droop(device::PSY.REGFMA1, Pinv, x_Pmax, x_Pmin, P_ref)
    y, dx_max_dt, dx_min_dt = _power_limiter(
        Pinv,
        x_Pmax,
        x_Pmin,
        PSY.get_P_lim(device),
        PSY.get_kppmax(device),
        PSY.get_kipmax(device),
    )
    return PSY.get_mp(device) * (P_ref - Pinv) + y, dx_max_dt, dx_min_dt
end

# Figure 3 (b), up to the switch of VFlag
function _voltage_droop(device::PSY.REGFMA1, Qinv, x_Qmax, x_Qmin, V_ref, Q_ref)
    y, dx_max_dt, dx_min_dt = _power_limiter(
        Qinv,
        x_Qmax,
        x_Qmin,
        PSY.get_Q_lim(device),
        PSY.get_kpqmax(device),
        PSY.get_kiqmax(device),
    )
    return V_ref + PSY.get_mq(device) * (Q_ref - Qinv) + y, dx_max_dt, dx_min_dt
end

get_inner_vars_count(::PSY.REGFMA1) = 0

function device_mass_matrix_entries!(
    mass_matrix::AbstractArray,
    wrapper::DynamicWrapper{PSY.REGFMA1},
)
    device = get_device(wrapper)
    global_index = get_global_index(wrapper)
    mass_matrix[global_index[:Pinv], global_index[:Pinv]] = PSY.get_TPf(device)
    mass_matrix[global_index[:Qinv], global_index[:Qinv]] = PSY.get_TQf(device)
    mass_matrix[global_index[:Vinv], global_index[:Vinv]] = PSY.get_TVf(device)
    return
end

function device!(
    device_states::AbstractArray{T},
    output_ode::AbstractArray{T},
    voltage_r::T,
    voltage_i::T,
    current_r::AbstractArray{T},
    current_i::AbstractArray{T},
    global_vars::AbstractArray{T},
    ::AbstractArray{T},
    wrapper::DynamicWrapper{PSY.REGFMA1},
    h,
    t,
) where {T <: ACCEPTED_REAL_TYPES}
    if get_connection_status(wrapper) < 1.0
        output_ode .= .-device_states
        return
    end
    device = get_device(wrapper)
    ω_sys = global_vars[GLOBAL_VAR_SYS_FREQ_INDEX]
    ω0 = 2 * π * get_system_base_frequency(wrapper)

    Pinv, Qinv, Vinv, δ_droop = @view device_states[1:4]
    x_Pmax, x_Pmin, x_Qmax, x_Qmin = @view device_states[5:8]

    # Droops with the power limits
    Δω, dx_Pmax_dt, dx_Pmin_dt =
        _frequency_droop(device, Pinv, x_Pmax, x_Pmin, get_P_ref(wrapper))
    V_cmd, dx_Qmax_dt, dx_Qmin_dt = _voltage_droop(
        device,
        Qinv,
        x_Qmax,
        x_Qmin,
        get_V_ref(wrapper),
        get_Q_ref(wrapper),
    )

    # Internal voltage
    E_min, E_max = PSY.get_E_lim(device)
    if PSY.get_VFlag(device)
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
    ω = Δω + get_ω_ref(wrapper)
    V_t = complex(voltage_r, voltage_i)
    I = complex(_limited_source_current(device, E, δ_droop, voltage_r, voltage_i)...)
    S = V_t * conj(I)
    P, Q, V = real(S), imag(S), _magnitude(V_t)

    output_ode[1] = low_pass_mass_matrix(P, Pinv, 1.0, PSY.get_TPf(device))[2]
    output_ode[2] = low_pass_mass_matrix(Q, Qinv, 1.0, PSY.get_TQf(device))[2]
    output_ode[3] = low_pass_mass_matrix(V, Vinv, 1.0, PSY.get_TVf(device))[2]
    output_ode[4] = ω0 * (ω - ω_sys)
    output_ode[5] = dx_Pmax_dt
    output_ode[6] = dx_Pmin_dt
    output_ode[7] = dx_Qmax_dt
    output_ode[8] = dx_Qmin_dt

    base_power_ratio = PSY.get_base_power(device) / get_system_base_power(wrapper)
    current_r[1] += real(I) * base_power_ratio
    current_i[1] += imag(I) * base_power_ratio
    return
end

_coupling_impedance(device::PSY.REGFMA1) = complex(PSY.get_Re(device), PSY.get_XL(device))

# The frequency of the droop is not a state, so it cannot turn the frame of the network.
_get_frequency_state(::DynamicWrapper{PSY.REGFMA1}) = 0

_get_angle_state(wrapper::DynamicWrapper{PSY.REGFMA1}) =
    get_global_index(wrapper)[:δ_droop]

# Without a delay of the current, its limit depends on the current that it limits, and the equations
# have no continuous solution.
# With a filter faster than the approach, the speed of a limit pushes the integrator away from it.
const MIN_LIMIT_FILTER_TIME = INTEGRATOR_APPROACH_TIME

_current_filter_time(device::PSY.REGFMB1) = max(PSY.get_TIf(device), MIN_LIMIT_FILTER_TIME)

_voltage_filter_time(device::PSY.REGFMB1) = max(PSY.get_TVf(device), MIN_LIMIT_FILTER_TIME)

# Table 1: zero or less means 1 / XL
_steady_current_limit(device::PSY.REGFMB1) =
    PSY.get_ImaxSS(device) > 0.0 ? PSY.get_ImaxSS(device) : 1 / PSY.get_XL(device)

# Table 1: zero means 1
_priority_factor(device::PSY.REGFMB1) =
    iszero(PSY.get_kf(device)) ? 1.0 : PSY.get_kf(device)

# Equation (12)
_max_angle(device::PSY.REGFMB1) =
    asin(min(PSY.get_XL(device) * _steady_current_limit(device), 1.0))

# Figure 5: limits of the active and the reactive current
function _current_limits(device::PSY.REGFMB1, Idinv::T, Iqinv::T) where {T}
    I_max = _steady_current_limit(device)
    first_limit = T(_priority_factor(device) * I_max)
    rest = _remaining_current(I_max, PSY.get_PQFlag(device) ? Idinv : Iqinv)
    return PSY.get_PQFlag(device) ? (first_limit, rest) : (rest, first_limit)
end

# Figure 3, with the limits of equations (10) and (11): internal voltage, derivative of its
# integrator without the limits, and the two limits
function _internal_voltage(device::PSY.REGFMB1, x, Iq_max, V_ref, Q_ref)
    _, Idinv, Iqinv, Qinv, Vinv = x
    X = PSY.get_XL(device)
    V_cmd = V_ref + PSY.get_mq(device) * (PSY.get_VdrpFlag(device) ? Iqinv : Q_ref - Qinv)
    E_min = _magnitude(complex(Vinv - Iq_max * X, Idinv * X))
    E_max = _magnitude(complex(Vinv + Iq_max * X, Idinv * X))
    u, kiv = V_cmd - Vinv, PSY.get_kiv(device)
    E, _ = _limited_pi(u, x[10], PSY.get_kpv(device), kiv, E_min, E_max)
    return E, kiv * u, E_min, E_max
end

# Speeds of the two limits, from those of `Idinv` and `Vinv`
function _voltage_limit_speeds(device::PSY.REGFMB1, x, Iq_max::T, dId_dt, dV_dt) where {T}
    X = PSY.get_XL(device)
    # With reactive priority, `Iq_max` is constant. With active priority, its speed goes to infinity
    # where it reaches zero, and that would trap the solver.
    top_speed = _steady_current_limit(device) / INTEGRATOR_APPROACH_TIME
    is_constant = !PSY.get_PQFlag(device) || iszero(Iq_max)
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
function _pll(device::PSY.REGFMB1, x, V)
    is_frozen = _magnitude(V) < PSY.get_VPLLfrz(device)
    Vq = imag(V * cis(-x[12]))
    Δω_PLL, dx_PLL_dt = _limited_pi(
        is_frozen ? zero(Vq) : Vq,
        x[11],
        PSY.get_kpPLL(device),
        PSY.get_kiPLL(device),
        PSY.get_dwPLL_lim(device)...,
    )
    return Δω_PLL, dx_PLL_dt, is_frozen ? zero(Δω_PLL) : Δω_PLL
end

# Figure 6 and the integrator of δ_IT in Figure 2: angle ahead of the PLL, its speed, and the
# derivatives of δ_IT, δ_ITmax and δ_ITmin
function _internal_angle(
    device::PSY.REGFMB1,
    x::AbstractArray{T},
    Id_max,
    Δω_PLL,
    ω0,
) where {T}
    Idinv, δ_IT = x[2], x[9]
    δ_max, kI = _max_angle(device), PSY.get_kI(device)
    upper, dδ_ITmax_dt = _limited_pi(Id_max - Idinv, x[13], 0.0, kI, 0.0, δ_max)
    lower, dδ_ITmin_dt =
        _limited_pi(-PSY.get_Ke(device) * Id_max - Idinv, x[14], 0.0, kI, -δ_max, 0.0)
    lower, dlower_dt =
        PSY.get_ESFlag(device) ? (lower, dδ_ITmin_dt) : (zero(T), zero(T))
    dδ_IT_dt = _limited_derivative(
        ω0 * (x[7] - 1.0 - Δω_PLL),
        δ_IT,
        lower,
        upper,
        dlower_dt,
        dδ_ITmax_dt,
    )
    dδ_dt = δ_IT > upper ? dδ_ITmax_dt : (δ_IT < lower ? dlower_dt : dδ_IT_dt)
    return _clamp(δ_IT, lower, upper), dδ_dt, dδ_IT_dt, dδ_ITmax_dt, dδ_ITmin_dt
end

# Figure 2, up to the virtual speed: derivatives of ΔP, multiplied by Tp, of ω_m and of x_D2
function _swing(device::PSY.REGFMB1, x::AbstractArray{T}, Δω_PLL, P_ref, ω_ref) where {T}
    Pinv, ΔP, ω_m, x_D2 = x[1], x[6], x[7], x[8]
    Δω = ω_m - 1.0
    droop = if PSY.get_FFlag(device)
        (ω_ref - (PSY.get_wFlag(device) ? 1.0 + Δω_PLL : ω_m)) / PSY.get_mp(device)
    else
        zero(T)
    end
    damping = PSY.get_D1(device) * Δω + PSY.get_D2(device) * (Δω - x_D2)
    P_cmd = P_ref + (PSY.get_FFlag(device) ? ΔP : zero(T))
    limits = PSY.get_dw_lim(device)
    _, dω_m_dt = _limited_pi(
        P_cmd - Pinv - damping,
        ω_m,
        0.0,
        1 / (2 * PSY.get_H(device)),
        1.0 + limits.min,
        1.0 + limits.max,
    )
    return low_pass_mass_matrix(droop, ΔP, 1.0, PSY.get_Tp(device))[2],
    dω_m_dt,
    PSY.get_wD(device) * (Δω - x_D2)
end

get_inner_vars_count(::PSY.REGFMB1) = 0

function device_mass_matrix_entries!(
    mass_matrix::AbstractArray,
    wrapper::DynamicWrapper{PSY.REGFMB1},
)
    device = get_device(wrapper)
    global_index = get_global_index(wrapper)
    for (state, T) in (
        (:Pinv, PSY.get_TPf(device)),
        (:Idinv, _current_filter_time(device)),
        (:Iqinv, _current_filter_time(device)),
        (:Qinv, PSY.get_TQf(device)),
        (:Vinv, _voltage_filter_time(device)),
        (:ΔP, PSY.get_Tp(device)),
    )
        mass_matrix[global_index[state], global_index[state]] = T
    end
    return
end

function device!(
    device_states::AbstractArray{T},
    output_ode::AbstractArray{T},
    voltage_r::T,
    voltage_i::T,
    current_r::AbstractArray{T},
    current_i::AbstractArray{T},
    global_vars::AbstractArray{T},
    ::AbstractArray{T},
    wrapper::DynamicWrapper{PSY.REGFMB1},
    h,
    t,
) where {T <: ACCEPTED_REAL_TYPES}
    if get_connection_status(wrapper) < 1.0
        output_ode .= .-device_states
        return
    end
    device = get_device(wrapper)
    ω_sys = global_vars[GLOBAL_VAR_SYS_FREQ_INDEX]
    ω0 = 2 * π * get_system_base_frequency(wrapper)
    x = device_states
    δ_PLL = x[12]
    V = complex(voltage_r, voltage_i)

    # Internal voltage
    Id_max, Iq_max = _current_limits(device, x[2], x[3])
    E, dx_E_dt, E_min, E_max = _internal_voltage(
        device,
        x,
        Iq_max,
        get_V_ref(wrapper),
        get_Q_ref(wrapper),
    )
    Δω_PLL, dx_PLL_dt, speed_PLL = _pll(device, x, V)
    δ, _, dδ_IT_dt, dδ_ITmax_dt, dδ_ITmin_dt =
        _internal_angle(device, x, Id_max, Δω_PLL, ω0)
    dΔP, dω_m_dt, dx_D2_dt =
        _swing(device, x, Δω_PLL, get_P_ref(wrapper), get_ω_ref(wrapper))

    # The measurements see the current after its limit
    I = complex(_limited_source_current(device, E, δ_PLL + δ, voltage_r, voltage_i)...)
    S = V * conj(I)
    I_dq = I * cis(-δ_PLL)
    lag(u, y, T) = low_pass_mass_matrix(u, y, 1.0, T)[2]
    TIf, TVf = _current_filter_time(device), _voltage_filter_time(device)

    output_ode[1] = lag(real(S), x[1], PSY.get_TPf(device))
    output_ode[2] = lag(real(I_dq), x[2], TIf)
    output_ode[3] = lag(imag(I_dq), x[3], TIf)
    output_ode[4] = lag(imag(S), x[4], PSY.get_TQf(device))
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

    base_power_ratio = PSY.get_base_power(device) / get_system_base_power(wrapper)
    current_r[1] += real(I) * base_power_ratio
    current_i[1] += imag(I) * base_power_ratio
    return
end

_get_frequency_state(wrapper::DynamicWrapper{PSY.REGFMB1}) =
    get_global_index(wrapper)[:ω_m]

# The angle of the internal voltage is the sum of two states.
_get_angle_state(wrapper::DynamicWrapper{PSY.REGFMB1}) =
    get_global_index(wrapper)[:δ_PLL]

_get_angle(wrapper::DynamicWrapper{PSY.REGFMB1}, x) =
    x[get_global_index(wrapper)[:δ_PLL]] + x[get_global_index(wrapper)[:δ_IT]]

# The integrator of the PLL has this speed in the long run, and it does not jump at an event.
_get_frame_speed(wrapper::DynamicWrapper{PSY.REGFMB1}, ::Nothing) =
    (get_global_index(wrapper)[:x_PLL], 1.0)
