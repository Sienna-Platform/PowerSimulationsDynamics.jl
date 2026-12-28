# Half width of the band around `ImaxF` where the limit is smooth, as a share of `ImaxF`
const CURRENT_LIMIT_BAND = 1e-3

_transient_current_limit(device::PSY.REGFMB1) = PSY.get_ImaxF(device)
_transient_current_limit(device::PSY.DynamicInverter) =
    PSY.get_ImaxF(PSY.get_converter(device))

# The limit cuts the magnitude of the current and keeps its angle. Zero means no limit.
# In the band the slope goes from 1 to 0, so a solver can follow a current that moves across it.
function _limited_source_current(device, E, δ, V_R, V_I)
    R, X = reim(_internal_impedance(device))
    I_max = _transient_current_limit(device)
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
function _frequency_droop(
    control::PSY.ActiveGridFormingControllerA,
    Pinv,
    x_Pmax,
    x_Pmin,
    P_ref,
)
    y, dx_max_dt, dx_min_dt = _power_limiter(
        Pinv,
        x_Pmax,
        x_Pmin,
        PSY.get_P_lim(control),
        PSY.get_kppmax(control),
        PSY.get_kipmax(control),
    )
    return PSY.get_mp(control) * (P_ref - Pinv) + y, dx_max_dt, dx_min_dt
end

# Figure 3 (b), up to the switch of VFlag
function _voltage_droop(
    control::PSY.ReactiveGridFormingControllerA,
    Qinv,
    x_Qmax,
    x_Qmin,
    V_ref,
    Q_ref,
)
    y, dx_max_dt, dx_min_dt = _power_limiter(
        Qinv,
        x_Qmax,
        x_Qmin,
        PSY.get_Q_lim(control),
        PSY.get_kpqmax(control),
        PSY.get_kiqmax(control),
    )
    return V_ref + PSY.get_mq(control) * (Q_ref - Qinv) + y, dx_max_dt, dx_min_dt
end

##################### Droop control of REGFM_A1, in the parts of an inverter #####################

# Voltage and current where the outer control measures them
_measured_phasors(::PSY.RLFilter, device_states, inner_vars, dynamic_device) = (
    complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var]),
    complex(inner_vars[Ir_filter_var], inner_vars[Ii_filter_var]),
)

function _measured_phasors(::PSY.LCLFilter, device_states, inner_vars, dynamic_device)
    ix = get_local_state_ix(dynamic_device, PSY.LCLFilter)
    return complex(device_states[ix[3]], device_states[ix[4]]),
    complex(device_states[ix[5]], device_states[ix[6]])
end

mass_matrix_outer_entries!(
    mass_matrix,
    outer::GridFormingOuterControlA,
    global_index::ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :p_oc => PSY.get_TPf(get_active_power_control(outer)),
    :q_oc => PSY.get_TQf(get_reactive_power_control(outer)),
)

mass_matrix_inner_entries!(
    mass_matrix,
    control::PSY.GridFormingVoltageControllerA,
    global_index::ImmutableDict{Symbol, Int64},
) = _set_masses!(mass_matrix, global_index, :Vt_filt => PSY.get_TVf(control))

# States of the active and of the reactive power control
function _split_outer(x, dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, GridFormingOuterControlA)
    return view(x, view(local_ix, 1:4)), view(x, view(local_ix, 5:7))
end

function _voltage_droop(dynamic_device::DynamicWrapper{<:DroopInverterA}, states)
    q_oc, x_Qmax, x_Qmin = states
    return _voltage_droop(
        PSY.get_reactive_power_control(dynamic_device),
        q_oc,
        x_Qmax,
        x_Qmin,
        get_V_ref(dynamic_device),
        get_Q_ref(dynamic_device),
    )
end

# Magnitude of the internal voltage, and the derivative of its integrator with `VFlag = true`
function _internal_voltage(control::PSY.GridFormingVoltageControllerA, states, V_cmd)
    E_min, E_max = PSY.get_E_lim(control)
    PSY.get_VFlag(control) || return clamp(V_cmd, E_min, E_max), zero(V_cmd)
    return _limited_pi(
        V_cmd - states[1],
        states[2],
        PSY.get_kpv(control),
        PSY.get_kiv(control),
        E_min,
        E_max,
    )
end

# The current follows the controls without a delay, so it comes before their equations.
function _update_inner_vars!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGFMA1Inverter},
)
    active_states, reactive_states = _split_outer(device_states, dynamic_device)
    inner_ix = get_local_state_ix(dynamic_device, PSY.GridFormingVoltageControllerA)
    V_cmd, _, _ = _voltage_droop(dynamic_device, reactive_states)
    E, _ = _internal_voltage(
        PSY.get_inner_control(dynamic_device),
        view(device_states, inner_ix),
        V_cmd,
    )
    V_r, V_i = inner_vars[Vr_inv_var], inner_vars[Vi_inv_var]
    device = get_device(dynamic_device)
    I = complex(_limited_source_current(device, E, active_states[1], V_r, V_i)...)

    # The filter gets the source voltage that gives this current.
    V_cnv = complex(V_r, V_i) + _internal_impedance(device) * I
    inner_vars[Vr_cnv_var], inner_vars[Vi_cnv_var] = real(V_cnv), imag(V_cnv)
    inner_vars[Vr_filter_var], inner_vars[Vi_filter_var] = V_r, V_i
    for (r, i) in (
        (Ir_cnv_var, Ii_cnv_var),
        (Ir_filter_var, Ii_filter_var),
        (Ir_inv_var, Ii_inv_var),
    )
        inner_vars[r], inner_vars[i] = real(I), imag(I)
    end
    return
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:DroopInverterA},
    h,
    t,
)
    active = PSY.get_active_power_control(dynamic_device)
    reactive = PSY.get_reactive_power_control(dynamic_device)
    active_states, reactive_states = _split_outer(device_states, dynamic_device)
    active_ode, reactive_ode = _split_outer(output_ode, dynamic_device)
    θ_oc, p_oc, x_Pmax, x_Pmin = active_states
    filter = PSY.get_filter(dynamic_device)
    V, I = _measured_phasors(filter, device_states, inner_vars, dynamic_device)
    S = V * conj(I)

    Δω, active_ode[3], active_ode[4] =
        _frequency_droop(active, p_oc, x_Pmax, x_Pmin, get_P_ref(dynamic_device))
    ω_oc = Δω + get_ω_ref(dynamic_device)
    ω0 = 2 * π * get_system_base_frequency(dynamic_device)
    active_ode[1] = ω0 * (ω_oc - ω_sys)
    active_ode[2] = low_pass_mass_matrix(real(S), p_oc, 1.0, PSY.get_TPf(active))[2]

    q_oc = reactive_states[1]
    V_cmd, reactive_ode[2], reactive_ode[3] =
        _voltage_droop(dynamic_device, reactive_states)
    reactive_ode[1] = low_pass_mass_matrix(imag(S), q_oc, 1.0, PSY.get_TQf(reactive))[2]

    inner_vars[θ_oc_var] = θ_oc
    inner_vars[ω_oc_var] = ω_oc
    inner_vars[V_oc_var] = V_cmd
    return
end

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGFMA1Inverter},
    h,
    t,
)
    control = PSY.get_inner_control(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.GridFormingVoltageControllerA)
    states, ode = view(device_states, local_ix), view(output_ode, local_ix)
    V = _magnitude(complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var]))
    ode[1] = low_pass_mass_matrix(V, states[1], 1.0, PSY.get_TVf(control))[2]
    if PSY.get_VFlag(control)
        _, ode[2] = _internal_voltage(control, states, inner_vars[V_oc_var])
    end
    return
end

# `_update_inner_vars!` gives the voltage and the current of this converter.
mdl_converter_ode!(
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::DynamicWrapper{<:REGFMA1Inverter},
    h,
    t,
) = nothing

# The frequency of the droop is not a state, so it cannot turn the frame of the network.
_get_frequency_state(::DynamicWrapper{<:DroopInverterA}) = 0

########################## Virtual synchronous machine REGFM_B1 ##################################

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
