# Half width of the band around `ImaxF` where the limit is smooth, as a share of `ImaxF`
const CURRENT_LIMIT_BAND = 1e-3

# The limit cuts the magnitude of the current and keeps its angle. Zero means no limit.
# In the band the slope goes from 1 to 0, so a solver can follow a current that moves across it.
function _limited_source_current(device, E, δ, V_R, V_I)
    R, X = reim(_internal_impedance(device))
    I_max = PSY.get_ImaxF(PSY.get_converter(device))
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
    _set_source_current!(inner_vars, get_device(dynamic_device), E, active_states[1])
    return
end

# Current of the internal voltage `E` at the angle `δ`. The filter gets the source voltage that
# gives this current.
function _set_source_current!(inner_vars, device, E, δ)
    V_r, V_i = inner_vars[Vr_inv_var], inner_vars[Vi_inv_var]
    I = complex(_limited_source_current(device, E, δ, V_r, V_i)...)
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

# `_update_inner_vars!` gives the voltage and the current of these converters.
mdl_converter_ode!(
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::DynamicWrapper{<:GridFormingSourceInverter},
    h,
    t,
) = nothing

# The frequency of the droop is not a state, so it cannot turn the frame of the network.
_get_frequency_state(::DynamicWrapper{<:DroopInverterA}) = 0

############### Virtual synchronous machine of REGFM_B1, in the parts of an inverter ###############

# Without a delay of the current, its limit depends on the current that it limits, and the equations
# have no continuous solution.
# With a filter faster than the approach, the speed of a limit pushes the integrator away from it.
const MIN_LIMIT_FILTER_TIME = INTEGRATOR_APPROACH_TIME

_current_filter_time(control::PSY.GridFormingVoltageControllerB) =
    max(PSY.get_TIf(control), MIN_LIMIT_FILTER_TIME)

_voltage_filter_time(control::PSY.GridFormingVoltageControllerB) =
    max(PSY.get_TVf(control), MIN_LIMIT_FILTER_TIME)

# Table 1: zero or less means one divided by the reactance `X`
_steady_current_limit(control::PSY.GridFormingVoltageControllerB, X) =
    PSY.get_ImaxSS(control) > 0.0 ? PSY.get_ImaxSS(control) : 1 / X

# Table 1: zero means 1
_priority_factor(control::PSY.GridFormingVoltageControllerB) =
    iszero(PSY.get_kf(control)) ? 1.0 : PSY.get_kf(control)

# Equation (12)
_max_angle(control::PSY.GridFormingVoltageControllerB, X) =
    asin(min(X * _steady_current_limit(control, X), 1.0))

# Figure 5: limits of the active and the reactive current
function _current_limits(
    control::PSY.GridFormingVoltageControllerB,
    X,
    Id_filt::T,
    Iq_filt::T,
) where {T}
    I_max = _steady_current_limit(control, X)
    first_limit = T(_priority_factor(control) * I_max)
    rest = _remaining_current(I_max, PSY.get_PQFlag(control) ? Id_filt : Iq_filt)
    return PSY.get_PQFlag(control) ? (first_limit, rest) : (rest, first_limit)
end

# Figure 3, up to the voltage controller. Only the droop with the current uses `Iq_filt`.
_voltage_droop(
    control::PSY.ReactiveGridFormingControllerB,
    q_oc,
    Iq_filt,
    V_ref,
    Q_ref,
) = V_ref + PSY.get_mq(control) * (PSY.get_VdrpFlag(control) ? Iq_filt : Q_ref - q_oc)

# Figure 3, with the limits of equations (10) and (11): internal voltage, derivative of its
# integrator without the limits, and the two limits
function _internal_voltage(control::PSY.GridFormingVoltageControllerB, X, states, V_cmd)
    Vt_filt, x_E, Id_filt, Iq_filt = states
    _, Iq_max = _current_limits(control, X, Id_filt, Iq_filt)
    E_min = _magnitude(complex(Vt_filt - Iq_max * X, Id_filt * X))
    E_max = _magnitude(complex(Vt_filt + Iq_max * X, Id_filt * X))
    u, kiv = V_cmd - Vt_filt, PSY.get_kiv(control)
    E, _ = _limited_pi(u, x_E, PSY.get_kpv(control), kiv, E_min, E_max)
    return E, kiv * u, E_min, E_max
end

# Speeds of the two limits, from those of `Id_filt` and `Vt_filt`
function _voltage_limit_speeds(
    control::PSY.GridFormingVoltageControllerB,
    X,
    states::AbstractArray{T},
    dId_dt,
    dV_dt,
) where {T}
    Vt_filt, _, Id_filt, Iq_filt = states
    _, Iq_max = _current_limits(control, X, Id_filt, Iq_filt)
    # With reactive priority, `Iq_max` is constant. With active priority, its speed goes to infinity
    # where it reaches zero, and that would trap the solver.
    top_speed = _steady_current_limit(control, X) / INTEGRATOR_APPROACH_TIME
    is_constant = !PSY.get_PQFlag(control) || iszero(Iq_max)
    dIq_max_dt =
        is_constant ? zero(T) : clamp(-Id_filt * dId_dt / Iq_max, -top_speed, top_speed)
    return map((-X, X)) do X_q
        E = complex(Vt_filt + X_q * Iq_max, X * Id_filt)
        dE_dt = complex(dV_dt + X_q * dIq_max_dt, X * dId_dt)
        size = _magnitude(E)
        return iszero(size) ? zero(T) : real(conj(E) * dE_dt) / size
    end
end

# Figure 6: lower and upper limit of the angle ahead of the PLL, and their derivatives
function _angle_limits(control::PSY.GridFormingVoltageControllerB, X, states)
    _, _, Id_filt, Iq_filt, x_max, x_min = states
    Id_max, _ = _current_limits(control, X, Id_filt, Iq_filt)
    δ_top, kI = _max_angle(control, X), PSY.get_kI(control)
    upper, dupper_dt = _limited_pi(Id_max - Id_filt, x_max, 0.0, kI, 0.0, δ_top)
    lower, dlower_dt =
        _limited_pi(-PSY.get_Ke(control) * Id_max - Id_filt, x_min, 0.0, kI, -δ_top, 0.0)
    return lower, upper, dlower_dt, dupper_dt
end

# Angle ahead of the PLL after its limits, its derivative, and the derivative of the angle `δ` of
# the swing equation, which is `dδ_dt` while it is free
function _limited_angle(control::PSY.GridFormingVoltageControllerB, X, states, δ, dδ_dt)
    lower, upper, dlower_dt, dupper_dt = _angle_limits(control, X, states)
    if !PSY.get_ESFlag(control)
        lower, dlower_dt = zero(lower), zero(dlower_dt)
    end
    dδ_dt = _limited_derivative(dδ_dt, δ, lower, upper, dlower_dt, dupper_dt)
    d_output = δ > upper ? dupper_dt : (δ < lower ? dlower_dt : dδ_dt)
    return _clamp(δ, lower, upper), d_output, dδ_dt
end

_is_frozen(pll::PSY.LimitedPLL, V) = _magnitude(V) < PSY.get_V_frz(pll)

# Figure 4: frequency deviation and derivative of its integrator. At low voltage the angle stops,
# but the output keeps the part of the integrator.
function _pll_deviation(pll::PSY.LimitedPLL, ε_pll, θ_pll, V)
    Vq = imag(V * cis(-θ_pll))
    return _limited_pi(
        _is_frozen(pll, V) ? zero(Vq) : Vq,
        ε_pll,
        PSY.get_kp_pll(pll),
        PSY.get_ki_pll(pll),
        PSY.get_dw_lim(pll)...,
    )
end

# Figure 2, up to the virtual speed: derivatives of ω_oc, of ΔP multiplied by Tp, and of x_D2
function _swing(
    control::PSY.ActiveGridFormingControllerB,
    states::AbstractArray{T},
    ω_pll,
    P_ref,
    ω_ref,
) where {T}
    _, ω_oc, p_oc, ΔP, x_D2 = states
    Δω = ω_oc - 1.0
    droop = if PSY.get_FFlag(control)
        (ω_ref - (PSY.get_wFlag(control) ? ω_pll : ω_oc)) / PSY.get_mp(control)
    else
        zero(T)
    end
    damping = PSY.get_D1(control) * Δω + PSY.get_D2(control) * (Δω - x_D2)
    P_cmd = P_ref + (PSY.get_FFlag(control) ? ΔP : zero(T))
    limits = PSY.get_dw_lim(control)
    _, dω_dt = _limited_pi(
        P_cmd - p_oc - damping,
        ω_oc,
        0.0,
        1 / (2 * PSY.get_H(control)),
        1.0 + limits.min,
        1.0 + limits.max,
    )
    return dω_dt,
    low_pass_mass_matrix(droop, ΔP, 1.0, PSY.get_Tp(control))[2],
    PSY.get_wD(control) * (Δω - x_D2)
end

mass_matrix_outer_entries!(
    mass_matrix,
    outer::GridFormingOuterControlB,
    global_index::ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :p_oc => PSY.get_TPf(get_active_power_control(outer)),
    :ΔP => PSY.get_Tp(get_active_power_control(outer)),
    :q_oc => PSY.get_TQf(get_reactive_power_control(outer)),
)

mass_matrix_inner_entries!(
    mass_matrix,
    control::PSY.GridFormingVoltageControllerB,
    global_index::ImmutableDict{Symbol, Int64},
) = _set_masses!(
    mass_matrix,
    global_index,
    :Vt_filt => _voltage_filter_time(control),
    :Id_filt => _current_filter_time(control),
    :Iq_filt => _current_filter_time(control),
)

_reactance(dynamic_device) = PSY.get_lf(PSY.get_filter(dynamic_device))

_inner_states(x, dynamic_device::DynamicWrapper{<:REGFMB1Inverter}) =
    view(x, get_local_state_ix(dynamic_device, PSY.GridFormingVoltageControllerB))

# Another inner control does not use the droop with the current.
_reactive_current(::PSY.InnerControl, device_states, dynamic_device) =
    zero(eltype(device_states))
_reactive_current(::PSY.GridFormingVoltageControllerB, device_states, dynamic_device) =
    _inner_states(device_states, dynamic_device)[4]

function _voltage_droop(
    dynamic_device::DynamicWrapper{<:VirtualMachineInverterB},
    device_states,
)
    outer_ix = get_local_state_ix(dynamic_device, GridFormingOuterControlB)
    return _voltage_droop(
        PSY.get_reactive_power_control(dynamic_device),
        device_states[outer_ix[6]],
        _reactive_current(
            PSY.get_inner_control(dynamic_device),
            device_states,
            dynamic_device,
        ),
        get_V_ref(dynamic_device),
        get_Q_ref(dynamic_device),
    )
end

# The current follows the controls without a delay, so it comes before their equations.
function _update_inner_vars!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGFMB1Inverter},
)
    control, X = PSY.get_inner_control(dynamic_device), _reactance(dynamic_device)
    states = _inner_states(device_states, dynamic_device)
    θ_oc =
        device_states[first(get_local_state_ix(dynamic_device, GridFormingOuterControlB))]
    θ_pll = device_states[last(get_local_state_ix(dynamic_device, PSY.LimitedPLL))]
    V_cmd = _voltage_droop(dynamic_device, device_states)
    E, _ = _internal_voltage(control, X, states, V_cmd)
    δ, _ = _limited_angle(control, X, states, θ_oc - θ_pll, zero(θ_oc))
    _set_source_current!(inner_vars, get_device(dynamic_device), E, θ_pll + δ)
    return
end

function mdl_freq_estimator_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:LimitedPLLInverter},
    h,
    t,
)
    external_ix = get_input_port_ix(dynamic_device, PSY.LimitedPLL)
    filter = PSY.get_filter(dynamic_device)
    V = complex(_pll_voltage(filter, device_states, inner_vars, external_ix)...)
    pll = PSY.get_reference_frame_rotation(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, PSY.LimitedPLL)
    ε_pll, θ_pll = device_states[local_ix[1]], device_states[local_ix[2]]

    Δω, output_ode[local_ix[1]] = _pll_deviation(pll, ε_pll, θ_pll, V)
    speed = _is_frozen(pll, V) ? zero(Δω) : Δω
    ω0 = 2 * π * get_system_base_frequency(dynamic_device)
    output_ode[local_ix[2]] = ω0 * (1.0 + speed - ω_sys)

    inner_vars[ω_freq_estimator_var] = 1.0 + Δω
    inner_vars[θ_freq_estimator_var] = θ_pll
    return
end

# Derivative of the angle of the swing equation. An inner control can limit it.
_swing_angle_derivative(
    ::PSY.InnerControl,
    device_states,
    inner_vars,
    θ_oc,
    ω_oc,
    ω_sys,
    ω0,
    dynamic_device,
) = ω0 * (ω_oc - ω_sys)

# The integrator of Figure 2 has the angle ahead of the PLL, and its limits move.
function _swing_angle_derivative(
    control::PSY.GridFormingVoltageControllerB,
    device_states,
    inner_vars,
    θ_oc,
    ω_oc,
    ω_sys,
    ω0,
    dynamic_device,
)
    ω_pll, θ_pll = inner_vars[ω_freq_estimator_var], inner_vars[θ_freq_estimator_var]
    V = complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var])
    is_frozen = _is_frozen(PSY.get_reference_frame_rotation(dynamic_device), V)
    states = _inner_states(device_states, dynamic_device)
    X = _reactance(dynamic_device)
    _, _, dδ_dt =
        _limited_angle(control, X, states, θ_oc - θ_pll, ω0 * (ω_oc - ω_pll))
    return dδ_dt + ω0 * ((is_frozen ? one(ω_pll) : ω_pll) - ω_sys)
end

function mdl_outer_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    dynamic_device::DynamicWrapper{<:VirtualMachineInverterB},
    h,
    t,
)
    active = PSY.get_active_power_control(dynamic_device)
    reactive = PSY.get_reactive_power_control(dynamic_device)
    local_ix = get_local_state_ix(dynamic_device, GridFormingOuterControlB)
    states, ode = view(device_states, local_ix), view(output_ode, local_ix)
    θ_oc, ω_oc, p_oc, _, _, q_oc = states
    filter = PSY.get_filter(dynamic_device)
    V, I = _measured_phasors(filter, device_states, inner_vars, dynamic_device)
    S = V * conj(I)

    ode[1] = _swing_angle_derivative(
        PSY.get_inner_control(dynamic_device),
        device_states,
        inner_vars,
        θ_oc,
        ω_oc,
        ω_sys,
        2 * π * get_system_base_frequency(dynamic_device),
        dynamic_device,
    )
    ode[2], ode[4], ode[5] = _swing(
        active,
        states,
        inner_vars[ω_freq_estimator_var],
        get_P_ref(dynamic_device),
        get_ω_ref(dynamic_device),
    )
    ode[3] = low_pass_mass_matrix(real(S), p_oc, 1.0, PSY.get_TPf(active))[2]
    ode[6] = low_pass_mass_matrix(imag(S), q_oc, 1.0, PSY.get_TQf(reactive))[2]

    inner_vars[θ_oc_var] = θ_oc
    inner_vars[ω_oc_var] = ω_oc
    inner_vars[V_oc_var] = _voltage_droop(dynamic_device, device_states)
    return
end

function mdl_inner_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGFMB1Inverter},
    h,
    t,
)
    control, X = PSY.get_inner_control(dynamic_device), _reactance(dynamic_device)
    states = _inner_states(device_states, dynamic_device)
    ode = _inner_states(output_ode, dynamic_device)
    V = complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var])
    # The measurements see the current after its limit.
    I = complex(inner_vars[Ir_filter_var], inner_vars[Ii_filter_var])
    I_dq = I * cis(-inner_vars[θ_freq_estimator_var])
    TVf, TIf = _voltage_filter_time(control), _current_filter_time(control)

    ode[1] = low_pass_mass_matrix(_magnitude(V), states[1], 1.0, TVf)[2]
    ode[3] = low_pass_mass_matrix(real(I_dq), states[3], 1.0, TIf)[2]
    ode[4] = low_pass_mass_matrix(imag(I_dq), states[4], 1.0, TIf)[2]
    _, dx_E_dt, E_min, E_max =
        _internal_voltage(control, X, states, inner_vars[V_oc_var])
    limit_speeds = _voltage_limit_speeds(control, X, states, ode[3] / TIf, ode[1] / TVf)
    ode[2] = _limited_derivative(dx_E_dt, states[2], E_min, E_max, limit_speeds...)
    _, _, ode[6], ode[5] = _angle_limits(control, X, states)
    return
end

# The integrator of the PLL has this speed in the long run, and it does not jump at an event.
_get_frame_speed(wrapper::DynamicWrapper{<:REGFMB1Inverter}, ::Nothing) =
    (get_global_index(wrapper)[:ε_pll], 1.0)
