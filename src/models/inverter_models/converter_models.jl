function mass_matrix_converter_entries!(
    mass_matrix,
    converter::C,
    global_index::Base.ImmutableDict{Symbol, Int64},
) where {C <: PSY.Converter}
    @debug "Using default mass matrix entries $C"
end

function mdl_converter_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{PSY.AverageConverter, AP, RP, IC, DC, P, F, L},
    },
    h,
    t,
) where {
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    F <: PSY.Filter,
    L <: Union{Nothing, PSY.CurrentLimitation},
}

    #Obtain inner variables for component
    md = inner_vars[md_var]
    mq = inner_vars[mq_var]
    Vdc = inner_vars[Vdc_var]
    θ_oc = inner_vars[θ_oc_var]

    #Transform reference frame to grid reference frame
    m_ri = dq_ri(θ_oc + pi / 2) * [md; mq]

    #Update inner_vars
    inner_vars[Vr_cnv_var] = m_ri[R] * Vdc
    inner_vars[Vi_cnv_var] = m_ri[I] * Vdc
    return
end

# Time constant (s) of the active current toward zero, where its rate limit begins to act. A rate
# that jumps at zero can stop `Rodas5P`.
const ZERO_APPROACH_TIME = 1e-3

# Rate limits (pu/s) of the currents of the WECC converters and of DER_A, for the recovery after a
# fault. The active one acts away from zero, and the reactive power at the start selects the other.
_active_rate_limits(Ip, Rrpwr) =
    (-max(Rrpwr, Ip / ZERO_APPROACH_TIME), max(Rrpwr, -Ip / ZERO_APPROACH_TIME))
# Without reactive power there is no limit, so that a rounding error does not select a side.
_reactive_rate_limits(Q_ref, Iqr_min, Iqr_max) = (
    Q_ref < -BOUNDS_TOLERANCE ? Iqr_min : -Inf,
    Q_ref > BOUNDS_TOLERANCE ? Iqr_max : Inf,
)

# Voltage of a current source converter with a parallel source impedance, behind an RLFilter.
function _rl_converter_voltage(
    Ir_cnv, Ii_cnv, Vr_inv, Vi_inv, rf, lf, R_source, X_source)
    if lf != 0.0 || rf != 0.0
        Z_source_mag_sq = R_source^2 + X_source^2
        Zf_mag_sq = rf^2 + lf^2
        r_total_ratio = rf / Zf_mag_sq + R_source / Z_source_mag_sq
        l_total_ratio = lf / Zf_mag_sq + X_source / Z_source_mag_sq
        denom = 1.0 / (r_total_ratio^2 + l_total_ratio^2)
        rf_ratio = rf / Zf_mag_sq
        lf_ratio = lf / Zf_mag_sq
        Vr_cnv =
            denom * (
                (Ir_cnv + Vi_inv * lf_ratio + Vr_inv * rf_ratio) * r_total_ratio -
                (Ii_cnv + Vi_inv * rf_ratio - Vr_inv * lf_ratio) * l_total_ratio
            )
        Vi_cnv =
            denom * (
                (Ir_cnv + Vi_inv * lf_ratio + Vr_inv * rf_ratio) * l_total_ratio +
                (Ii_cnv + Vi_inv * rf_ratio - Vr_inv * lf_ratio) * r_total_ratio
            )
    else
        Vr_cnv = Vr_inv
        Vi_cnv = Vi_inv
    end
    return Vr_cnv, Vi_cnv
end

function mdl_converter_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            PSY.RenewableEnergyConverterTypeA,
            AP,
            RP,
            IC,
            DC,
            P,
            PSY.RLFilter,
            L,
        },
    },
    h,
    t,
) where {
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Obtain inner variables for component
    V_R = inner_vars[Vr_filter_var]
    V_I = inner_vars[Vi_filter_var]
    V_t = sqrt(V_R^2 + V_I^2)
    # The current follows a lag of the voltage. See `voltage_lag.jl`.
    Vr_lag, Vi_lag = _get_lagged_voltage(dynamic_device, device_states)
    θ = atan(Vi_lag, Vr_lag)
    Ip_cmd = inner_vars[Id_ic_var]
    Iq_cmd = inner_vars[Iq_ic_var]

    #Get Converter parameters
    converter = PSY.get_converter(dynamic_device)
    T_g = PSY.get_T_g(converter)
    Rrpwr = PSY.get_Rrpwr(converter)
    Brkpt = PSY.get_Brkpt(converter)
    Zerox = PSY.get_Zerox(converter)
    Lvpl1 = PSY.get_Lvpl1(converter)
    Vo_lim = PSY.get_Vo_lim(converter)
    Lv_pnt0, Lv_pnt1 = PSY.get_Lv_pnts(converter)
    # Io_lim = PSY.get_Io_lim(converter)
    T_fltr = PSY.get_T_fltr(converter)
    K_hv = PSY.get_K_hv(converter)
    Iqr_min, Iqr_max = PSY.get_Iqr_lims(converter)
    Lvpl_sw = PSY.get_Lvpl_sw(converter)
    Q_ref = PSY.get_Q_ref(converter)
    R_source = PSY.get_R_source(converter)
    X_source = PSY.get_X_source(converter)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.RenewableEnergyConverterTypeA)
    #Define internal states for Converter
    internal_states = @view device_states[local_ix]
    Ip = internal_states[1]
    Iq = internal_states[2]
    Vmeas = internal_states[3]

    # Compute additional variables
    # Active Power Part
    #Update Ip ramp limits
    Rp_dn, Rp_up = _active_rate_limits(Ip, Rrpwr)
    #LVPL is the upper limit of the state
    LVPL = if Lvpl_sw == 1
        get_LVPL_gain(Vmeas, Zerox, Brkpt, Lvpl1)
    else
        oftype(Vmeas, Inf)
    end
    Ip_sat, dIp_dt = low_pass_nonwindup_ramp_limits(
        Ip_cmd,
        Ip,
        1.0,
        T_g,
        -Inf,
        LVPL,
        Rp_dn,
        Rp_up,
    )
    #Get Low Voltage Active Current Management Gain
    G_lv = get_LV_current_gain(hypot(Vr_lag, Vi_lag), Lv_pnt0, Lv_pnt1)

    # Reactive Power Part
    #Update Iq ramp limits
    Rq_dn, Rq_up = _reactive_rate_limits(Q_ref, Iqr_min, Iqr_max)
    dIq_dt = clamp((1.0 / T_g) * (Iq_cmd - Iq), Rq_dn, Rq_up)
    Iq_extra = max(K_hv * (V_t - Vo_lim), 0.0)
    Id_cnv = G_lv * Ip_sat
    Iq_cnv = -Iq - Iq_extra
    #Reference Transformation
    Ir_cnv = Id_cnv * cos(θ) - Iq_cnv * sin(θ)
    Ii_cnv = Id_cnv * sin(θ) + Iq_cnv * cos(θ)

    ###
    #Obtain parameters
    filt = PSY.get_filter(dynamic_device)
    rf = PSY.get_rf(filt)
    lf = PSY.get_lf(filt)

    #Compute converter voltage
    Vr_cnv, Vi_cnv = _rl_converter_voltage(
        Ir_cnv, Ii_cnv, V_R, V_I, rf, lf, R_source, X_source)

    #Update ODEs
    output_ode[local_ix[1]] = dIp_dt
    output_ode[local_ix[2]] = dIq_dt
    output_ode[local_ix[3]] = (1.0 / T_fltr) * (V_t - Vmeas)

    #Update inner_vars
    inner_vars[Ir_cnv_var] = Ir_cnv
    inner_vars[Ii_cnv_var] = Ii_cnv
    inner_vars[Vr_cnv_var] = Vr_cnv
    inner_vars[Vi_cnv_var] = Vi_cnv
    return
end

function mdl_converter_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{
        PSY.DynamicInverter{
            PSY.RenewableEnergyVoltageConverterTypeA,
            AP,
            RP,
            IC,
            DC,
            P,
            PSY.LCLFilter,
            L,
        },
    },
    h,
    t,
) where {
    AP <: PSY.ActivePowerControl,
    RP <: PSY.ReactivePowerControl,
    IC <: PSY.InnerControl,
    DC <: PSY.DCSource,
    P <: PSY.ReferenceFrameRotation,
    L <: Union{Nothing, PSY.CurrentLimitation},
}
    #Obtain inner variables for component
    V_R = inner_vars[Vr_filter_var]
    V_I = inner_vars[Vi_filter_var]
    V_t = sqrt(V_R^2 + V_I^2)
    θ = atan(V_I, V_R)
    Ip_cmd = inner_vars[Id_ic_var]
    Iq_cmd = inner_vars[Iq_ic_var]

    #Get Converter parameters
    converter = PSY.get_converter(dynamic_device)
    T_g = PSY.get_T_g(converter)
    Rrpwr = PSY.get_Rrpwr(converter)
    Brkpt = PSY.get_Brkpt(converter)
    Zerox = PSY.get_Zerox(converter)
    Lvpl1 = PSY.get_Lvpl1(converter)
    Vo_lim = PSY.get_Vo_lim(converter)
    Lv_pnt0, Lv_pnt1 = PSY.get_Lv_pnts(converter)
    # Io_lim = PSY.get_Io_lim(converter)
    T_fltr = PSY.get_T_fltr(converter)
    K_hv = PSY.get_K_hv(converter)
    Iqr_min, Iqr_max = PSY.get_Iqr_lims(converter)
    Lvpl_sw = PSY.get_Lvpl_sw(converter)
    Q_ref = PSY.get_Q_ref(converter)

    #Obtain indices for component w/r to device
    local_ix = get_local_state_ix(dynamic_device, PSY.RenewableEnergyVoltageConverterTypeA)
    #Define internal states for Converter
    internal_states = @view device_states[local_ix]
    Ip = internal_states[1]
    Iq = internal_states[2]
    Vmeas = internal_states[3]

    # Compute additional variables
    # Active Power Part
    #Update Ip ramp limits
    Rp_dn, Rp_up = _active_rate_limits(Ip, Rrpwr)
    #LVPL is the upper limit of the state
    LVPL = if Lvpl_sw == 1
        get_LVPL_gain(Vmeas, Zerox, Brkpt, Lvpl1)
    else
        oftype(Vmeas, Inf)
    end
    Ip_sat, dIp_dt = low_pass_nonwindup_ramp_limits(
        Ip_cmd,
        Ip,
        1.0,
        T_g,
        -Inf,
        LVPL,
        Rp_dn,
        Rp_up,
    )
    #Get Low Voltage Active Current Management Gain
    G_lv = get_LV_current_gain(V_t, Lv_pnt0, Lv_pnt1)

    # Reactive Power Part
    #Update Iq ramp limits
    Rq_dn, Rq_up = _reactive_rate_limits(Q_ref, Iqr_min, Iqr_max)
    dIq_dt = clamp((1.0 / T_g) * (Iq_cmd - Iq), Rq_dn, Rq_up)
    Iq_extra = max(K_hv * (V_t - Vo_lim), 0.0)
    Id_cnv = G_lv * Ip_sat
    Iq_cnv = -Iq - Iq_extra
    # Voltage Calculation
    filt = PSY.get_filter(dynamic_device)
    rf = PSY.get_rf(filt)
    lf = PSY.get_lf(filt)
    Eq_calc = Iq_cnv * rf + Id_cnv * lf
    Ed_calc = V_t + Id_cnv * rf - Iq_cnv * lf
    #Reference Transformation
    Er_cnv = Ed_calc * cos(θ) - Eq_calc * sin(θ)
    Ei_cnv = Ed_calc * sin(θ) + Eq_calc * cos(θ)

    #Update ODEs
    output_ode[local_ix[1]] = dIp_dt
    output_ode[local_ix[2]] = dIq_dt
    output_ode[local_ix[3]] = (1.0 / T_fltr) * (V_t - Vmeas)

    #Update inner_vars
    inner_vars[Vr_cnv_var] = Er_cnv
    inner_vars[Vi_cnv_var] = Ei_cnv
    return
end

# A control that blocks the converter at a very low or high voltage has its own method.
_is_blocked(::PSY.InnerControl, ::DynamicWrapper) = false

_has_active_ramp_limit(Rrpwr) = Rrpwr < NO_RAMP_LIMIT

# Limit of the current phasor `I` in the frame of the voltage `V`. The axis with priority is first.
function _limit_phasor(I, V, I_max::Float64, active_priority::Bool)
    abs2(I) <= I_max^2 && return I
    Vm = _magnitude(V)
    axis = iszero(Vm) ? one(V) : V / Vm
    I_dq = I * conj(axis)
    if active_priority
        I_d = clamp(real(I_dq), -I_max, I_max)
        rest = _remaining_current(I_max, I_d)
        return complex(I_d, _clamp(imag(I_dq), -rest, rest)) * axis
    end
    I_q = clamp(imag(I_dq), -I_max, I_max)
    rest = _remaining_current(I_max, I_q)
    return complex(_clamp(real(I_dq), -rest, rest), I_q) * axis
end

# Time constant (s) of the limit of the current at the network
const CURRENT_LIMIT_TIME = 1e-3

# Current out of the converter in the network frame. The phase-locked loop has the angle `δ`.
_network_current(Ip, Iq, δ) = complex(Ip, -Iq) * complex(cos(δ), sin(δ))

# References of the current loops after the rate limits
function _limited_active_reference!(output_ode, states, converter, Ip_cmd, Vmeas)
    Vm = if PSY.get_Rate_Flag(converter)
        max(Vmeas, VOLTAGE_DIVISION_LOWER_BOUND)
    else
        one(Vmeas)
    end
    Rrpwr = PSY.get_Rrpwr(converter)
    _has_active_ramp_limit(Rrpwr) || return Ip_cmd
    limits = _active_rate_limits(states[10], Rrpwr)
    output_ode[10] = _rate_limit(Ip_cmd * Vm, states[10], limits...)
    return states[10] / Vm
end

function _limited_reactive_reference!(output_ode, states, converter, Iq_cmd)
    Iqr_lims = PSY.get_Iqr_lims(converter)
    _has_ramp_limit(Iqr_lims) || return Iq_cmd
    limits = _reactive_rate_limits(PSY.get_Q_ref(converter), Iqr_lims...)
    output_ode[end] = _rate_limit(Iq_cmd, states[end], limits...)
    return states[end]
end

function mass_matrix_converter_entries!(
    mass_matrix,
    converter::PSY.RenewableEnergyConverterTypeC,
    global_index::Base.ImmutableDict{Symbol, Int64},
)
    mass_matrix[global_index[:Vmeas], global_index[:Vmeas]] = PSY.get_T_fltr(converter)
    mass_matrix[global_index[:Ed], global_index[:Ed]] = PSY.get_T_e(converter)
    mass_matrix[global_index[:Eq], global_index[:Eq]] = PSY.get_T_e(converter)
    return
end

function _update_inner_vars!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    ω_sys::ACCEPTED_REAL_TYPES,
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGCInverter},
)
    Z = _source_impedance(PSY.get_filter(dynamic_device))
    local_ix = get_local_state_ix(dynamic_device, PSY.RenewableEnergyConverterTypeC)
    δ_pll, Ip, Iq = @view device_states[local_ix[7:9]]
    V = complex(inner_vars[Vr_inv_var], inner_vars[Vi_inv_var])
    I = _network_current(Ip, Iq, δ_pll)

    # Turn of the network frame. The phase-locked loop adds its speed in the converter equations.
    ω0 = 2 * π * get_system_base_frequency(dynamic_device)
    output_ode[local_ix[7]] = ω0 * (1.0 - ω_sys)

    # The filter gets the source voltage that gives this current.
    V_cnv = V + Z * I
    inner_vars[Vr_cnv_var], inner_vars[Vi_cnv_var] = real(V_cnv), imag(V_cnv)
    inner_vars[Vr_filter_var], inner_vars[Vi_filter_var] = real(V), imag(V)
    for (r, i) in (
        (Ir_cnv_var, Ii_cnv_var),
        (Ir_filter_var, Ii_filter_var),
        (Ir_inv_var, Ii_inv_var),
    )
        inner_vars[r], inner_vars[i] = real(I), imag(I)
    end
    return
end

function mdl_converter_ode!(
    device_states::AbstractArray{<:ACCEPTED_REAL_TYPES},
    output_ode::AbstractArray{<:ACCEPTED_REAL_TYPES},
    inner_vars::AbstractArray{<:ACCEPTED_REAL_TYPES},
    dynamic_device::DynamicWrapper{<:REGCInverter},
    h,
    t,
)
    converter = PSY.get_converter(dynamic_device)
    Z = _source_impedance(PSY.get_filter(dynamic_device))
    local_ix = get_local_state_ix(dynamic_device, PSY.RenewableEnergyConverterTypeC)
    states = @view device_states[local_ix]
    ode = @view output_ode[local_ix]
    Vmeas, ξ_Ip, ξ_Iq, Ed, Eq, ξ_pll, δ_pll, Ip, Iq = @view states[1:9]

    # Voltage and current in the frame of the phase-locked loop. The current is Ip - j Iq.
    V_network = complex(inner_vars[Vr_filter_var], inner_vars[Vi_filter_var])
    V = V_network * complex(cos(δ_pll), -sin(δ_pll))
    ode[1] =
        low_pass_mass_matrix(_magnitude(V), Vmeas, 1.0, PSY.get_T_fltr(converter))[2]

    # Current loops
    Ip_cmd, Iq_cmd = inner_vars[Id_ic_var], inner_vars[Iq_ic_var]
    Ip_ref = _limited_active_reference!(ode, states, converter, Ip_cmd, Vmeas)
    Iq_ref = _limited_reactive_reference!(ode, states, converter, Iq_cmd)
    K_ip, K_ii, I_max =
        PSY.get_K_ip(converter), PSY.get_K_ii(converter), PSY.get_I_max(converter)
    Ip_loop, ode[2] = _limited_pi(Ip_ref - Ip, ξ_Ip, K_ip, K_ii, -I_max, I_max)
    Iq_loop, ode[3] = _limited_pi(Iq_ref - Iq, ξ_Iq, K_ip, K_ii, -I_max, I_max)

    # A blocked converter gives no current, and its integrators go to zero.
    is_blocked = _is_blocked(PSY.get_inner_control(dynamic_device), dynamic_device)
    if is_blocked
        ode[2] = -ξ_Ip / CURRENT_LIMIT_TIME
        ode[3] = -ξ_Iq / CURRENT_LIMIT_TIME
    end

    # Source voltage
    E = V + Z * complex(Ip_loop, -Iq_loop)
    ode[4] = real(E) - Ed
    ode[5] = imag(E) - Eq

    # Phase-locked loop
    ω_pll, dξ_pll_dt = _limited_pi(
        imag(V),
        ξ_pll,
        PSY.get_K_ppll(converter),
        PSY.get_K_ipll(converter),
        PSY.get_w_lim(converter)...,
    )
    ode[6] = _is_frozen(dynamic_device, converter) ? zero(dξ_pll_dt) : dξ_pll_dt
    ode[7] += ω_pll

    # Limit of the current at the network
    I_source = (complex(Ed, Eq) - V) / Z
    I_limited = if is_blocked
        zero(I_source)
    else
        _limit_phasor(I_source, V, I_max, PSY.get_PQ_Flag(converter))
    end
    ode[8] = (real(I_limited) - Ip) / CURRENT_LIMIT_TIME
    ode[9] = (-imag(I_limited) - Iq) / CURRENT_LIMIT_TIME
    return
end
