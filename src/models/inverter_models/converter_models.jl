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
