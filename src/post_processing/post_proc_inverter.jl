"""
Function to obtain the output current time series of a Dynamic Inverter model out of the DAE Solution. It receives the simulation inputs,
the dynamic device and bus voltage. It is dispatched for device type to compute the specific current.

"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::G,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}

    #Obtain Data
    sys = get_system(res)

    #Get machine
    filt = PSY.get_filter(dynamic_device)
    converter = PSY.get_converter(dynamic_device)
    Sbase = PSY.get_base_power(sys)
    basepower = PSY.get_base_power(dynamic_device)
    base_power_ratio = basepower / Sbase
    return _output_current(
        filt,
        converter,
        PSY.get_name(dynamic_device),
        V_R,
        V_I,
        base_power_ratio,
        res,
        dynamic_device,
        dt,
        unique_timestamps,
    )
end

"""
Function to obtain the field current time series of a Dynamic Inverter model out of the DAE Solution. It receives the simulation inputs,
the dynamic device and bus voltage. It must return nothing since field current does not exists in inverters.

"""
function compute_field_current(
    res::SimulationResults,
    dynamic_device::G,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}
    @warn("Field current does not exist in inverters. Returning zeros.")
    return (nothing, zeros(length(V_R)))
end

"""
Function to obtain the field current time series of a Dynamic Inverter model out of the DAE Solution. It receives the simulation inputs,
the dynamic device and bus voltage. It must return nothing since field voltage does not exists in inverters.

"""
function compute_field_voltage(
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}
    @warn("Field voltage does not exist in inverters. Returning zeros.")
    _, state = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)
    return (nothing, zeros(length(state)))
end

"""
Function to obtain the mechanical torque time series of a Dynamic Inverter model out of the DAE Solution. It receives the simulation inputs,
the dynamic device and bus voltage. It must return nothing since mechanical torque is not used in inverters.

"""
function compute_mechanical_torque(
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}
    @warn("Mechanical torque is not used in inverters. Returning zeros.")
    _, state = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)
    return (nothing, zeros(length(state)))
end

function compute_frequency(
    res::SimulationResults,
    dyn_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}
    outer_control = get_outer_control(dyn_device)
    frequency_estimator = PSY.get_reference_frame_rotation(dyn_device)
    return _frequency(
        outer_control,
        frequency_estimator,
        PSY.get_name(dyn_device),
        res,
        dyn_device,
        dt,
        unique_timestamps,
    )
end

"""
Function to obtain the frequency time series of a virtual inertia grid forming inverter out of the DAE Solution. It is dispatched via the OuterControl type.

"""
function _frequency(
    ::Union{
        OuterControl{PSY.VirtualInertia, PSY.ReactivePowerDroop},
        GridFormingOuterControlB,
    },
    ::F,
    name::String,
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {F <: PSY.ReferenceFrameRotation, G <: PSY.DynamicInverter}
    ts, ω = post_proc_state_series(res, (name, :ω_oc), dt, unique_timestamps)
    return ts, ω
end

"""
Function to obtain the frequency time series of a droop grid forming inverter out of the DAE Solution. It is dispatched via the OuterControl type.

"""
function _frequency(
    outer_control::OuterControl{PSY.ActivePowerDroop, PSY.ReactivePowerDroop},
    ::F,
    name::String,
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {F <: PSY.ReferenceFrameRotation, G <: PSY.DynamicInverter}
    P_ref0 = PSY.get_P_ref(get_active_power_control(outer_control))
    ω_ref0 = _frequency_ref_pu(dynamic_device, PSY.get_frequency(res.system))
    ts, p_oc = post_proc_state_series(res, (name, :p_oc), dt, unique_timestamps)
    Rp = PSY.get_Rp(outer_control.active_power_control)
    P_ref = _reference_series(res, name, :P_ref, P_ref0, ts)
    ω_ref = _reference_series(res, name, :ω_ref, ω_ref0, ts)
    ω_oc = ω_ref .+ Rp .* (P_ref .- p_oc)
    return ts, ω_oc
end

function _frequency(
    outer_control::GridFormingOuterControlA,
    ::PSY.ReferenceFrameRotation,
    name::String,
    res::SimulationResults,
    dynamic_device::PSY.DynamicInverter,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    active = get_active_power_control(outer_control)
    state(s) = post_proc_state_series(res, (name, s), dt, unique_timestamps)
    ts, p_oc = state(:p_oc)
    limiters = last(state(:x_Pmax)), last(state(:x_Pmin))
    P_ref = _reference_series(res, name, :P_ref, PSY.get_P_ref(active), ts)
    ω_ref0 = _frequency_ref_pu(dynamic_device, PSY.get_frequency(res.system))
    ω_ref = _reference_series(res, name, :ω_ref, ω_ref0, ts)
    return ts, ω_ref .+ first.(_frequency_droop.(Ref(active), p_oc, limiters..., P_ref))
end

# Active and reactive power at the capacitor of the filter, on the base of the device
function _filter_power_series(res::SimulationResults, name::String, dt, unique_timestamps)
    V_R, V_I, I_R, I_I = (
        last(post_proc_state_series(res, (name, state), dt, unique_timestamps)) for
        state in (:vr_filter, :vi_filter, :ir_filter, :ii_filter)
    )
    return V_R .* I_R .+ V_I .* I_I, V_I .* I_R .- V_R .* I_I
end

"""
Function to obtain the frequency time series of a VOC grid forming inverter out of the DAE Solution. It is dispatched via the OuterControl type.

"""
function _frequency(
    outer_control::OuterControl{
        PSY.ActiveVirtualOscillator,
        PSY.ReactiveVirtualOscillator,
    },
    ::F,
    name::String,
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {F <: PSY.ReferenceFrameRotation, G <: PSY.DynamicInverter}
    P_ref0 = PSY.get_P_ref(get_active_power_control(outer_control))
    active_power_control = get_active_power_control(outer_control)
    k1 = PSY.get_k1(active_power_control)
    ψ = PSY.get_psi(active_power_control)
    γ = ψ - pi / 2
    ts, E_oc = post_proc_state_series(res, (name, :E_oc), dt, unique_timestamps)
    p_elec_out, q_elec_out = _filter_power_series(res, name, dt, unique_timestamps)
    P_ref = _reference_series(res, name, :P_ref, P_ref0, ts)
    # The reference at the start is the reactive power at the start.
    _, Q_ref0 = _filter_power_series(res, name, [first(get_solution(res).t)], true)
    Q_ref = _reference_series(res, name, :Q_ref, only(Q_ref0), ts)
    ω_ref0 = _frequency_ref_pu(dynamic_device, PSY.get_frequency(res.system))
    ω_ref = _reference_series(res, name, :ω_ref, ω_ref0, ts)
    ω_oc =
        ω_ref .+
        (k1 ./ E_oc .^ 2) .*
        (cos(γ) .* (P_ref .- p_elec_out) .+ sin(γ) .* (Q_ref .- q_elec_out))
    return ts, ω_oc
end

"""
Function to obtain the frequency time series of a grid-following inverter with ReducedOrderPLL out of the DAE Solution. It is dispatched via the OuterControl and FrequencyEstimator type.

"""
function _frequency(
    ::OuterControl{PSY.ActivePowerPI, PSY.ReactivePowerPI},
    freq_estimator::PSY.ReducedOrderPLL,
    name::String,
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}
    kp_pll = PSY.get_kp_pll(freq_estimator)
    ki_pll = PSY.get_ki_pll(freq_estimator)
    ts, vpll_q = post_proc_state_series(res, (name, :vq_pll), dt, unique_timestamps)
    _, ε_pll = post_proc_state_series(res, (name, :ε_pll), dt, unique_timestamps)
    pi_output = [pi_block(x, y, kp_pll, ki_pll)[1] for (x, y) in zip(vpll_q, ε_pll)]
    ω_pll = pi_output .+ 1.0 #See Hug ISGT-EUROPE2018 eqn. 9
    return ts, ω_pll
end

"""
Function to obtain the frequency time series of a grid-following inverter with KauraPLL out of the DAE Solution. It is dispatched via the OuterControl and FrequencyEstimator type.

"""
function _frequency(
    ::OuterControl{PSY.ActivePowerPI, PSY.ReactivePowerPI},
    freq_estimator::PSY.KauraPLL,
    name::String,
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}
    kp_pll = PSY.get_kp_pll(freq_estimator)
    ki_pll = PSY.get_ki_pll(freq_estimator)
    ts, vpll_q = post_proc_state_series(res, (name, :vq_pll), dt, unique_timestamps)
    _, vpll_d = post_proc_state_series(res, (name, :vd_pll), dt, unique_timestamps)
    _, ε_pll = post_proc_state_series(res, (name, :ε_pll), dt, unique_timestamps)
    pi_output =
        [pi_block(x, y, kp_pll, ki_pll)[1] for (x, y) in zip(atan.(vpll_q, vpll_d), ε_pll)]
    ω_pll = pi_output .+ 1.0 #See Hug ISGT-EUROPE2018 eqn. 9
    return ts, ω_pll
end

# Frequency of a grid-following inverter with a `LimitedPLL`
function _frequency(
    ::OuterControl{PSY.ActivePowerPI, PSY.ReactivePowerPI},
    freq_estimator::PSY.LimitedPLL,
    name::String,
    res::SimulationResults,
    dynamic_device::PSY.DynamicInverter,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, x_pll = _states_series(res, name, freq_estimator, dt, unique_timestamps)
    series(state) = last(post_proc_state_series(res, (name, state), dt, unique_timestamps))
    V = complex.(series(:vr_filter), series(:vi_filter))
    ω = map(x_pll, V) do x, v
        is_frozen = abs(v) < PSY.get_V_frz(freq_estimator)
        return 1.0 + first(_pll_deviation(freq_estimator, x..., v, is_frozen))
    end
    return ts, ω
end

"""
Function to obtain the output current time series of a LCL Filter model out of the DAE Solution. It is dispatched via the Filter type.

"""
function _output_current(
    ::PSY.LCLFilter,
    ::C,
    name::String,
    ::Vector{Float64},
    ::Vector{Float64},
    base_power_ratio::Float64,
    res::SimulationResults,
    dynamic_device::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {C <: PSY.Converter, G <: PSY.DynamicInverter}
    ts, ir_filter = post_proc_state_series(res, (name, :ir_filter), dt, unique_timestamps)
    ts, ii_filter = post_proc_state_series(res, (name, :ii_filter), dt, unique_timestamps)

    return ts, base_power_ratio * ir_filter, base_power_ratio * ii_filter
end

"""
Function to obtain the output current time series of a REGCA converter model out of the DAE Solution. It is dispatched via the Converter type.

"""
function _output_current(
    filt::PSY.RLFilter,
    converter::PSY.RenewableEnergyConverterTypeA,
    name::String,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    base_power_ratio::Float64,
    res::SimulationResults,
    ::G,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
) where {G <: PSY.DynamicInverter}

    #Get Converter parameters
    Lv_pnt0, Lv_pnt1 = PSY.get_Lv_pnts(converter)
    K_hv = PSY.get_K_hv(converter)
    Vo_lim = PSY.get_Vo_lim(converter)
    Brkpt = PSY.get_Brkpt(converter)
    Zerox = PSY.get_Zerox(converter)
    Lvpl1 = PSY.get_Lvpl1(converter)
    Lvpl_sw = PSY.get_Lvpl_sw(converter)
    R_source = PSY.get_R_source(converter)
    X_source = PSY.get_X_source(converter)
    #Get Filter parameters
    rf = PSY.get_rf(filt)
    lf = PSY.get_lf(filt)

    #Compute additional terms
    V_t = sqrt.(V_R .^ 2 + V_I .^ 2)
    _, Vr_lag = post_proc_state_series(res, (name, :Vr_lag), dt, unique_timestamps)
    _, Vi_lag = post_proc_state_series(res, (name, :Vi_lag), dt, unique_timestamps)
    G_lv = get_LV_current_gain.(hypot.(Vr_lag, Vi_lag), Lv_pnt0, Lv_pnt1)
    Iq_extra = max.(K_hv * (V_t .- Vo_lim), 0.0)

    #Compute current
    ts, Ip = post_proc_state_series(res, (name, :Ip), dt, unique_timestamps)
    _, Iq = post_proc_state_series(res, (name, :Iq), dt, unique_timestamps)
    _, Vmeas = post_proc_state_series(res, (name, :Vmeas), dt, unique_timestamps)
    Ip_sat = Ip
    if Lvpl_sw == 1
        LVPL = get_LVPL_gain.(Vmeas, Zerox, Brkpt, Lvpl1)
        Ip_sat = min.(Ip, LVPL)
    end
    Id_cnv = G_lv .* Ip_sat
    Iq_cnv = -Iq - Iq_extra
    θ = atan.(Vi_lag, Vr_lag)
    Ir_cnv = Id_cnv .* cos.(θ) - Iq_cnv .* sin.(θ)
    Ii_cnv = Id_cnv .* sin.(θ) + Iq_cnv .* cos.(θ)

    # The current source is in parallel with its impedance, behind the filter.
    Z_source = complex(R_source, X_source)
    I_filt =
        (Z_source * complex.(Ir_cnv, Ii_cnv) - complex.(V_R, V_I)) /
        (Z_source + complex(rf, lf))

    return ts, base_power_ratio * real(I_filt), base_power_ratio * imag(I_filt)
end

function _output_current(
    filter::PSY.RLFilter,
    ::PSY.RenewableEnergyConverterTypeC,
    name::String,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    base_power_ratio::Float64,
    res::SimulationResults,
    ::PSY.DynamicInverter,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    series(state) = post_proc_state_series(res, (name, state), dt, unique_timestamps)
    ts, Ip = series(:Ip)
    I = base_power_ratio .* _network_current.(Ip, last(series(:Iq)), last(series(:δ_pll)))
    return ts, real.(I), imag.(I)
end

function _output_current(
    ::PSY.RLFilter,
    ::PSY.GridFormingConverter,
    name::String,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    base_power_ratio::Float64,
    res::SimulationResults,
    device::PSY.DynamicInverter,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, E, δ = _source_voltage_series(
        PSY.get_inner_control(device),
        res,
        device,
        dt,
        unique_timestamps,
    )
    I = _limited_source_current.(Ref(device), E, δ, V_R, V_I)
    return ts, base_power_ratio .* first.(I), base_power_ratio .* last.(I)
end

# Times, and the states of a part of the device at each time
function _states_series(res::SimulationResults, name, part, dt, unique_timestamps)
    series = map(PSY.get_states(part)) do state
        post_proc_state_series(res, (name, state), dt, unique_timestamps)
    end
    ts = first(first(series))
    return ts, [getindex.(last.(series), k) for k in eachindex(ts)]
end

# Voltage command of the droop at each time, from the states of the reactive power control
function _voltage_command_series(res, name, reactive, states, ts, other...)
    V_ref = _reference_series(res, name, :V_ref, PSY.get_V_ref(reactive), ts)
    Q_ref = _reference_series(res, name, :Q_ref, PSY.get_Q_ref(reactive), ts)
    return map(eachindex(ts)) do k
        first(
            _voltage_droop(
                reactive,
                states[k]...,
                getindex.(other, k)...,
                V_ref[k],
                Q_ref[k],
            ),
        )
    end
end

# Magnitude and angle of the internal voltage behind the filter
function _source_voltage_series(
    inner::PSY.GridFormingVoltageControllerA,
    res::SimulationResults,
    device::PSY.DynamicInverter,
    dt,
    unique_timestamps::Bool,
)
    name, reactive = PSY.get_name(device), PSY.get_reactive_power_control(device)
    ts, θ_oc = post_proc_state_series(res, (name, :θ_oc), dt, unique_timestamps)
    _, x_reactive = _states_series(res, name, reactive, dt, unique_timestamps)
    _, x_inner = _states_series(res, name, inner, dt, unique_timestamps)
    V_cmd = _voltage_command_series(res, name, reactive, x_reactive, ts)
    return ts, first.(_internal_voltage.(Ref(inner), x_inner, V_cmd)), θ_oc
end

function _source_voltage_series(
    inner::PSY.GridFormingVoltageControllerB,
    res::SimulationResults,
    device::PSY.DynamicInverter,
    dt,
    unique_timestamps::Bool,
)
    name, reactive = PSY.get_name(device), PSY.get_reactive_power_control(device)
    ts, θ_oc = post_proc_state_series(res, (name, :θ_oc), dt, unique_timestamps)
    _, θ_pll = post_proc_state_series(res, (name, :θ_pll), dt, unique_timestamps)
    _, x_reactive = _states_series(res, name, reactive, dt, unique_timestamps)
    _, x_inner = _states_series(res, name, inner, dt, unique_timestamps)
    V_cmd =
        _voltage_command_series(res, name, reactive, x_reactive, ts, getindex.(x_inner, 4))
    X = _reactance(device)
    E = first.(_internal_voltage.(Ref(inner), X, x_inner, V_cmd))
    # The derivative of the angle has no effect on the angle.
    δ = first.(_limited_angle.(Ref(inner), X, x_inner, θ_oc .- θ_pll, 0.0))
    return ts, E, θ_pll .+ δ
end
