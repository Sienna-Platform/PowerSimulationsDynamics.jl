function initialize_dynamic_device!(
    dynamic_device::DynamicWrapper{DynG},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    initial_inner_vars::AbstractVector,
) where {DynG <: PSY.DynamicGenerator}
    #Obtain States
    device_states = zeros(PSY.get_n_states(dynamic_device))

    #Initialize Machine and Shaft: δ and ω
    initialize_mach_shaft!(device_states, static, op, dynamic_device, initial_inner_vars)
    _initialize_frequency!(device_states, dynamic_device, static, op)
    #Set the field current for the AVR
    _update_inner_vars!(
        device_states,
        device_states,
        1.0,
        initial_inner_vars,
        dynamic_device,
    )
    #Initialize extra Shaft states
    initialize_shaft!(device_states, static, dynamic_device, initial_inner_vars)
    #Initialize AVR
    initialize_avr!(device_states, static, dynamic_device, initial_inner_vars)
    #Initialize TG
    initialize_tg!(device_states, static, op, dynamic_device, initial_inner_vars)
    #Initialize PSS
    initialize_pss!(device_states, static, dynamic_device, initial_inner_vars)
    _add_start_compensation!(
        PSY.get_excitation_system_dynamics(dynamic_device),
        device_states,
        initial_inner_vars,
        dynamic_device,
    )

    return device_states
end

function initialize_dynamic_device!(
    dynamic_device::DynamicWrapper{DynI},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    initial_inner_vars::AbstractVector,
) where {DynI <: PSY.DynamicInverter}
    #Obtain States
    device_states = zeros(PSY.get_n_states(dynamic_device))

    #Initialize Machine and Shaft: V and I
    initialize_filter!(device_states, static, op, dynamic_device, initial_inner_vars)
    _initialize_frequency!(device_states, dynamic_device, static, op)
    _initialize_voltage_lag!(device_states, dynamic_device, static, op)
    #Initialize freq estimator
    initialize_frequency_estimator!(
        device_states,
        static,
        dynamic_device,
        initial_inner_vars,
    )
    #Initialize OuterLoop
    initialize_outer!(device_states, static, dynamic_device, initial_inner_vars)
    #Initialize DCside
    initialize_DCside!(device_states, static, dynamic_device, initial_inner_vars)
    #Initialize Converter
    initialize_converter!(device_states, static, op, dynamic_device, initial_inner_vars)
    #Initialize InnerLoop
    initialize_inner!(device_states, static, dynamic_device, initial_inner_vars)
    _check_start_current(
        PSY.get_inner_control(dynamic_device),
        dynamic_device,
        device_states,
        initial_inner_vars,
    )
    return device_states
end

# Only this inner control uses the limiter.
_check_start_current(::PSY.InnerControl, dynamic_device, device_states, inner_vars) =
    nothing
function _check_start_current(
    ::PSY.VoltageModeControl,
    dynamic_device,
    device_states,
    inner_vars,
)
    # At the start, the current reference is the current of the converter.
    ix = get_input_port_ix(dynamic_device, PSY.VoltageModeControl)
    I_ri = device_states[ix[3:4]]
    Id, Iq = ri_dq(inner_vars[θ_oc_var] + pi / 2) * I_ri
    limiter = PSY.get_current_limitation(dynamic_device)
    return _check_start_current(limiter, dynamic_device, Id, Iq)
end

_check_start_current(
    ::Union{Nothing, PSY.CurrentLimitation},
    dynamic_device,
    Id::Float64,
    Iq::Float64,
) = nothing
function _check_start_current(
    limiter::PSY.InstantaneousOutputCurrentLimiter,
    dynamic_device,
    Id::Float64,
    Iq::Float64,
)
    Id_max, Iq_max = PSY.get_Id_max(limiter), PSY.get_Iq_max(limiter)
    check_start_limits(dynamic_device, "current reference Id", Id, (-Id_max, Id_max))
    check_start_limits(dynamic_device, "current reference Iq", Iq, (-Iq_max, Iq_max))
    return
end
function _check_start_current(
    limiter::Union{
        PSY.MagnitudeOutputCurrentLimiter,
        PSY.SaturationOutputCurrentLimiter,
        PSY.HybridOutputCurrentLimiter,
    },
    dynamic_device,
    Id::Float64,
    Iq::Float64,
)
    limits = (0.0, PSY.get_I_max(limiter))
    check_start_limits(dynamic_device, "current reference I", hypot(Id, Iq), limits)
    return
end

function initialize_static_device!(::StaticLoadWrapper, ::OperatingPoint)
    return
end

# Impedance of a source in per unit on the system base
function _get_thevenin_impedance(device::StaticWrapper{PSY.Source})
    source = get_device(device)
    base_conversion = get_system_base_power(device) / PSY.get_base_power(source)
    return complex(PSY.get_R_th(source, u"CU"), PSY.get_X_th(source, u"CU")) *
           base_conversion
end

"""
Magnitude and angle of the internal voltage of a source at an operating point.
"""
function _get_internal_voltage(device::StaticWrapper{PSY.Source}, op::OperatingPoint)
    source = get_device(device)
    base_conversion = get_system_base_power(device) / PSY.get_base_power(source)
    P0, Q0 = get_power(op, source) ./ base_conversion # in pu (system base)
    Vm, θ = get_voltage(op, PSY.get_bus(source))
    V = Vm * cis(θ)
    I = conj(complex(P0, Q0) / V)
    # The current flows out of the source.
    V_source = V + _get_thevenin_impedance(device) * I
    return abs(V_source), angle(V_source)
end

function initialize_static_device!(
    device::StaticWrapper{PSY.Source, T},
    op::OperatingPoint,
) where {T <: BusCategory}
    source = get_device(device)
    V_internal, θ_internal = _get_internal_voltage(device, op)
    PSY.set_internal_voltage!(source, V_internal * u"CU")
    PSY.set_internal_angle!(source, θ_internal)
    set_V_ref(device, V_internal)
    set_θ_ref(device, θ_internal)
    return
end

function initialize_dynamic_device!(
    dynamic_device::DynamicWrapper{PSY.PeriodicVariableSource},
    source::PSY.Source,
    op::OperatingPoint,
    ::AbstractVector,
)
    device_states = zeros(PSY.get_n_states(dynamic_device))

    #PowerFlow Data
    Sbase = get_system_base_power(dynamic_device)
    P0, Q0 = get_power(op, source) .* (PSY.get_base_power(source) / Sbase) # in pu (system base)
    Vm, θ = get_voltage(op, PSY.get_bus(source))
    V = Vm * cis(θ)
    I = conj(complex(P0, Q0) / V)
    base_conversion = Sbase / PSY.get_base_power(dynamic_device)
    R_th = PSY.get_R_th(get_device(dynamic_device)) * base_conversion
    X_th = PSY.get_X_th(get_device(dynamic_device)) * base_conversion
    # The current flows out of the source.
    V_source = V + complex(R_th, X_th) * I
    device_states[1] = abs(V_source)
    device_states[2] = angle(V_source)
    return device_states
end

# Value at time `t` of a series of a `PeriodicVariableSource`, which is at rest before t = 0
_get_series(frequencies, coefficients, t) = sum(
    a * sin(ω * max(t, 0.0)) + b * cos(ω * max(t, 0.0)) for
    (ω, (a, b)) in zip(frequencies, coefficients);
    init = 0.0,
)

"""
Set the parts of a device that depend on the start time, from its initial states.
"""
_set_start_time!(::DynamicWrapper, ::AbstractVector, ::Float64) = nothing
function _set_start_time!(
    wrapper::DynamicWrapper{PSY.PeriodicVariableSource},
    states::AbstractVector,
    t_start::Float64,
)
    source = get_device(wrapper)
    V_series = _get_series(
        PSY.get_internal_voltage_frequencies(source),
        PSY.get_internal_voltage_coefficients(source),
        t_start,
    )
    θ_series = _get_series(
        PSY.get_internal_angle_frequencies(source),
        PSY.get_internal_angle_coefficients(source),
        t_start,
    )
    PSY.set_internal_voltage_bias!(source, states[1] - V_series)
    PSY.set_internal_angle_bias!(source, states[2] - θ_series)
    return
end

function initialize_dynamic_device!(branch::BranchWrapper, op::OperatingPoint)
    #PowerFlow Data
    arc = PSY.get_arc(branch)
    Vm_from, θ_from = get_voltage(op, PSY.get_from(arc))
    Vm_to, θ_to = get_voltage(op, PSY.get_to(arc))
    V_from = Vm_from * cis(θ_from)
    V_to = Vm_to * cis(θ_to)
    #Current of the series element and of the magnetizing shunts, in the order of the states
    I = (get_inverse_tap(branch) * V_from - V_to) / complex(get_r(branch), get_x(branch))
    device_states = [real(I), imag(I)]
    for (b, V) in zip(get_b_magnetizing(branch), (V_from, V_to))
        b < 0.0 && push!(device_states, real(im * b * V), imag(im * b * V))
    end
    return device_states
end

# Start of the state of an integrator with the gain `K` that must give the output `y`
function _integrator_start(device, name, y, K)
    K != 0.0 && return y / K
    abs(y) < STRICT_NLSOLVE_F_TOLERANCE && return 0.0
    error(
        "The integrator gain $name of $(PSY.get_name(device)) is zero, and it must give $y.",
    )
end

# Speed, shunt susceptance, stator and rotor fluxes (d + jq) and load torque of an induction motor
# that takes the current `I` at the voltage `V`. The active power gives a quadratic equation for
# the slip, and the smaller slip is the stable one. The shunt takes the rest of the reactive power.
function _get_motor_start(motor, V, I)
    R_s = PSY.get_R_s(motor)
    R_r = PSY.get_R_r(motor)
    X_m = PSY.get_X_m(motor)
    X_ss = PSY.get_X_ls(motor) + X_m
    X_rr = PSY.get_X_lr(motor) + X_m
    G = real(V * conj(I)) / abs2(V)
    a = G * ((X_ss * X_rr - X_m^2)^2 + (R_s * X_rr)^2) - R_s * X_rr^2
    b = R_r * X_m^2 * (1.0 - 2.0 * G * R_s)
    c = R_r^2 * (G * (R_s^2 + X_ss^2) - R_s)
    discriminant = b^2 - 4.0 * a * c
    if b <= 0.0 || discriminant < 0.0
        error(
            "The motor $(PSY.get_name(motor)) can not take $(real(V * conj(I))) per unit of active power at a voltage of $(abs(V)) per unit.",
        )
    end
    slip = 2.0 * c / (b + sqrt(discriminant))
    ωr = 1.0 - slip
    I_s = V / (R_s + X_ss * 1im + slip * X_m^2 / (R_r + slip * X_rr * 1im))
    I_r = -slip * X_m * 1im * I_s / (R_r + slip * X_rr * 1im)
    ψ_s = X_ss * I_s + X_m * I_r
    ψ_r = X_rr * I_r + X_m * I_s
    B_shunt = imag((I - I_s) * conj(V)) / abs2(V)
    load = PSY.get_A(motor) * ωr^2 + PSY.get_B(motor) * ωr + PSY.get_C(motor)
    return ωr, B_shunt, ψ_s, ψ_r, imag(conj(ψ_s) * I_s) / load
end

function initialize_dynamic_device!(
    dynamic_wrapper::DynamicWrapper{PSY.SingleCageInductionMachine},
    device::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    #Obtain States
    device_states = zeros(PSY.get_n_states(dynamic_wrapper))

    # Get parameters
    dynamic_device = get_device(dynamic_wrapper)

    #PowerFlow Data
    P0, Q0 = get_model_power(op, device) # in pu (motor base)
    Vm, θ = get_voltage(op, PSY.get_bus(device))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V) # total current (includes B_shunt + motor)

    ωr, B_sh, ψ_s, ψ_r, τ_m0 = _get_motor_start(dynamic_device, V, I)
    device_states[1] = imag(ψ_s) # ψ_qs
    device_states[2] = real(ψ_s) # ψ_ds
    device_states[3] = imag(ψ_r) # ψ_qr
    device_states[4] = real(ψ_r) # ψ_dr
    device_states[5] = ωr # ωr
    # update τ_ref and B_sh
    PSY.set_B_shunt!(dynamic_device, B_sh) # B_sh
    #set_B_shunt(dynamic_device, B_sh) # B_sh
    PSY.set_torque_ref!(dynamic_device, τ_m0) # τ_m0
    set_P_ref(dynamic_wrapper, τ_m0) # τ_m0
    return device_states
end

function initialize_dynamic_device!(
    dynamic_wrapper::DynamicWrapper{PSY.SimplifiedSingleCageInductionMachine},
    device::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    #Obtain States
    device_states = zeros(PSY.get_n_states(dynamic_wrapper))

    # Get parameters
    dynamic_device = get_device(dynamic_wrapper)

    #PowerFlow Data
    P0, Q0 = get_model_power(op, device) # in pu (motor base)
    Vm, θ = get_voltage(op, PSY.get_bus(device))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V) # total current (includes B_shunt + motor)

    ωr, B_sh, ψ_s, ψ_r, τ_m0 = _get_motor_start(dynamic_device, V, I)
    device_states[1] = imag(ψ_r) # ψ_qr
    device_states[2] = real(ψ_r) # ψ_dr
    device_states[3] = ωr # ωr
    # update τ_ref and B_sh
    PSY.set_B_shunt!(dynamic_device, B_sh) # B_sh
    #set_B_shunt(dynamic_device, B_sh) # B_sh
    PSY.set_torque_ref!(dynamic_device, τ_m0) # τ_m0
    set_P_ref(dynamic_wrapper, τ_m0) # τ_m0
    return device_states
end

function initialize_dynamic_device!(
    dynamic_wrapper::DynamicWrapper{PSY.CSVGN1},
    device::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    Sbase = get_system_base_power(dynamic_wrapper)

    # Obtain States
    device_states = zeros(PSY.get_n_states(dynamic_wrapper))

    # Get parameters
    dynamic_device = get_device(dynamic_wrapper)
    K = PSY.get_K(dynamic_device)
    T1 = PSY.get_T1(dynamic_device)
    T2 = PSY.get_T2(dynamic_device)
    T3 = PSY.get_T3(dynamic_device)
    T4 = PSY.get_T4(dynamic_device)
    T5 = PSY.get_T5(dynamic_device)
    Rmin = PSY.get_Rmin(dynamic_device)
    Vmax = PSY.get_Vmax(dynamic_device)
    Vmin = PSY.get_Vmin(dynamic_device)
    Mbase = PSY.get_base_power(dynamic_device)
    Rbase = Mbase

    # PowerFlow Data
    V_abs, _ = get_voltage(op, PSY.get_bus(device))
    V_ref0 = _start_V_ref(dynamic_device, device, op, Sbase)

    # update V_ref
    set_V_ref(dynamic_wrapper, V_ref0)

    thy = K * (V_abs - V_ref0)
    vr2 = thy

    check_start_limits(dynamic_wrapper, "thy", thy, (Rmin / Rbase, 1.0))
    check_start_limits(dynamic_wrapper, "vr2", vr2, (Vmin, Vmax))

    device_states[1] = K * (V_abs - V_ref0) # thy
    device_states[2] = 0.0 # vr1
    device_states[3] = K * (V_abs - V_ref0) # vr2

    return device_states
end

function initialize_dynamic_device!(
    dynamic_wrapper::DynamicWrapper{PSY.DynamicExponentialLoad},
    device::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    references = _get_load_references(device, op)
    set_P_ref(dynamic_wrapper, references.P_ref)
    set_Q_ref(dynamic_wrapper, references.Q_ref)
    set_V_ref(dynamic_wrapper, references.V_ref)
    return ones(PSY.get_n_states(dynamic_wrapper))
end

# Power on the base of the model, and voltage, at the operating point
function _get_load_references(device::PSY.StaticInjection, op::OperatingPoint)
    P_ref, Q_ref = get_model_power(op, device)
    V_ref, _ = get_voltage(op, PSY.get_bus(device))
    return (; P_ref, Q_ref, V_ref)
end

function initialize_dynamic_device!(
    dynamic_wrapper::DynamicWrapper{PSY.ActiveConstantPowerLoad},
    device::PSY.StaticInjection,
    op::OperatingPoint,
    ::AbstractVector,
)
    #Obtain States
    device_states = zeros(PSY.get_n_states(dynamic_wrapper))

    # Get parameters
    dynamic_device = get_device(dynamic_wrapper)
    r_load = PSY.get_r_load(dynamic_device)
    rf = PSY.get_rf(dynamic_device)
    lf = PSY.get_lf(dynamic_device)
    cf = PSY.get_cf(dynamic_device)
    rg = PSY.get_rg(dynamic_device)
    lg = PSY.get_lg(dynamic_device)
    kiv = PSY.get_kiv(dynamic_device)
    kic = PSY.get_kic(dynamic_device)

    #PowerFlow Data
    P0, Q0 = get_model_power(op, device) # in pu (motor base)
    Vm, θ = get_voltage(op, PSY.get_bus(device))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V) # total current
    I_R = real(I)
    I_I = imag(I)

    V_filter0 = V - I * (rg + lg * 1im)
    Vr_filter0 = real(V_filter0)
    Vi_filter0 = imag(V_filter0)

    Ir_cap = -cf * Vi_filter0
    Ii_cap = +cf * Vr_filter0
    I_cnv0 = I - (Ir_cap + 1im * Ii_cap)
    Ir_cnv0 = real(I_cnv0)
    Ii_cnv0 = imag(I_cnv0)
    V_cnv0 = V_filter0 - I_cnv0 * (rf + lf * 1im)
    Vr_cnv0 = real(V_cnv0)
    Vi_cnv0 = imag(V_cnv0)
    P_cnv0 = Vr_cnv0 * Ir_cnv0 + Vi_cnv0 * Ii_cnv0
    V_ref0 = sqrt(P_cnv0 * r_load)

    θ_pll = angle(V_filter0)
    I_dq_cnv = ri_dq(θ_pll + pi / 2) * [Ir_cnv0; Ii_cnv0]
    V_dq_cnv0 = ri_dq(θ_pll + pi / 2) * [Vr_cnv0; Vi_cnv0]
    γd = V_dq_cnv0[d] - lf * I_dq_cnv[q]
    γq = V_dq_cnv0[q] + lf * I_dq_cnv[d]
    device_states[1] = θ_pll # θ_pll
    device_states[2] = 0.0 # ϵ
    device_states[3] = _integrator_start(dynamic_device, "kiv", I_dq_cnv[d], kiv) # η
    device_states[4] = V_ref0
    device_states[5] = _integrator_start(dynamic_device, "kic", γd, kic) # γd
    device_states[6] = _integrator_start(dynamic_device, "kic", γq, kic) # γq
    device_states[7] = Ir_cnv0
    device_states[8] = Ii_cnv0
    device_states[9] = Vr_filter0
    device_states[10] = Vi_filter0
    device_states[11] = I_R
    device_states[12] = I_I

    # update V_ref
    PSY.set_V_ref!(dynamic_device, V_ref0)
    set_V_ref(dynamic_wrapper, V_ref0)
    set_Q_ref(dynamic_wrapper, I_dq_cnv[q])
    return device_states
end

function _start_power_factor_angle(
    device::PSY.AggregateDistributedGenerationA,
    P0::Float64,
    Q0::Float64,
)
    abs(P0) > BOUNDS_TOLERANCE && return atan(Q0 / P0)
    if PSY.get_Pf_Flag(device) == 1 && abs(Q0) > BOUNDS_TOLERANCE
        error(
            "Device $(PSY.get_name(device)) starts with an active power of $P0 pu and a reactive power of $Q0 pu, so `Pf_Flag = 1` has no power factor to hold. Use `Pf_Flag = 0`.",
        )
    end
    return 0.0
end

function initialize_dynamic_device!(
    dynamic_wrapper::DynamicWrapper{PSY.AggregateDistributedGenerationA},
    static::PSY.StaticInjection,
    op::OperatingPoint,
    initial_inner_vars::AbstractVector,
)
    device_states = zeros(PSY.get_n_states(dynamic_wrapper))
    dynamic_device = get_device(dynamic_wrapper)

    #Get PowerFlow Data
    P0, Q0 = get_model_power(op, static)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    S0 = P0 + Q0 * 1im

    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V)

    Ip = real(I * exp(-im * θ))
    Iq_neg = imag(I * exp(-im * θ))
    Iq = -Iq_neg

    Vmeas = Vm
    Fmeas = 1.0
    Freq_ref = 1.0
    Mult = 1.0
    Ip_cmd = Ip / Mult
    Iq_cmd = Iq / Mult
    Ip_min, Ip_max, Iq_min, Iq_max = current_limit_logic(dynamic_device, Ip_cmd, Iq_cmd)
    check_start_limits(dynamic_wrapper, "active current Ip", Ip_cmd, (Ip_min, Ip_max))
    check_start_limits(dynamic_wrapper, "reactive current Iq", Iq_cmd, (Iq_min, Iq_max))

    Pord = Ip_cmd * max(Vmeas, 0.01)
    dPord = Pord
    Pmeas = Pord
    Q_V = Iq_cmd
    pfaref = _start_power_factor_angle(dynamic_device, P0, Q0)
    Qref = Iq_cmd * max(Vmeas, 0.01)
    Freq_Flag = PSY.get_Freq_Flag(dynamic_device)
    if Freq_Flag == 0
        Pref = dPord
        device_states[1] = Vmeas
        device_states[2] = Pmeas
        device_states[3] = Q_V
        device_states[4] = Iq
        device_states[5] = Mult
        device_states[6] = Fmeas
        device_states[7] = Ip
    elseif Freq_Flag == 1
        Pref = Pmeas
        PowerPI = dPord
        check_start_limits(dynamic_wrapper, "Pord", Pord, PSY.get_P_lim(dynamic_device))
        device_states[1] = Vmeas
        device_states[2] = Pmeas
        device_states[3] = Q_V
        device_states[4] = Iq
        device_states[5] = Mult
        device_states[7] = PowerPI
        device_states[8] = dPord
        device_states[9] = Pord
        device_states[10] = Ip
    else
        @error "Unsupported value of Freq_Flag"
    end
    _initialize_frequency!(device_states, dynamic_wrapper, static, op)
    _initialize_voltage_lag!(device_states, dynamic_wrapper, static, op)

    Vref =
        _start_V_ref(dynamic_device, static, op, get_system_base_power(dynamic_wrapper))
    set_P_ref(dynamic_wrapper, Pref)
    PSY.set_P_ref!(dynamic_device, Pref)
    set_Q_ref(dynamic_wrapper, Qref)
    set_V_ref(dynamic_wrapper, Vref)
    set_ω_ref(dynamic_wrapper, Freq_ref)
    PSY.set_Pfa_ref!(dynamic_device, pfaref)

    return device_states
end
