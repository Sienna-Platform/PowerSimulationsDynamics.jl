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

function initialize_static_device!(
    device::StaticWrapper{PSY.Source, T},
    op::OperatingPoint,
) where {T <: BusCategory}
    #PowerFlow Data
    source = get_device(device)
    base_conversion = get_system_base_power(device) / PSY.get_base_power(source)
    P0, Q0 = get_power(op, source) ./ base_conversion # in pu (system base)
    Vm, θ = get_voltage(op, PSY.get_bus(source))
    V = Vm * cis(θ)
    I = conj(complex(P0, Q0) / V)
    R_th = PSY.get_R_th(source, u"CU") * base_conversion
    X_th = PSY.get_X_th(source, u"CU") * base_conversion
    # The current flows out of the source.
    V_source = V + complex(R_th, X_th) * I
    V_internal = abs(V_source)
    θ_internal = angle(V_source)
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
    device_states = zeros(PSY.get_n_states(branch))
    #PowerFlow Data
    arc = PSY.get_arc(branch)
    Vm_from, θ_from = get_voltage(op, PSY.get_from(arc))
    Vm_to, θ_to = get_voltage(op, PSY.get_to(arc))
    V_R_from = Vm_from * cos(θ_from)
    V_I_from = Vm_from * sin(θ_from)
    V_R_to = Vm_to * cos(θ_to)
    V_I_to = Vm_to * sin(θ_to)
    R = PSY.get_r(branch)
    X = PSY.get_x(branch)
    Zmag_sq = R^2 + X^2
    #Compute Current
    I_R = R * (V_R_from - V_R_to) / Zmag_sq + X * (V_I_from - V_I_to) / Zmag_sq
    I_I = R * (V_I_from - V_I_to) / Zmag_sq - X * (V_R_from - V_R_to) / Zmag_sq
    #Update Current
    device_states[1] = I_R
    device_states[2] = I_I
    return device_states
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
    R_s = PSY.get_R_s(dynamic_device)
    X_ls = PSY.get_X_ls(dynamic_device)
    R_r = PSY.get_R_r(dynamic_device)
    X_lr = PSY.get_X_lr(dynamic_device)
    A = PSY.get_A(dynamic_device)
    B = PSY.get_B(dynamic_device)
    C = PSY.get_C(dynamic_device)
    X_ad = PSY.get_X_ad(dynamic_device)
    X_aq = PSY.get_X_aq(dynamic_device)

    #PowerFlow Data
    P0, Q0 = get_model_power(op, device) # in pu (motor base)
    Vm, θ = get_voltage(op, PSY.get_bus(device))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V) # total current (includes B_shunt + motor)
    I_R = real(I)
    I_I = imag(I)

    # voltages in qd reference frame
    v_ds = V_R
    v_qs = V_I

    # Initial guess for NLSolve (assume B_shunt = 0)
    i_qs0 = I_I
    i_ds0 = I_R
    B_sh0 = 0.0
    ψ_qs0 = -v_ds + R_s * i_ds0
    ψ_ds0 = v_qs - R_s * i_qs0
    ψ_mq0 = ψ_qs0 - i_qs0 * X_ls
    ψ_md0 = ψ_ds0 - i_ds0 * X_ls
    ψ_qr0 = (ψ_mq0 / X_ad - ψ_qs0 / X_ls) * X_lr
    ψ_dr0 = (ψ_md0 / X_ad - ψ_ds0 / X_ls) * X_lr
    ωr0 = 0.98 # good guess for ind. motor
    τ_m00 = P0 / ωr0
    x0 = [i_qs0, i_ds0, B_sh0, ψ_qs0, ψ_ds0, ψ_qr0, ψ_dr0, ωr0, τ_m00]

    #
    function f!(out, x)
        i_qs = x[1]
        i_ds = x[2]
        B_sh = x[3]
        ψ_qs = x[4]
        ψ_ds = x[5]
        ψ_qr = x[6]
        ψ_dr = x[7]
        ωr = x[8]
        τ_m0 = x[9]
        ψ_mq = ψ_qs - i_qs * X_ls
        ψ_md = ψ_ds - i_ds * X_ls
        out[1] = -I_R + i_ds - V_I * B_sh # network interface
        out[2] = -I_I + i_qs + V_R * B_sh # network interface
        out[3] = v_qs - ψ_ds - R_s * i_qs #
        out[4] = v_ds + ψ_qs - R_s * i_ds #
        out[5] = -ψ_mq + X_aq * (ψ_qs / X_ls + ψ_qr / X_lr) # dψ_qs/dt = 0
        out[6] = -ψ_md + X_ad * (ψ_ds / X_ls + ψ_dr / X_lr) # dψ_ds/dt = 0
        out[7] = -(1.0 - ωr) * ψ_dr + R_r / X_lr * (ψ_mq - ψ_qr) # dψ_qr/dt = 0
        out[8] = (1.0 - ωr) * ψ_qr + R_r / X_lr * (ψ_md - ψ_dr) # dψ_dr/dt = 0
        out[9] = ψ_ds * i_qs - ψ_qs * i_ds - τ_m0 * (A * ωr^2 + B * ωr + C) # dωr/dt = 0
    end
    sol = NLsolve.nlsolve(f!, x0; ftol = STRICT_NLSOLVE_F_TOLERANCE)
    if !NLsolve.converged(sol)
        @warn("Initialization in Ind. Motor $(PSY.get_name(device)) failed")
    else
        sol_x0 = sol.zero
        device_states[1] = sol_x0[4] # ψ_qs
        device_states[2] = sol_x0[5] # ψ_ds
        device_states[3] = sol_x0[6] # ψ_qr
        device_states[4] = sol_x0[7] # ψ_dr
        device_states[5] = sol_x0[8] # ωr
        # update τ_ref and B_sh
        PSY.set_B_shunt!(dynamic_device, sol_x0[3]) # B_sh
        #set_B_shunt(dynamic_device, sol_x0[3]) # B_sh
        PSY.set_torque_ref!(dynamic_device, sol_x0[9]) # τ_m0
        set_P_ref(dynamic_wrapper, sol_x0[9]) # τ_m0
    end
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
    R_s = PSY.get_R_s(dynamic_device)
    X_m = PSY.get_X_m(dynamic_device)
    R_r = PSY.get_R_r(dynamic_device)
    A = PSY.get_A(dynamic_device)
    B = PSY.get_B(dynamic_device)
    C = PSY.get_C(dynamic_device)
    X_ss = PSY.get_X_ss(dynamic_device)
    X_rr = PSY.get_X_rr(dynamic_device)
    X_p = PSY.get_X_p(dynamic_device)

    #PowerFlow Data
    P0, Q0 = get_model_power(op, device) # in pu (motor base)
    Vm, θ = get_voltage(op, PSY.get_bus(device))
    S0 = P0 + Q0 * 1im
    V_R = Vm * cos(θ)
    V_I = Vm * sin(θ)
    V = V_R + V_I * 1im
    I = conj(S0 / V) # total current (includes B_shunt + motor)
    I_R = real(I)
    I_I = imag(I)

    # voltages in qd reference frame
    v_ds = V_R
    v_qs = V_I

    # Initial guess for NLSolve (assume B_shunt = 0)
    i_qs0 = I_I
    i_ds0 = I_R
    B_sh0 = 0.0
    ψ_qs0 = -v_ds + R_s * i_ds0
    ψ_ds0 = v_qs - R_s * i_qs0
    ψ_qr0 = X_rr / X_m * (ψ_qs0 - i_qs0 * X_p)
    ψ_dr0 = X_rr / X_m * (ψ_ds0 - i_ds0 * X_p)
    i_qr0 = (ψ_qr0 - X_m * i_qs0) / X_rr
    i_dr0 = (ψ_dr0 - X_m * i_ds0) / X_rr
    ωr0 = 0.98 # good guess for ind. motor
    τ_m00 = P0 / ωr0
    x0 = [i_qs0, i_ds0, i_qr0, i_dr0, B_sh0, ψ_qs0, ψ_ds0, ψ_qr0, ψ_dr0, ωr0, τ_m00]

    #
    function f!(out, x)
        i_qs = x[1]
        i_ds = x[2]
        i_qr = x[3]
        i_dr = x[4]
        B_sh = x[5]
        ψ_qs = x[6]
        ψ_ds = x[7]
        ψ_qr = x[8]
        ψ_dr = x[9]
        ωr = x[10]
        τ_m0 = x[11]

        out[1] = -I_R + i_ds - V_I * B_sh # network interface
        out[2] = -I_I + i_qs + V_R * B_sh # network interface
        out[3] = v_qs - ψ_ds - R_s * i_qs # dψ_qs/dt = 0
        out[4] = v_ds + ψ_qs - R_s * i_ds # dψ_ds/dt = 0
        out[5] = -ψ_qs + X_ss * i_qs + X_m * i_qr
        out[6] = -ψ_ds + X_ss * i_ds + X_m * i_dr
        out[7] = -ψ_qr + X_rr * i_qr + X_m * i_qs
        out[8] = -ψ_dr + X_rr * i_dr + X_m * i_ds
        out[9] = -(1.0 - ωr) * ψ_dr - R_r * i_qr # dψ_qr/dt = 0
        out[10] = (1.0 - ωr) * ψ_qr - R_r * i_dr # dψ_dr/dt = 0
        out[11] = ψ_qr * i_dr - ψ_dr * i_qr - τ_m0 * (A * ωr^2 + B * ωr + C) # dωr/dt = 0
    end
    sol = NLsolve.nlsolve(f!, x0; ftol = STRICT_NLSOLVE_F_TOLERANCE)
    if !NLsolve.converged(sol)
        @warn("Initialization in Ind. Motor $(PSY.get_name(device)) failed")
    else
        sol_x0 = sol.zero
        device_states[1] = sol_x0[8] # ψ_qr
        device_states[2] = sol_x0[9] # ψ_dr
        device_states[3] = sol_x0[10] # ωr
        # update τ_ref and B_sh
        PSY.set_B_shunt!(dynamic_device, sol_x0[5]) # B_sh
        #set_B_shunt(dynamic_device, sol_x0[5]) # B_sh
        PSY.set_torque_ref!(dynamic_device, sol_x0[11]) # τ_m0
        set_P_ref(dynamic_wrapper, sol_x0[11]) # τ_m0
    end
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
    θ_pll0 = angle(V_filter0)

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
    x0 = [θ_pll0, 0.0, 0.0, 0.0, 0.0]

    function f!(out, x)
        θ_pll = x[1]
        η = x[2]
        γd = x[3]
        γq = x[4]
        Iq_ref = x[5]

        V_dq_pll = ri_dq(θ_pll + pi / 2) * [Vr_filter0; Vi_filter0]
        I_dq_cnv = ri_dq(θ_pll + pi / 2) * [Ir_cnv0; Ii_cnv0]

        V_dq_cnv0 = ri_dq(θ_pll + pi / 2) * [Vr_cnv0; Vi_cnv0]

        Id_ref = kiv * η

        Vd_cnv = kic * γd + 1.0 * lf * I_dq_cnv[q]
        Vq_cnv = kic * γq - 1.0 * lf * I_dq_cnv[d]

        out[1] = V_dq_pll[q]
        out[2] = Id_ref - I_dq_cnv[d]
        out[3] = Iq_ref - I_dq_cnv[q]
        out[4] = V_dq_cnv0[q] - Vq_cnv
        out[5] = V_dq_cnv0[d] - Vd_cnv
    end
    sol = NLsolve.nlsolve(f!, x0; ftol = STRICT_NLSOLVE_F_TOLERANCE)
    if !NLsolve.converged(sol)
        @warn("Initialization in Active Load $(PSY.get_name(device)) failed")
    else
        sol_x0 = sol.zero
        device_states[1] = sol_x0[1] # θ_pll
        device_states[2] = 0.0 # ϵ
        device_states[3] = sol_x0[2] # η
        device_states[4] = V_ref0
        device_states[5] = sol_x0[3] # γd
        device_states[6] = sol_x0[4] # γq
        device_states[7] = Ir_cnv0
        device_states[8] = Ii_cnv0
        device_states[9] = Vr_filter0
        device_states[10] = Vi_filter0
        device_states[11] = I_R
        device_states[12] = I_I

        # update V_ref
        PSY.set_V_ref!(dynamic_device, V_ref0)
        set_V_ref(dynamic_wrapper, V_ref0)
        set_Q_ref(dynamic_wrapper, sol_x0[5])
    end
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
        device_states[6] = Fmeas
        device_states[7] = PowerPI
        device_states[8] = dPord
        device_states[9] = Pord
        device_states[10] = Ip
    else
        @error "Unsupported value of Freq_Flag"
    end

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
