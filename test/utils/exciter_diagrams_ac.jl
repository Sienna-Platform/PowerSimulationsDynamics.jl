# Exciters with a field current written from their block diagrams, without the blocks of the
# package. The lag and lead-lag outputs come from governor_diagrams.jl

ac_esac6a(; kwargs...) = PSY.ESAC6A(;
    Tr = 0.02,
    Ka = 100.0,
    Ta = 0.1,
    Tk = 0.05,
    Tb = 1.0,
    Tc = 0.3,
    Va_lim = (min = -8.0, max = 8.0),
    Vr_lim = (min = -6.0, max = 6.0),
    Te = 0.6,
    VFE_lim = 20.0,
    Kh = 1.0,
    VH_max = 5.0,
    Th = 0.1,
    Tj = 0.02,
    Kc = 0.1,
    Kd = 0.2,
    Ke = 1.0,
    E_sat = (1.5, 3.0),
    Se = (0.05, 0.3),
    kwargs...,
)

ac_esac8b(; kwargs...) = PSY.ESAC8B(;
    Tr = 0.02,
    Kp = 20.0,
    Ki = 5.0,
    Kd = 5.0,
    Td = 0.1,
    Ka = 1.0,
    Ta = 0.02,
    Vr_lim = (min = -1.0, max = 8.0),
    Te = 0.5,
    Ke = 1.0,
    E_sat = (1.5, 3.0),
    Se = (0.05, 0.3),
    kwargs...,
)

ac_esst4b(; kwargs...) = PSY.ESST4B(;
    Tr = 0.02,
    K_pr = 5.0,
    K_ir = 5.0,
    Vr_lim = (min = -3.0, max = 3.0),
    Ta = 0.02,
    K_pm = 1.0,
    K_im = 2.0,
    Vm_lim = (min = -1.0, max = 1.0),
    Kg = 0.5,
    Kp = 5.0,
    Ki = 0.0,
    VB_max = 8.0,
    Kc = 0.1,
    Xl = 0.0,
    thetap = 0.0,
    kwargs...,
)

ac_exac1a(; kwargs...) = PSY.EXAC1A(;
    Tr = 0.02,
    Tb = 1.0,
    Tc = 0.3,
    Ka = 100.0,
    Ta = 0.05,
    Va_lim = (min = -8.0, max = 8.0),
    Te = 0.6,
    Kf = 0.03,
    Tf = 1.0,
    Kc = 0.1,
    Kd = 0.2,
    Ke = 1.0,
    E_sat = (1.5, 3.0),
    Se = (0.05, 0.3),
    Vr_lim = (min = -8.0, max = 8.0),
    kwargs...,
)

ac_exac2(; kwargs...) = PSY.EXAC2(;
    Tr = 0.02,
    Tb = 1.0,
    Tc = 0.3,
    Ka = 100.0,
    Ta = 0.05,
    Va_lim = (min = -12.0, max = 12.0),
    Kb = 10.0,
    Vr_lim = (min = -20.0, max = 20.0),
    Te = 0.6,
    Kl = 5.0,
    Kh = 0.5,
    Kf = 0.03,
    Tf = 1.0,
    Kc = 0.1,
    Kd = 0.2,
    Ke = 1.0,
    V_lr = 12.0,
    E_sat = (1.5, 3.0),
    Se = (0.05, 0.3),
    kwargs...,
)

ac_expic1(; kwargs...) = PSY.EXPIC1(;
    Tr = 0.02,
    Ka = 5.0,
    Ta = 1.0,
    Va_lim = (min = -2.0, max = 2.0),
    Ta_2 = 0.05,
    Ta_3 = 0.02,
    Ta_4 = 0.0,
    Vr_lim = (min = -1.5, max = 1.5),
    Kf = 0.05,
    Tf_1 = 1.0,
    Tf_2 = 0.1,
    Efd_lim = (min = -6.0, max = 6.0),
    Ke = 1.0,
    Te = 0.5,
    E_sat = (1.5, 3.0),
    Se = (0.05, 0.3),
    Kp = 4.0,
    Ki = 0.0,
    Kc = 0.1,
    kwargs...,
)

# The struct is in test/aux_models/ESST3A.jl
ac_esst3a(; kwargs...) = ESST3A(;
    Tr = 0.02,
    Vi_lim = (min = -0.2, max = 0.2),
    Km = 8.0,
    Tc = 0.3,
    Tb = 1.0,
    Ka = 20.0,
    Ta = 0.02,
    Vr_lim = (min = -1.5, max = 3.0),
    Kg = 1.0,
    Kp = 4.5,
    Ki = 0.4,
    VB_max = 6.0,
    Kc = 0.1,
    Xl = 0.01,
    VG_max = 2.2,
    thetap = 10.0,
    Tm = 0.4,
    Vm_lim = (min = 0.0, max = 1.0),
    kwargs...,
)

ac_st8c(; kwargs...) = PSY.ST8C(;
    OEL_Flag = 0,
    UEL_Flag = 0,
    SCL_Flag = 0,
    SW1_Flag = 2,
    Tr = 0.02,
    K_pr = 5.0,
    K_ir = 5.0,
    Vpi_lim = (min = -6.0, max = 6.0),
    K_pa = 2.0,
    K_ia = 1.0,
    Va_lim = (min = -3.0, max = 3.0),
    K_a = 1.0,
    T_a = 0.02,
    Vr_lim = (min = -3.0, max = 3.0),
    K_f = 0.5,
    T_f = 0.05,
    K_c1 = 0.1,
    K_p = 4.0,
    K_i1 = 0.0,
    X_l = 0.0,
    theta_p = 0.0,
    VB1_max = 8.0,
    K_c2 = 0.1,
    K_i2 = 0.8,
    VB2_max = 8.0,
    kwargs...,
)

ac_ex4vsa(; kwargs...) = PSY.EX4VSA(;
    Iflim = 1.8,
    d = -0.1,
    f = 0.5,
    Spar = 1.0,
    K1 = 0.0,
    K2 = -1.0,
    Oel_lim = (min = -2.0, max = 0.5),
    G = 50.0,
    Ta = 0.5,
    Tb = 5.0,
    Te = 0.1,
    E_lim = (min = 0.0, max = 5.0),
    kwargs...,
)

is_pushed(u, y, limits) =
    (y >= limits.max && u > limits.max) || (y <= limits.min && u < limits.min)
limit_to(y, limits) = clamp(y, limits.min, limits.max)
# An integrator stops when its output is at a limit and its input pushes it out
is_held(input, y, limits) =
    (y >= limits.max && input > 0.0) || (y <= limits.min && input < 0.0)

# Voltage behind the rectifier, with the four ranges of its load
function rectifier_output(VE, load)
    VE <= 0.0 && return zero(VE + load)
    load <= 0.0 && return VE + zero(load)
    load <= 0.433 * VE && return VE - 0.577 * load
    load < 0.75 * VE && return sqrt(0.75 * VE^2 - load^2)
    return max(1.732 * (VE - load), 0.0)
end

# Each AC diagram gives its signals and rates for `u = (V_ref, Vt, Ifd)`. States of ESAC6A:
# measured voltage, lagged inputs of the two regulator blocks and of the limiter, exciter voltage
function esac6a_signals(x, avr, u)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr)
    y1 = avr.Ka * lead_lag_output(error, x[2], avr.Tk, avr.Ta)
    y2 = lead_lag_output(y1, x[3], avr.Tc, avr.Tb)
    VFE = avr.Kd * u.Ifd + avr.Ke * x[5] + dc_saturation(avr, x[5])
    VH = clamp(avr.Kh * (VFE - avr.VFE_lim), 0.0, avr.VH_max)
    VA = limit_to(y2, avr.Va_lim)
    VR = clamp(
        VA - lead_lag_output(VH, x[4], avr.Tj, avr.Th),
        u.Vt * avr.Vr_lim.min,
        u.Vt * avr.Vr_lim.max,
    )
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        lag_rate(error, x[2], avr.Ta),
        is_pushed(y1, y2, avr.Va_lim) ? zero(y1) : lag_rate(y1, x[3], avr.Tb),
        lag_rate(VH, x[4], avr.Th),
        (VR - VFE) / avr.Te,
    ]
    return (; VA, VR, VH, VE = x[5], Vf = rectifier_output(x[5], avr.Kc * u.Ifd), rates)
end

# Voltage before the rectifier and field current of the exciter, for the field voltage `Vf`
function ac_exciter_start(avr, Vf, Ifd)
    # Each range of the rectifier, solved for its voltage
    load = avr.Kc * Ifd
    VE = Vf + 0.577 * load
    load > 0.433 * VE && (VE = sqrt((Vf^2 + load^2) / 0.75))
    load > 0.75 * VE && (VE = Vf / 1.732 + load)
    load <= 0.0 && (VE = Vf)
    return VE, avr.Kd * Ifd + avr.Ke * VE + dc_saturation(avr, VE)
end

function esac6a_start(avr, Vt, Vf, Ifd)
    VE, VFE = ac_exciter_start(avr, Vf, Ifd)
    VH = clamp(avr.Kh * (VFE - avr.VFE_lim), 0.0, avr.VH_max)
    VA = VFE + VH
    return [Vt, VA / avr.Ka, VA, VH, VE], Vt + VA / avr.Ka
end

# States of the package, in its order
esac6a_states(x, avr, u) = [
    lag_output(u.Vt, x[1], avr.Tr),
    avr.Ka * lag_state(u.V_ref - lag_output(u.Vt, x[1], avr.Tr), x[2], avr.Tk, avr.Ta),
    lag_state(
        avr.Ka *
        lead_lag_output(u.V_ref - lag_output(u.Vt, x[1], avr.Tr), x[2], avr.Tk, avr.Ta),
        x[3],
        avr.Tc,
        avr.Tb,
    ),
    x[5],
    lag_state(esac6a_signals(x, avr, u).VH, x[4], avr.Tj, avr.Th),
]
lag_state(u, z, T_lead, T_lag) = iszero(T_lag) ? u : (1.0 - T_lead / T_lag) * z

# Slopes of the rectifier output with its source voltage and with the load
function rectifier_slopes(VE, load)
    load <= 0.0 && return 1.0, 0.0
    load <= 0.433 * VE && return 1.0, -0.577
    Vf = rectifier_output(VE, load)
    load < 0.75 * VE && return 0.75 * VE / Vf, -load / Vf
    return 1.732, -1.732
end

saturation_slope(avr, x) =
    2 * avr.saturation_coeffs[2] * max(x - avr.saturation_coeffs[1], 0.0)

# Transfer functions to the field voltage, at the operating point `x` of the diagram
function esac6a_transfer(s, avr, x, u)
    regulator =
        avr.Ka * (1 + s * avr.Tk) / (1 + s * avr.Ta) * (1 + s * avr.Tc) / (1 + s * avr.Tb)
    limiter = if 0.0 < esac6a_signals(x, avr, u).VH < avr.VH_max
        1 + avr.Kh * (1 + s * avr.Tj) / (1 + s * avr.Th)
    else
        1.0
    end
    exciter = s * avr.Te + limiter * (avr.Ke + saturation_slope(avr, x[5]))
    source, load = rectifier_slopes(x[5], avr.Kc * u.Ifd)
    V_ref = source * regulator / exciter
    Ifd = load * avr.Kc - source * limiter * avr.Kd / exciter
    return (; V_ref, Vt = -V_ref / (1 + s * avr.Tr), Ifd)
end

esac6a_limits!(x, p, t) = (x[5] = max(x[5], 0.0); return)

# States of ESAC8B: measured voltage, integral part, lagged error, regulator, field voltage
function esac8b_signals(x, avr, u)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr)
    derivative = avr.Kd * lag_rate(error, x[3], avr.Td)
    pid = avr.Ka * (avr.Kp * error + x[2] + derivative)
    VR = limit_to(lag_output(pid, x[4], avr.Ta), avr.Vr_lim)
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        avr.Ki * error,
        lag_rate(error, x[3], avr.Td),
        lag_rate(pid, x[4], avr.Ta),
        (VR - avr.Ke * x[5] - dc_saturation(avr, x[5])) / avr.Te,
    ]
    return (; VR, Vf = x[5], rates)
end

function esac8b_start(avr, Vt, Vf, Ifd)
    VR = avr.Ke * Vf + dc_saturation(avr, Vf)
    error = iszero(avr.Ki) ? VR / (avr.Ka * avr.Kp) : 0.0
    return [Vt, iszero(avr.Ki) ? 0.0 : VR / avr.Ka, error, VR, Vf], Vt + error
end

function esac8b_states(x, avr, u)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr)
    return [
        lag_output(u.Vt, x[1], avr.Tr),
        iszero(avr.Ki) ? 0.0 : x[2] / avr.Ki,
        iszero(avr.Td) ? 0.0 : -avr.Kd / avr.Td * x[3],
        esac8b_signals(x, avr, u).VR,
        x[5],
    ]
end

function esac8b_transfer(s, avr, x, u)
    integral = iszero(avr.Ki) ? 0.0 : avr.Ki / s
    pid = avr.Kp + integral + s * avr.Kd / (1 + s * avr.Td)
    exciter = s * avr.Te + avr.Ke + saturation_slope(avr, x[5])
    V_ref = pid * avr.Ka / ((1 + s * avr.Ta) * exciter)
    return (; V_ref, Vt = -V_ref / (1 + s * avr.Tr), Ifd = 0.0)
end

function esac8b_limits!(x, (m, avr, u), t)
    x[4] = limit_to(x[4], avr.Vr_lim)
    x[5] = max(x[5], 0.0)
    return
end

# Compound source `VE = Kp Vt + j (Ki + Kp Xl) It`, with a complex Kp. The terminal voltage is the
# reference, so the current is (P - jQ) / Vt. It is zero without P and Q in the inputs.
source_inputs(u) = (; P = 0.0, Q = 0.0, u...)
source_gains(avr) = (avr.Kp * cis(deg2rad(avr.thetap)), avr.Ki, avr.Xl)
source_gains(avr::PSY.EXPIC1) = (complex(avr.Kp), avr.Ki, 0.0)
# The second rectifier of ST8C has the current alone as its source
source_gains(avr::PSY.ST8C) = (complex(0.0), avr.K_i2, 0.0)
compound_source(avr, u) = compound_source(source_gains(avr), u)
function compound_source((Kp, Ki, Xl)::Tuple, u)
    (; Vt, P, Q) = source_inputs(u)
    return Kp * Vt + im * (Ki + Kp * Xl) * complex(P, -Q) / Vt
end

source_load(avr, u) = avr.Kc * u.Ifd
source_load(avr::PSY.ST8C, u) = avr.K_c2 * u.Ifd

# Load of the rectifier per unit of its source, which gives its range
rectifier_load(avr, u) = source_load(avr, u) / abs(compound_source(avr, u))
rectifier_load(avr::PSY.ST8C, u) =
    if avr.SW1_Flag < 2
        avr.K_c1 * u.Ifd / abs(compound_source(st8c_first_gains(avr), u))
    else
        source_load(avr, u) / abs(compound_source(avr, u))
    end

# The first rectifier of ST8C has the terminal or a constant voltage as its source
st8c_first_gains(avr) = (avr.K_p * cis(deg2rad(avr.theta_p)), avr.K_i1, avr.X_l)
st8c_first_source(avr, u) =
    avr.SW1_Flag < 2 ? abs(compound_source(st8c_first_gains(avr), u)) : avr.K_p

# Slopes of the size of the source voltage. They are zero without a source.
source_slopes(avr, u) = source_slopes(source_gains(avr), u)
function source_slopes((Kp, Ki, Xl)::Tuple, u)
    (; Vt, P, Q) = source_inputs(u)
    X, VE = im * (Ki + Kp * Xl), compound_source((Kp, Ki, Xl), u)
    slope(dVE) = iszero(VE) ? 0.0 : real(conj(VE) * dVE) / abs(VE)
    dVE_dVt = Kp - X * complex(P, -Q) / Vt^2
    return (Vt = slope(dVE_dVt), P = slope(X / Vt), Q = slope(-im * X / Vt))
end

# Voltage of the bridge with a maximum, for ESST3A and ESST4B
source_bridge(avr, u) =
    min(rectifier_output(abs(compound_source(avr, u)), avr.Kc * u.Ifd), avr.VB_max)

# States of ESST4B: measured voltage, integral parts of both regulators, lagged regulator output
function esst4b_signals(x, avr, u)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr)
    outer = avr.K_pr * error + x[2]
    VR = limit_to(outer, avr.Vr_lim)
    VA = lag_output(VR, x[4], avr.Ta)
    VB = source_bridge(avr, u)
    # The feedback closes a loop without a lag: the excess falls along a line in VM
    inner(VM) = avr.K_pm * (VA - avr.Kg * VB * VM) + x[3]
    low, high = avr.Vm_lim
    excess_low, excess_high = inner(low) - low, inner(high) - high
    VM = if excess_low <= 0.0
        low + zero(excess_low)
    elseif excess_high >= 0.0
        high + zero(excess_high)
    else
        low + (high - low) * excess_low / (excess_low - excess_high)
    end
    inner_error = VA - avr.Kg * VB * VM
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        is_held(error, outer, avr.Vr_lim) ? zero(error) : avr.K_ir * error,
        is_held(inner_error, inner(VM), avr.Vm_lim) ? zero(VM) : avr.K_im * inner_error,
        lag_rate(VR, x[4], avr.Ta),
    ]
    return (; VR, VM, VB, Vf = VB * VM, rates)
end

function esst4b_start(avr, Vt, Vf, Ifd; P = 0.0, Q = 0.0)
    VB = source_bridge(avr, (; Vt, Ifd, P, Q))
    # An integrator has no error at its input
    inner_error = iszero(avr.K_im) ? Vf / VB / avr.K_pm : 0.0
    VR = avr.Kg * Vf + inner_error
    error = iszero(avr.K_ir) ? VR / avr.K_pr : 0.0
    integrals = (iszero(avr.K_ir) ? 0.0 : VR, iszero(avr.K_im) ? 0.0 : Vf / VB)
    return [Vt, integrals..., VR], Vt + error
end

esst4b_states(x, avr, u) = [
    lag_output(u.Vt, x[1], avr.Tr),
    iszero(avr.K_ir) ? 0.0 : x[2] / avr.K_ir,
    lag_output(esst4b_signals(x, avr, u).VR, x[4], avr.Ta),
    iszero(avr.K_im) ? 0.0 : x[3] / avr.K_im,
]

function esst4b_transfer(s, avr, x, u)
    integral(K) = iszero(K) ? 0.0 : K / s
    C1 = (avr.K_pr + integral(avr.K_ir)) / (1 + s * avr.Ta)
    C2 = avr.K_pm + integral(avr.K_im)
    (; VB, VM) = esst4b_signals(x, avr, u)
    loop = 1 + avr.Kg * VB * C2
    V_ref = VB * C1 * C2 / loop
    # The terminal voltage, the powers and the field current also act through the source voltage
    VE, slopes = abs(compound_source(avr, u)), source_slopes(avr, u)
    source, load = rectifier_slopes(VE, avr.Kc * u.Ifd)
    direct = rectifier_output(VE, avr.Kc * u.Ifd) < avr.VB_max ? VM / loop : 0.0
    return (
        V_ref = V_ref,
        Vt = -V_ref / (1 + s * avr.Tr) + direct * source * slopes.Vt,
        Ifd = direct * load * avr.Kc,
        P = direct * source * slopes.P,
        Q = direct * source * slopes.Q,
    )
end

# States of ST8C: measured voltage, integral parts of both regulators, lagged regulator output, lagged
# field current
function st8c_signals(x, avr, u)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr)
    outer = avr.K_pr * error + x[2]
    difference = limit_to(outer, avr.Vpi_lim) - lag_output(avr.K_f * u.Ifd, x[5], avr.T_f)
    inner = avr.K_pa * difference + x[3]
    regulator = avr.K_a * limit_to(inner, avr.Va_lim)
    VR = limit_to(lag_output(regulator, x[4], avr.T_a), avr.Vr_lim)
    VE1 = st8c_first_source(avr, u)
    VB1 = min(rectifier_output(VE1, avr.K_c1 * u.Ifd), avr.VB1_max)
    VE2 = abs(compound_source(avr, u))
    VB2 = min(rectifier_output(VE2, source_load(avr, u)), avr.VB2_max)
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        is_held(error, outer, avr.Vpi_lim) ? zero(error) : avr.K_ir * error,
        is_held(difference, inner, avr.Va_lim) ? zero(error) : avr.K_ia * difference,
        lag_rate(regulator, x[4], avr.T_a),
        lag_rate(avr.K_f * u.Ifd, x[5], avr.T_f),
    ]
    return (; VR, VE1, VB1, VE2, VB2, Vf = VB1 * VR + VB2, rates)
end

function st8c_start(avr, Vt, Vf, Ifd; P = 0.0, Q = 0.0)
    u = (; V_ref = Vt, Vt, Ifd, P, Q)
    (; VB1, VB2) = st8c_signals(zeros(5), avr, u)
    VR = (Vf - VB2) / VB1
    # An integrator has no error at its input
    return [Vt, avr.K_f * Ifd, VR / avr.K_a, VR, avr.K_f * Ifd], Vt
end

function st8c_limits!(x, (_, avr, _), t)
    x[4] = limit_to(x[4], avr.Vr_lim)
    return
end

st8c_states(x, avr, u) = [
    lag_output(u.Vt, x[1], avr.Tr),
    x[2] / avr.K_ir,
    x[3] / avr.K_ia,
    st8c_signals(x, avr, u).VR,
    lag_output(avr.K_f * u.Ifd, x[5], avr.T_f),
]

function st8c_transfer(s, avr, x, u)
    (; VR, VE1, VB1, VE2, VB2) = st8c_signals(x, avr, u)
    inner = VB1 * (avr.K_pa + avr.K_ia / s) * avr.K_a / (1 + s * avr.T_a)
    V_ref = inner * (avr.K_pr + avr.K_ir / s)
    # Each rectifier acts directly while it is below its maximum
    source1, load1 =
        VR .* rectifier_slopes(VE1, avr.K_c1 * u.Ifd) .* (VB1 < avr.VB1_max)
    source2, load2 =
        rectifier_slopes(VE2, source_load(avr, u)) .* (0.0 < VB2 < avr.VB2_max)
    # The constant source has no slopes
    first_slopes =
        (avr.SW1_Flag < 2) .* values(source_slopes(st8c_first_gains(avr), u))
    dVt, dP, dQ = source1 .* first_slopes .+ source2 .* values(source_slopes(avr, u))
    return (
        V_ref = V_ref,
        Vt = -V_ref / (1 + s * avr.Tr) + dVt,
        Ifd = -inner * avr.K_f / (1 + s * avr.T_f) + load1 * avr.K_c1 + load2 * avr.K_c2,
        P = dP,
        Q = dQ,
    )
end

# States of ESST3A: measured voltage, lagged input of the lead-lag block, regulator output, inner
# regulator output
function esst3a_signals(x, avr, u)
    VI = limit_to(u.V_ref - lag_output(u.Vt, x[1], avr.Tr), avr.Vi_lim)
    regulator = avr.Ka * lead_lag_output(VI, x[2], avr.Tc, avr.Tb)
    VA = limit_to(lag_output(regulator, x[3], avr.Ta), avr.Vr_lim)
    VB = source_bridge(avr, u)
    VM = limit_to(x[4], avr.Vm_lim)
    VG = min(avr.Kg * VB * VM, avr.VG_max)
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        lag_rate(VI, x[2], avr.Tb),
        lag_rate(regulator, x[3], avr.Ta),
        (avr.Km * (VA - VG) - x[4]) / avr.Tm,
    ]
    return (; VI, VA, VB, VG, VM, Vf = VB * VM, rates)
end

function esst3a_limits!(x, (_, avr, _), t)
    x[3] = limit_to(x[3], avr.Vr_lim)
    x[4] = limit_to(x[4], avr.Vm_lim)
    return
end

function esst3a_start(avr, Vt, Vf, Ifd; P = 0.0, Q = 0.0)
    VM = Vf / source_bridge(avr, (; Vt, Ifd, P, Q))
    VA = VM / avr.Km + min(avr.Kg * Vf, avr.VG_max)
    return [Vt, VA / avr.Ka, VA, VM], Vt + VA / avr.Ka
end

function esst3a_states(x, avr, u)
    (; VI, VA, VM) = esst3a_signals(x, avr, u)
    return [lag_output(u.Vt, x[1], avr.Tr), lag_state(VI, x[2], avr.Tc, avr.Tb), VA, VM]
end

function esst3a_transfer(s, avr, x, u)
    (; VB, VM, Vf) = esst3a_signals(x, avr, u)
    outer = avr.Ka * (1 + s * avr.Tc) / (1 + s * avr.Tb) / (1 + s * avr.Ta)
    inner = avr.Km / (1 + s * avr.Tm)
    loop = 1 + (avr.Kg * Vf < avr.VG_max ? VB * inner * avr.Kg : 0.0)
    V_ref = VB * inner * outer / loop
    # The terminal voltage, the powers and the field current also act through the source voltage
    VE, slopes = abs(compound_source(avr, u)), source_slopes(avr, u)
    source, load = rectifier_slopes(VE, avr.Kc * u.Ifd)
    direct = rectifier_output(VE, avr.Kc * u.Ifd) < avr.VB_max ? VM / loop : 0.0
    return (
        V_ref = V_ref,
        Vt = -V_ref / (1 + s * avr.Tr) + direct * source * slopes.Vt,
        Ifd = direct * load * avr.Kc,
        P = direct * source * slopes.P,
        Q = direct * source * slopes.Q,
    )
end

# States of EXAC1A: measured voltage, lagged inputs of the lead-lag block, amplifier output,
# exciter voltage, lagged input of the rate feedback
function exac1a_signals(x, avr, u)
    Vf = rectifier_output(x[4], avr.Kc * u.Ifd)
    VF = avr.Kf * lag_rate(Vf, x[5], avr.Tf)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr) - VF
    amplifier = avr.Ka * lead_lag_output(error, x[2], avr.Tc, avr.Tb)
    VA = limit_to(lag_output(amplifier, x[3], avr.Ta), avr.Va_lim)
    VR = limit_to(VA, avr.Vr_lim)
    VFE = avr.Kd * u.Ifd + avr.Ke * x[4] + dc_saturation(avr, x[4])
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        lag_rate(error, x[2], avr.Tb),
        lag_rate(amplifier, x[3], avr.Ta),
        (VR - VFE) / avr.Te,
        lag_rate(Vf, x[5], avr.Tf),
    ]
    return (; error, VA, VR, VE = x[4], Vf, rates)
end

function exac1a_start(avr, Vt, Vf, Ifd)
    VE, VFE = ac_exciter_start(avr, Vf, Ifd)
    return [Vt, VFE / avr.Ka, VFE, VE, Vf], Vt + VFE / avr.Ka
end

function exac_states(m, x, avr, u)
    (; error, VA) = m.signals(x, avr, u)
    return [
        lag_output(u.Vt, x[1], avr.Tr),
        lag_state(error, x[2], avr.Tc, avr.Tb),
        VA,
        x[4],
        -avr.Kf / avr.Tf * x[5],
    ]
end

function exac1a_transfer(s, avr, x, u)
    regulator = (1 + s * avr.Tc) / (1 + s * avr.Tb) * avr.Ka / (1 + s * avr.Ta)
    exciter = s * avr.Te + avr.Ke + saturation_slope(avr, x[4])
    source, load = rectifier_slopes(x[4], avr.Kc * u.Ifd)
    forward = source * regulator / exciter
    loop = 1 + forward * s * avr.Kf / (1 + s * avr.Tf)
    V_ref = forward / loop
    Ifd = (load * avr.Kc - source * avr.Kd / exciter) / loop
    return (; V_ref, Vt = -V_ref / (1 + s * avr.Tr), Ifd)
end

# States of EXAC2: those of EXAC1A, with the field current of the exciter in the rate feedback.
# `gate` is zero while the field current limiter acts
function exac2_signals(x, avr, u)
    VFE = avr.Kd * u.Ifd + avr.Ke * x[4] + dc_saturation(avr, x[4])
    VF = avr.Kf * lag_rate(VFE, x[5], avr.Tf)
    error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr) - VF
    amplifier = avr.Ka * lead_lag_output(error, x[2], avr.Tc, avr.Tb)
    VA = limit_to(lag_output(amplifier, x[3], avr.Ta), avr.Va_lim)
    VL = avr.Kl * (avr.V_lr - VFE)
    gate = min(VA - avr.Kh * VFE - VL, 0.0)
    VR = limit_to(avr.Kb * (VL + gate), avr.Vr_lim)
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        lag_rate(error, x[2], avr.Tb),
        lag_rate(amplifier, x[3], avr.Ta),
        (VR - VFE) / avr.Te,
        lag_rate(VFE, x[5], avr.Tf),
    ]
    Vf = rectifier_output(x[4], avr.Kc * u.Ifd)
    return (; error, VA, VR, gate, VE = x[4], Vf, rates)
end

function exac2_start(avr, Vt, Vf, Ifd)
    VE, VFE = ac_exciter_start(avr, Vf, Ifd)
    VA = VFE / avr.Kb + avr.Kh * VFE
    return [Vt, VA / avr.Ka, VA, VE, VFE], Vt + VA / avr.Ka
end

function exac2_transfer(s, avr, x, u)
    regulator = (1 + s * avr.Tc) / (1 + s * avr.Tb) * avr.Ka / (1 + s * avr.Ta)
    slope = avr.Ke + saturation_slope(avr, x[4])
    # Effect of the exciter field current on its own input, with the regulator before the gate
    loop = 1 + avr.Kb * (avr.Kh + regulator * s * avr.Kf / (1 + s * avr.Tf))
    exciter = s * avr.Te + slope * loop
    source, load = rectifier_slopes(x[4], avr.Kc * u.Ifd)
    V_ref = source * avr.Kb * regulator / exciter
    Ifd = load * avr.Kc - source * loop * avr.Kd / exciter
    return (; V_ref, Vt = -V_ref / (1 + s * avr.Tr), Ifd)
end

function exac_limits!(x, (m, avr, u), t)
    x[3] = limit_to(x[3], avr.Va_lim)
    x[4] = max(x[4], 0.0)
    return
end

expic1_filter_lag(avr) = max(avr.Ta_2, avr.Ta_4)
# Time constants of the first and of the second lag in the rate feedback, in the order that puts
# a zero first
expic1_feedback_lags(avr) =
    iszero(avr.Tf_2) && avr.Kf > 0.0 ? (avr.Tf_2, avr.Tf_1) : (avr.Tf_1, avr.Tf_2)

# Voltage of the bridge of EXPIC1. Without a source gain it is 1.
expic1_bridge(avr, u) =
    if iszero(avr.Kp) && iszero(avr.Ki)
        one(u.Vt)
    else
        rectifier_output(abs(compound_source(avr, u)), avr.Kc * u.Ifd)
    end

# States of EXPIC1: measured voltage, integral part of the regulator, lagged input of the filter,
# field voltage, regulator output after one and after two lags
function expic1_signals(x, avr, u)
    T1, T2 = expic1_feedback_lags(avr)
    function regulator(VR)
        VF = avr.Kf * lag_rate(lag_output(VR, x[5], T1), x[6], T2)
        error = u.V_ref - lag_output(u.Vt, x[1], avr.Tr) - VF
        pi_part = avr.Ka * avr.Ta * error + x[2]
        VA = limit_to(pi_part, avr.Va_lim)
        y = lead_lag_output(VA, x[3], avr.Ta_3, expic1_filter_lag(avr))
        return (; error, pi_part, VA, VR = limit_to(y, avr.Vr_lim))
    end
    # With one lag, the feedback closes a loop without a state. Its output falls with VR.
    low, high = avr.Vr_lim
    for _ in 1:(iszero(T1) && avr.Kf > 0.0 ? 60 : 0)
        middle = (low + high) / 2
        low, high = regulator(middle).VR > middle ? (middle, high) : (low, middle)
    end
    (; error, pi_part, VA, VR) = regulator(low)
    VB = expic1_bridge(avr, u)
    E0 = limit_to(VB * VR, avr.Efd_lim)
    exciter = if iszero(avr.Te)
        zero(E0)
    else
        (E0 - avr.Ke * x[4] - dc_saturation(avr, x[4])) / avr.Te
    end
    rates = [
        lag_rate(u.Vt, x[1], avr.Tr),
        is_held(error, pi_part, avr.Va_lim) ? zero(error) : avr.Ka * error,
        lag_rate(VA, x[3], expic1_filter_lag(avr)),
        exciter,
        lag_rate(VR, x[5], T1),
        lag_rate(lag_output(VR, x[5], T1), x[6], T2),
    ]
    return (; VA, VR, VB, E0, Vf = lag_output(E0, x[4], avr.Te), rates)
end

function expic1_start(avr, Vt, Vf, Ifd; P = 0.0, Q = 0.0)
    VB = expic1_bridge(avr, (; Vt, Ifd, P, Q))
    E0 = iszero(avr.Te) ? Vf : avr.Ke * Vf + dc_saturation(avr, Vf)
    VR = E0 / VB
    return [Vt, VR, VR, Vf, VR, VR], Vt
end

function expic1_states(x, avr, u)
    (; VA, VR, Vf) = expic1_signals(x, avr, u)
    T1, T2 = expic1_feedback_lags(avr)
    return [
        lag_output(u.Vt, x[1], avr.Tr),
        x[2] / avr.Ka,
        lag_state(VA, x[3], avr.Ta_3, expic1_filter_lag(avr)),
        Vf,
        lag_output(VR, x[5], T1),
        iszero(T2) ? 0.0 : -avr.Kf / T2 * x[6],
    ]
end

function expic1_transfer(s, avr, x, u)
    filter = (1 + s * avr.Ta_3) / ((1 + s * avr.Ta_2) * (1 + s * avr.Ta_4))
    regulator = avr.Ka * (1 + s * avr.Ta) / s * filter
    feedback = s * avr.Kf / ((1 + s * avr.Tf_1) * (1 + s * avr.Tf_2))
    exciter = if iszero(avr.Te)
        1.0
    else
        1 / (s * avr.Te + avr.Ke + saturation_slope(avr, x[4]))
    end
    (; VR, VB) = expic1_signals(x, avr, u)
    V_ref = VB * exciter * regulator / (1 + regulator * feedback)
    VE, slopes = abs(compound_source(avr, u)), source_slopes(avr, u)
    source, load = rectifier_slopes(max(VE, eps()), avr.Kc * u.Ifd)
    direct = iszero(VE) ? 0.0 : VR * exciter
    return (
        V_ref = V_ref,
        Vt = -V_ref / (1 + s * avr.Tr) + direct * source * slopes.Vt,
        Ifd = direct * load * avr.Kc,
        P = direct * source * slopes.P,
        Q = direct * source * slopes.Q,
    )
end

# States of EX4VSA: lagged regulator input, field voltage, timer of the field current limiter
function ex4vsa_signals(x, avr, u)
    overcurrent = u.Ifd - avr.Iflim
    timer_rate = if overcurrent < avr.d
        -1.0
    elseif overcurrent < 0.0
        0.0
    else
        avr.f + avr.Spar * overcurrent
    end
    error = u.V_ref - u.Vt
    limiter = x[3] > 0.0 ? avr.K2 * overcurrent : Inf
    regulator_input = min(error, limiter)
    y = avr.G * lead_lag_output(regulator_input, x[1], avr.Ta, avr.Tb)
    rates = [
        lag_rate(regulator_input, x[1], avr.Tb),
        is_pushed(y, x[2], avr.E_lim) ? zero(y) : lag_rate(y, x[2], avr.Te),
        is_held(timer_rate, x[3], avr.Oel_lim) ? 0.0 : timer_rate,
    ]
    Vf = limit_to(lag_output(y, x[2], avr.Te), avr.E_lim)
    return (; limiting = limiter < error ? 1.0 : 0.0, timer = x[3], Vf, rates)
end

ex4vsa_start(avr, Vt, Vf, Ifd) = [Vf / avr.G, Vf, avr.Oel_lim.min], Vt + Vf / avr.G

function ex4vsa_states(x, avr, u)
    error = u.V_ref - u.Vt
    limiter = x[3] > 0.0 ? avr.K2 * (u.Ifd - avr.Iflim) : Inf
    Vll = avr.G * lag_state(min(error, limiter), x[1], avr.Ta, avr.Tb)
    return [Vll, ex4vsa_signals(x, avr, u).Vf, x[3]]
end

function ex4vsa_transfer(s, avr, x, u)
    regulator = avr.G * (1 + s * avr.Ta) / ((1 + s * avr.Tb) * (1 + s * avr.Te))
    if ex4vsa_signals(x, avr, u).limiting == 1.0
        return (V_ref = 0.0, Vt = 0.0, Ifd = avr.K2 * regulator)
    end
    return (V_ref = regulator, Vt = -regulator, Ifd = 0.0)
end

function ex4vsa_limits!(x, (m, avr, inputs), t)
    x[2] = limit_to(x[2], avr.E_lim)
    x[3] = limit_to(x[3], avr.Oel_lim)
    return
end

# `start` gives the states of the diagram and V_ref, `states` the states of the package
const ESAC6A_MODEL = (
    name = "ESAC6A",
    build = ac_esac6a,
    signals = esac6a_signals,
    start = esac6a_start,
    states = esac6a_states,
    transfer = esac6a_transfer,
    limits! = esac6a_limits!,
)
const ESAC8B_MODEL = (
    name = "ESAC8B",
    build = ac_esac8b,
    signals = esac8b_signals,
    start = esac8b_start,
    states = esac8b_states,
    transfer = esac8b_transfer,
    limits! = esac8b_limits!,
)
const ESST4B_MODEL = (
    name = "ESST4B",
    build = ac_esst4b,
    signals = esst4b_signals,
    start = esst4b_start,
    states = esst4b_states,
    transfer = esst4b_transfer,
    limits! = (x, p, t) -> nothing,
)
# Not in `AC_MODELS`, because its default data uses the terminal current
const ST8C_MODEL = (
    name = "ST8C",
    build = ac_st8c,
    signals = st8c_signals,
    start = st8c_start,
    states = st8c_states,
    transfer = st8c_transfer,
    limits! = st8c_limits!,
)
# ST8C with the source from the terminal for its first rectifier
const ST8C_TERMINAL_MODEL = (;
    ST8C_MODEL...,
    name = "ST8C with the terminal source",
    build = (; kwargs...) -> ac_st8c(;
        SW1_Flag = 1,
        K_i1 = 0.4,
        X_l = 0.05,
        theta_p = 10.0,
        kwargs...,
    ),
)
const EXAC1A_MODEL = (
    name = "EXAC1A",
    build = ac_exac1a,
    signals = exac1a_signals,
    start = exac1a_start,
    states = (x, avr, u) -> exac_states(EXAC1A_MODEL, x, avr, u),
    transfer = exac1a_transfer,
    limits! = exac_limits!,
)
const EXAC2_MODEL = (
    name = "EXAC2",
    build = ac_exac2,
    signals = exac2_signals,
    start = exac2_start,
    states = (x, avr, u) -> exac_states(EXAC2_MODEL, x, avr, u),
    transfer = exac2_transfer,
    limits! = exac_limits!,
)
const EXPIC1_MODEL = (
    name = "EXPIC1",
    build = ac_expic1,
    signals = expic1_signals,
    start = expic1_start,
    states = expic1_states,
    transfer = expic1_transfer,
    limits! = (x, p, t) -> nothing,
)
const EX4VSA_MODEL = (
    name = "EX4VSA",
    build = ac_ex4vsa,
    signals = ex4vsa_signals,
    start = ex4vsa_start,
    states = ex4vsa_states,
    transfer = ex4vsa_transfer,
    limits! = ex4vsa_limits!,
)
# Not in `AC_MODELS`, because PowerSystems does not have it
const ESST3A_MODEL = (
    name = "ESST3A",
    build = ac_esst3a,
    signals = esst3a_signals,
    start = esst3a_start,
    states = esst3a_states,
    transfer = esst3a_transfer,
    limits! = esst3a_limits!,
)
const AC_MODELS = (
    ESAC6A_MODEL,
    ESAC8B_MODEL,
    ESST4B_MODEL,
    EXAC1A_MODEL,
    EXAC2_MODEL,
    EXPIC1_MODEL,
    EX4VSA_MODEL,
)

# Parameters `p = (model, avr, inputs)`, with `inputs(t) = (; V_ref, Vt, Ifd)`
ac_diagram!(du, x, (m, avr, inputs), t) = (du .= m.signals(x, avr, inputs(t)).rates; return)

ac_block_inputs(block; dV_ref = Returns(0.0), dVt = Returns(0.0), dIfd = Returns(0.0)) =
    t -> (
        V_ref = block.V_ref + dV_ref(t),
        Vt = DC_VT0 + dVt(t),
        Ifd = AVR_IFD0 + dIfd(t),
    )

"""
States, in the order of the package, and signals of the diagram with hard limits at the `times`,
from the start at the operating point `(Vt, Vf, Ifd)`
"""
function ac_diagram_response(m, avr, inputs, times; Vf0 = DC_EFD0, steps = 5000)
    start = inputs(0.0)
    x0, _ = m.start(avr, start.Vt, Vf0, start.Ifd)
    x = hard_limit_response(
        ac_diagram!,
        m.limits!,
        x0,
        (m, avr, inputs),
        times;
        steps = steps,
    )
    # A sample at a change of the inputs is the one before it
    u = [inputs(max(t - 1e-9, 0.0)) for t in times]
    signals = [m.signals(x[:, k], avr, u[k]) for k in eachindex(times)]
    states = reduce(hcat, [m.states(x[:, k], avr, u[k]) for k in eachindex(times)])
    return states, signals
end

ac_machine() = psse_controls("GENSAL/ThreeBus_GENSAL.dyr").machine

# Field current and power of `ac_machine`, on its base, from the simulated states
function gensal_outputs(x, index, bus_ix, machine)
    V_d, V_q = PSID.ri_dq(x[index[:δ]]) * x[bus_ix]
    eq_p, ψ_kd, ψq_pp = x[index[:eq_p]], x[index[:ψ_kd]], x[index[:ψq_pp]]
    (; R, Xd, Xd_p, Xd_pp, Xl) = machine.base_machine
    ψd_pp = eq_p + (Xd_p - Xd_pp) / (Xd_p - Xl) * (ψ_kd - eq_p)
    I_d = (-R * (V_d + ψq_pp) + Xd_pp * (ψd_pp - V_q)) / (R^2 + Xd_pp^2)
    I_q = (Xd_pp * (V_d + ψq_pp) + R * (ψd_pp - V_q)) / (R^2 + Xd_pp^2)
    damper = (Xd_p - Xd_pp) / (Xd_p - Xl)^2 * (eq_p - ψ_kd - (Xd_p - Xl) * I_d)
    Ifd = eq_p + dc_saturation(machine, eq_p) + (Xd - Xd_p) * (I_d + damper)
    return (; Ifd, P = V_d * I_d + V_q * I_q, Q = V_q * I_d - V_d * I_q)
end

# The simulated terminal voltage, field current and power, as inputs of the diagram
function ac_network_inputs(sim, V_ref)
    solution = read_results(sim).solution
    wrapper = only(PSID.get_dynamic_injectors(sim.inputs))
    index = PSID.get_global_index(wrapper)
    bus = PSID.get_bus_ix(wrapper)
    bus_ix = [bus, bus + PSID.get_bus_count(sim.inputs)]
    machine = PSY.get_synchronous_machine_dynamics(wrapper.device)
    return function (t)
        x = solution(t; continuity = :right)
        outputs = gensal_outputs(x, index, bus_ix, machine)
        return (; V_ref = V_ref(t), Vt = hypot(x[bus_ix]...), outputs...)
    end
end

# The unit has another base power than the system, and the exciters use the current of the unit
function build_rebased_case(avr; machine = ac_machine())
    sys = build_controls_case(; machine = machine, avr = avr)
    static = only(get_components(ThermalStandard, sys))
    unit = get_dynamic_injector(static)
    remove_component!(sys, unit)
    PSY.rebase_component!(static, 80.0)
    add_component!(sys, unit, static)
    @test PSY.get_base_power(unit) == 80.0
    return sys
end
