# Exciters with a field current written from their block diagrams, without the blocks of the package

# Outputs and rate of a lag that is bypassed with a time constant of zero
lag_output(u, x, T) = iszero(T) ? u : x
lag_rate(u, x, T) = iszero(T) ? zero(x) : (u - x) / T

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

# Compound source `VE = Kp Vt + j (Ki + Kp Xl) It`, with a complex Kp. The terminal voltage is the
# reference, so the current is (P - jQ) / Vt. It is zero without P and Q in the inputs.
source_inputs(u) = (; P = 0.0, Q = 0.0, u...)
# The second rectifier of ST8C has the current alone as its source
source_gains(avr::PSY.ST8C) = (complex(0.0), avr.K_i2, 0.0)
compound_source(avr, u) = compound_source(source_gains(avr), u)
function compound_source((Kp, Ki, Xl)::Tuple, u)
    (; Vt, P, Q) = source_inputs(u)
    return Kp * Vt + im * (Ki + Kp * Xl) * complex(P, -Q) / Vt
end

source_load(avr::PSY.ST8C, u) = avr.K_c2 * u.Ifd

# Slopes of the rectifier output with its source voltage and with the load
function rectifier_slopes(VE, load)
    load <= 0.0 && return 1.0, 0.0
    load <= 0.433 * VE && return 1.0, -0.577
    Vf = rectifier_output(VE, load)
    load < 0.75 * VE && return 0.75 * VE / Vf, -load / Vf
    return 1.732, -1.732
end

# Load of the rectifier per unit of its source, which gives its range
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

const ST8C_MODEL = (
    name = "ST8C",
    build = ac_st8c,
    signals = st8c_signals,
    start = st8c_start,
    states = st8c_states,
    transfer = st8c_transfer,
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
# Parameters `p = (model, avr, inputs)`, with `inputs(t) = (; V_ref, Vt, Ifd)`
ac_diagram!(du, x, (m, avr, inputs), t) = (du .= m.signals(x, avr, inputs(t)).rates; return)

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
