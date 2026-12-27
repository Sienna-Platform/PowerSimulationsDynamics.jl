# Cases with the converter REGC_C, behind a reactance to an infinite bus, and a separate solution of
# its block diagram

using OrdinaryDiffEqRosenbrock: Rodas5P

include(joinpath(TEST_FILES_DIR, "aux_models", "REGC_C.jl"))
include(joinpath(TEST_FILES_DIR, "aux_models", "BESSOuterControl.jl"))

const REGC = "generator-102-1"
const REGC_BASE = 50.0

# Data inside the ranges of the memo, on the base of the inverter
regc_parameters(; kwargs...) = (;
    T_fltr = 0.02,
    Rrpwr = 10.0,
    Rate_Flag = false,
    Iqr_lims = (min = -999.0, max = 999.0),
    K_ip = 2.0,
    K_ii = 40.0,
    I_max = 1.3,
    PQ_Flag = true,
    T_e = 0.01,
    K_ppll = 5.0,
    K_ipll = 500.0,
    w_lim = (min = -10.0, max = 10.0),
    V_frz = 0.3,
    rf = 0.005,
    lf = 0.15,
    Xg = 0.3,
    T_rv = 0.02,
    T_iq = 0.02,
    I_cmd = 1.2,
    T_net = 1e-3,
    control = regc_lag_control,
    hold! = (s, p) -> nothing,
    margins = (s, p) -> (s[1] - p.V_frz,),
    switch! = (s, p, u, k, is_up) -> nothing,
    kwargs...,
)

const REGC_FIELDS = (
    :T_fltr,
    :Rrpwr,
    :Rate_Flag,
    :Iqr_lims,
    :K_ip,
    :K_ii,
    :I_max,
    :PQ_Flag,
    :T_e,
    :K_ppll,
    :K_ipll,
    :w_lim,
    :V_frz,
)

# Constant references: P_ref / V and Q_ref / V, each with the lag of the measured voltage
regc_plant(p) = (
    active_power_control = ActiveOuterBESSController(;
        FL_P = 0,
        T_rf = 0.0,
        K_osc = 0.0,
        K_w = 0.0,
        T_w = 0.0,
        T_l1 = 0.0,
        T_l2 = 0.0,
        T_lg1 = 0.0,
        T_lg2 = 0.0,
        K_d = 1.0,
        db_p = 0.0,
        K_pf = 0.0,
        K_if = 0.0,
        K_wd = 0.0,
        P_lim = (min = -2.0, max = 2.0),
        dP_lim = (min = -99.0, max = 99.0),
    ),
    reactive_power_control = ReactiveOuterBESSController(;
        FL_Q = 0,
        T_p = 0.0,
        T_rv = p.T_rv,
        db_q = 0.0,
        Kp_vr = 0.0,
        Ki_vr = 0.0,
        Q_lim = (min = -2.0, max = 2.0),
    ),
)

regc_inner(p) = RECurrentControlB(;
    Q_Flag = false,
    PQ_Flag = p.PQ_Flag,
    Vdip_lim = (min = -99.0, max = 99.0),
    T_rv = p.T_rv,
    dbd_pnts = (0.0, 0.0),
    K_qv = 0.0,
    Iqinj_lim = (min = -1.1, max = 1.1),
    V_ref0 = 0.0,
    K_vp = 0.0,
    K_vi = 1.0,
    T_iq = p.T_iq,
    I_max = p.I_cmd,
)

regc_unit(generator, p; controls...) = PSY.DynamicInverter(;
    name = get_name(generator),
    frequency_ref = 60.0,
    converter = REGC_C(; p[REGC_FIELDS]...),
    regc_plant(p)...,
    inner_control = regc_inner(p),
    dc_source = FixedDCSource(; voltage = 1.0),
    reference_frame_rotation = PSY.FixedFrequency(),
    filter = RLFilter(; rf = p.rf, lf = p.lf),
    base_power = get_base_power(generator),
    controls...,
)

# One inverter at bus 102 behind `Xg` to an infinite bus. `P` and `Xg` are on its base.
function regc_case(p; P = 0.7, V = 1.02, controls...)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "OMIB.raw"))
    x = p.Xg * 100.0 / REGC_BASE
    add_source_to_ref(sys, x / 2)
    PSY.set_x!(only(get_components(Line, sys)), x / 2 * u"SU")
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 101), 1.0)
    PSY.set_voltage_setpoint!(PSY.get_bus(sys, 102), V)
    generator = only(get_components(ThermalStandard, sys))
    PSY.rebase_component!(generator, REGC_BASE)
    PSY.set_active_power_setpoint!(generator, P * u"CU")
    add_component!(sys, regc_unit(generator, p; controls...), generator)
    return sys
end

const REGC_W0 = 2 * π * 60.0
const REGC_TOLERANCES = (abstol = 1e-9, reltol = 1e-9)
const REGC_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

function regc_simulation(
    sys,
    perturbations = PSID.Perturbation[];
    model = MassMatrixModel,
    tspan = (0.0, 1.0),
    kwargs...,
)
    sim = Simulation(model, sys, mktempdir(), tspan, perturbations; kwargs...)
    @test sim.status == PSID.BUILT
    return sim
end

function run_regc(
    args...;
    solver = Rodas5P(),
    tolerances = REGC_TOLERANCES,
    saveat = 0.01,
    kwargs...,
)
    sim = regc_simulation(args...; kwargs...)
    @test execute!(sim, solver; tolerances..., saveat) == PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

regc_state(res, state) = last(get_state_series(res, (REGC, state)))

# Outputs of the inverter in per unit on its base
function regc_series(res)
    ts, P = get_activepower_series(res, REGC)
    ratio =
        100.0 /
        get_base_power(get_component(PSY.DynamicInverter, PSID.get_system(res), REGC))
    Q = last(get_reactivepower_series(res, REGC)) .* ratio
    I =
        ratio .*
        hypot.(
            last(get_real_current_series(res, REGC)),
            last(get_imaginary_current_series(res, REGC)),
        )
    V = last(get_voltage_magnitude_series(res, 102))
    return (; ts, P = P .* ratio, Q, V, I, δ = regc_state(res, :δ_pll))
end

# From a command to its current at a stiff bus, with `rf = 0`: coefficients of the numerator and of
# the denominator, the highest power first. The limit at the network has the lag `T_net`.
regc_loop(p) = (
    (p.K_ip, p.K_ii),
    (
        p.T_net * p.T_e,
        p.T_net + p.T_e * (1 + p.Xg / p.lf),
        1 + p.K_ip,
        p.K_ii,
    ),
)
regc_loop(p, s) =
    evalpoly(s, reverse(regc_loop(p)[1])) / evalpoly(s, reverse(regc_loop(p)[2]))

######################## Separate solution of the diagram ##################################

regc_bound(x, low, high) = min(max(x, low), high)

# Table of cases of the current limit, in the frame of the terminal voltage
function regc_table(d, q, I_max, active_priority)
    d^2 + q^2 > I_max^2 || return d, q
    if active_priority
        abs(d) > I_max && return sign(d) * I_max, zero(q)
        return d, sign(q) * sqrt(I_max^2 - d^2)
    end
    abs(q) > I_max && return zero(d), sign(q) * I_max
    return sign(d) * sqrt(I_max^2 - q^2), q
end

# Voltage and current at the terminal in the network frame
function regc_network(s, p, u)
    I = complex(s[8], -s[9]) * cis(s[7])
    return u.E + im * p.Xg * I, I
end

regc_pi(e, x, kp, low, high) = regc_bound(kp * e + x, low, high)

# Electrical control with constant references. States: voltage, reactive command
function regc_lag_control(c, V, I, p, u)
    Vc, Iqcmd = c
    rates = [(abs(V) - Vc) / p.T_rv, (u.Q / Vc - Iqcmd) / p.T_iq]
    if p.PQ_Flag
        Ip = regc_bound(u.P / Vc, 0.0, p.I_cmd)
        rest = sqrt(p.I_cmd^2 - Ip^2)
        return rates, Ip, regc_bound(Iqcmd, -rest, rest), false
    end
    Iq = regc_bound(Iqcmd, -p.I_cmd, p.I_cmd)
    return rates, regc_bound(u.P / Vc, 0.0, sqrt(p.I_cmd^2 - Iq^2)), Iq, false
end

# States: those of the diagram, and then those of the electrical control
function regc_rates(s, p, u)
    Vm, x_p, x_q, Ed, Eq, x_w, δ, I_active, I_reactive, Ip_rl, Iq_rl = s
    V, I = regc_network(s, p, u)
    Vdq, Idq = V * cis(-δ), I * cis(-δ)
    control_rates, Ip, Iq, is_blocked = p.control(view(s, 12:length(s)), V, I, p, u)
    # Rate limits, with a time constant of 1 ms
    gain = p.Rate_Flag ? max(Vm, 0.01) : 1.0
    dIp_rl = dIq_rl = 0.0
    if p.Rrpwr < 99.0
        dIp_rl = (Ip * gain - Ip_rl) / 1e-3
        dIp_rl = Ip_rl >= 0.0 ? min(dIp_rl, p.Rrpwr) : max(dIp_rl, -p.Rrpwr)
        Ip = Ip_rl / gain
    end
    if p.Iqr_lims.max < 99.0
        dIq_rl = (Iq - Iq_rl) / 1e-3
        u.Q0 > 1e-6 && (dIq_rl = min(dIq_rl, p.Iqr_lims.max))
        u.Q0 < -1e-6 && (dIq_rl = max(dIq_rl, p.Iqr_lims.min))
        Iq = Iq_rl
    end
    # Current loops. The diagram has -1 at the output of the reactive one.
    e_p, e_q = Ip - real(Idq), Iq + imag(Idq)
    I_p = regc_pi(e_p, x_p, p.K_ip, -p.I_max, p.I_max)
    I_qneg = -regc_pi(e_q, x_q, p.K_ip, -p.I_max, p.I_max)
    Ed_in = real(Vdq) + I_p * p.rf - I_qneg * p.lf
    Eq_in = imag(Vdq) + I_qneg * p.rf + I_p * p.lf
    # Limited current of the source impedance, with a time constant of 1 ms
    free = (complex(Ed, Eq) - Vdq) / complex(p.rf, p.lf) * cis(-angle(Vdq))
    limited = complex(regc_table(real(free), imag(free), p.I_max, p.PQ_Flag)...)
    # A blocked converter gives no current, and its integrators go to zero.
    limited *= is_blocked ? 0.0 : cis(angle(Vdq))
    ω = regc_pi(imag(Vdq), x_w, p.K_ppll, p.w_lim...)
    rates = similar(s)
    rates[1:11] .= (
        (abs(V) - Vm) / p.T_fltr,
        is_blocked ? -x_p / 1e-3 : p.K_ii * e_p,
        is_blocked ? -x_q / 1e-3 : p.K_ii * e_q,
        (Ed_in - Ed) / p.T_e,
        (Eq_in - Eq) / p.T_e,
        Vm < p.V_frz ? 0.0 : p.K_ipll * imag(Vdq),
        ω,
        (real(limited) - I_active) / p.T_net,
        (-imag(limited) - I_reactive) / p.T_net,
        dIp_rl,
        dIq_rl,
    )
    rates[12:end] .= control_rates
    return rates
end

function regc_outputs(s, p, u)
    V, I = regc_network(s, p, u)
    S = V * conj(I)
    return (P = real(S), Q = imag(S), V = abs(V), I = abs(I), δ = s[7])
end

# Start of the inverter and of the infinite bus, from the closed form for `P` and `V` of `regc_case`
function regc_start(sys, p; P = 0.7, V = 1.02)
    source = only(PSID.get_static_injectors(regc_simulation(sys).inputs))
    E_bus = PSID.get_V_ref(source) * cis(PSID.get_θ_ref(source))
    θ = asin(P * p.Xg / (V * abs(E_bus)))
    Q = (V^2 - V * abs(E_bus) * cos(θ)) / p.Xg
    δ = angle(E_bus) + θ
    I = complex(P, -Q) / V
    E = V + complex(p.rf, p.lf) * I
    u = (P = P, Q = Q, E = E_bus, Q0 = Q)
    Ip_rl = P / V * (p.Rate_Flag ? V : 1.0)
    diagram = [V, P / V, Q / V, real(E), imag(E), 0.0, δ, P / V, Q / V, Ip_rl, Q / V]
    return [diagram; V; Q / V], u
end

function regc_step(s, p, u, h)
    k1 = regc_rates(s, p, u)
    k2 = regc_rates(s .+ h / 2 .* k1, p, u)
    k3 = regc_rates(s .+ h / 2 .* k2, p, u)
    k4 = regc_rates(s .+ h .* k3, p, u)
    s = s .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    s[2] = regc_bound(s[2], -p.I_max, p.I_max)
    s[3] = regc_bound(s[3], -p.I_max, p.I_max)
    s[6] = regc_bound(s[6], p.w_lim...)
    p.hold!(s, p)
    return s
end

# One step, or two steps around the time when one of the margins of the diagram changes its sign
function regc_advance(s, p, u, h)
    next = regc_step(s, p, u, h)
    before, after = p.margins(s, p), p.margins(next, p)
    any(before .* after .< 0.0) || return next
    crossed = findall(before .* after .< 0.0)
    part, k = findmin(k -> before[k] / (before[k] - after[k]), crossed)
    s = regc_step(s, p, u, part * h)
    p.switch!(s, p, u, crossed[k], after[crossed[k]] > 0.0)
    return regc_step(s, p, u, (1 - part) * h)
end

"""
Solve the diagram with the inputs that each `(time, change)` of `events` sets, and give the outputs
at each 0.01 s until `t_end`. A point at the time of an event has the state before it.
"""
function regc_reference(s, p, u, events, t_end; h = 2e-5)
    outputs = [regc_outputs(s, p, u)]
    for k in 1:round(Int, t_end / 0.01)
        for _ in 1:round(Int, 0.01 / h)
            s = regc_advance(s, p, u, h)
        end
        push!(outputs, regc_outputs(s, p, u))
        for (time, change) in events
            if round(Int, time / 0.01) == k
                u = merge(u, change)
            end
        end
    end
    return outputs
end

# Perturbations of PSID, and the same change of the inputs of the separate solution
function regc_event(kind, sys, u)
    unit = get_component(PSY.DynamicInverter, sys, REGC)
    source = get_component(Source, sys, "InfBus")
    Em, θ = abs(u.E), angle(u.E)
    if kind == :fault
        return [
            SourceBusVoltageChange(0.1, source, :V_ref, 0.4 * Em),
            SourceBusVoltageChange(0.25, source, :V_ref, Em),
        ],
        [(0.1, (E = 0.4 * u.E,)), (0.25, (E = u.E,))]
    elseif kind == :sag
        return [
            SourceBusVoltageChange(0.1, source, :V_ref, 0.7 * Em),
            SourceBusVoltageChange(0.25, source, :V_ref, Em),
        ],
        [(0.1, (E = 0.7 * u.E,)), (0.25, (E = u.E,))]
    elseif kind == :deep_fault
        return [
            SourceBusVoltageChange(0.1, source, :V_ref, 0.02 * Em),
            SourceBusVoltageChange(0.25, source, :V_ref, Em),
        ],
        [(0.1, (E = 0.02 * u.E,)), (0.25, (E = u.E,))]
    elseif kind == :two_faults
        times = (0.1, 0.25, 0.4, 0.5)
        ratios = (0.4, 1.0, 0.4, 1.0)
        return [
            SourceBusVoltageChange(t, source, :V_ref, r * Em) for
            (t, r) in zip(times, ratios)
        ],
        [(t, (E = r * u.E,)) for (t, r) in zip(times, ratios)]
    elseif kind == :swell
        return [
            SourceBusVoltageChange(0.1, source, :V_ref, 1.3 * Em),
            SourceBusVoltageChange(0.25, source, :V_ref, Em),
        ],
        [(0.1, (E = 1.3 * u.E,)), (0.25, (E = u.E,))]
    elseif kind == :angle_jump
        jump = deg2rad(10)
        return [SourceBusVoltageChange(0.1, source, :θ_ref, θ + jump)],
        [(0.1, (E = u.E * cis(jump),))]
    elseif kind == :P_ref
        return [ControlReferenceChange(0.1, unit, :P_ref, u.P + 0.2)],
        [(0.1, (P = u.P + 0.2,))]
    elseif kind == :V_ref
        return [ControlReferenceChange(0.1, unit, :V_ref, u.V - 0.03)],
        [(0.1, (V = u.V - 0.03,))]
    end
    return [ControlReferenceChange(0.1, unit, :Q_ref, u.Q - 0.3)],
    [(0.1, (Q = u.Q - 0.3,))]
end

"""
Largest difference between the simulation of `sys` and the separate solution, for both solvers.
"""
function test_regc_reference(name, sys, p, kind, s, u; limit = 1e-5)
    perturbations, events = regc_event(kind, sys, u)
    # The limits lower the order of the reference, so a fault needs a small step.
    h = kind in (:P_ref, :Q_ref, :V_ref, :angle_jump) ? 2e-5 : 2.5e-6
    reference = regc_reference(s, p, u, events, 1.0; h)
    for (model, solver) in REGC_SOLVERS
        series = regc_series(run_regc(sys, perturbations; model, solver))
        # The solver also saves the times of the events of the device.
        on_grid = filter(
            k -> isinteger(round(100 * series.ts[k]; digits = 6)),
            eachindex(series.ts),
        )
        series = map(values -> values[on_grid], series)
        difference, signal = maximum(regc_differences(series, reference))
        @info "$name, $kind, $(nameof(typeof(solver))): $signal differs by $difference"
        @test difference < limit
    end
    return reference
end

function regc_differences(series, outputs)
    return [
        maximum(abs, series[key] .- getproperty.(outputs, key)) => key for
        key in (:P, :Q, :V, :I, :δ)
    ]
end
