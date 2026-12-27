"""
Test the plant control of a battery, `ActiveOuterBESSController` and `ReactiveOuterBESSController`.

The expected values come from Figures 3 and 4 of Calero et al. (DOI 10.1109/TSG.2020.3016298): a
separate solution of the figures against an infinite bus, and their transfer functions.
"""

using PowerSimulationsDynamics: _bess_active_power!
using OrdinaryDiffEqRosenbrock: Rodas5P

include(joinpath(TEST_FILES_DIR, "utils/bess_cases.jl"))

##################### Separate solution of the figures, with an infinite bus ################

# Start of the battery and of the infinite bus. The voltage is that behind `rg + j lg`.
function bess_start(sim)
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, BESS)
    source = only(PSID.get_static_injectors(sim.inputs))
    return (
        P = PSID.get_P_ref(wrapper),
        Q = PSID.get_Q_ref(wrapper),
        V = PSID.get_V_ref(wrapper),
        E = PSID.get_V_ref(source),
        θ = PSID.get_θ_ref(source),
    )
end

# Voltage behind the filter reactance and its angle to the infinite bus. The current is Ip - j Iq
# in the frame of this voltage.
function bess_voltage(Ip, Iq, E)
    R, X = BESS_FILTER.rg, BESS_FILTER.lg + BESS_X_LINE
    drop = X * Ip - R * Iq
    return R * Ip + X * Iq + sqrt(E^2 - drop^2), asin(drop / E)
end

# Output of a dead band, a limit, and a lag that can have no time constant
bess_band(x, d) = abs(x) <= d ? 0.0 : x - sign(x) * d
bess_limit(x, limits) = min(max(x, limits.min), limits.max)
bess_lag(u, x, T) = iszero(T) ? u : x
bess_lag_rate(u, x, T) = iszero(T) ? 0.0 : (u - x) / T
# Lead-lag from its lagged input `x`
bess_lead_lag(u, x, T1, T2) = iszero(T2) ? u : x + T1 / T2 * (u - x)

function bess_reference_rates(s, p, start, u)
    f_lag,
    w_lag,
    l_lag,
    lg_lag,
    x_i,
    P_ramp,
    P_lag,
    V_lag,
    x_v,
    Iq_lag,
    Ip,
    Iq,
    vd,
    vq,
    ϵ,
    θ_pll =
        s
    V, θ = bess_voltage(Ip, Iq, u.E)
    θ += u.θ

    # PLL
    ωp = 2 * π * p.pll.frequency_lp
    e = p.pll.atan ? atan(vq, vd) : vq
    f = 1 + p.pll.kp_pll * e + p.pll.ki_pll * ϵ

    # Figure 3
    Δf = bess_lag(f - u.ω_ref, f_lag, p.T_rf)
    a = p.K_osc * p.K_w * Δf
    y1 = iszero(p.T_w) ? 0.0 : a - w_lag
    y2 = bess_lead_lag(y1, l_lag, p.T_l1, p.T_l2)
    y3 = bess_lead_lag(y2, lg_lag, p.T_lg1, p.T_lg2)
    P_pod = p.FL_P in (1, 3) ? bess_limit(y3, p.P_lim) : 0.0
    secondary = p.FL_P >= 2 && iszero(p.K_d)
    y = secondary ? -p.K_pf * Δf + x_i : p.K_d * bess_band(-Δf, p.db_p)
    ΔP = p.FL_P >= 2 ? bess_limit(y, p.P_lim) : 0.0
    ramp = p.dP_lim.max < 99.0
    P_in = ΔP + u.P_ref
    P_ref = bess_limit((ramp ? P_ramp : P_in) - P_pod, p.P_lim)

    # Figure 4, with the power factor of the text of the paper
    V_m = bess_lag(V, V_lag, p.T_rv)
    error = bess_band(u.V_ref - V_m, p.db_q)
    Q_ref = if p.FL_Q == 0
        u.Q_ref
    elseif p.FL_Q == 1
        start.Q / start.P * bess_lag(V * Ip, P_lag, p.T_p)
    else
        p.Kp_vr * error + p.Ki_vr * x_v + u.Q_ref
    end
    Q_ref = bess_limit(Q_ref, p.Q_lim)

    # Current control with priority of the active current, and the converter
    Ip_cmd = bess_limit(P_ref / V_m, (min = 0.0, max = p.I_max))
    Iq_max = sqrt(p.I_max^2 - Ip_cmd^2)
    return (
        bess_lag_rate(f - u.ω_ref, f_lag, p.T_rf),
        bess_lag_rate(a, w_lag, p.T_w),
        bess_lag_rate(y1, l_lag, p.T_l2),
        bess_lag_rate(y2, lg_lag, p.T_lg2),
        secondary ? -p.K_if * Δf + p.K_wd * (ΔP - y) : 0.0,
        ramp ? bess_limit((P_in - P_ramp) / 1e-3, p.dP_lim) : 0.0,
        bess_lag_rate(V * Ip, P_lag, p.T_p),
        bess_lag_rate(V, V_lag, p.T_rv),
        p.FL_Q == 2 ? error : 0.0,
        (Q_ref / V_m - Iq_lag) / BESS_T_CONVERTER,
        (Ip_cmd - Ip) / BESS_T_CONVERTER,
        (bess_limit(Iq_lag, (min = -Iq_max, max = Iq_max)) - Iq) / BESS_T_CONVERTER,
        ωp * (V * cos(θ - θ_pll) - vd),
        ωp * (V * sin(θ - θ_pll) - vq),
        e,
        BESS_W0 * (f - 1),
    )
end

# P and Q at the bus, and its voltage
function bess_reference_outputs(s, u)
    Ip, Iq = s[11], s[12]
    I = complex(Ip, -Iq)
    V = first(bess_voltage(Ip, Iq, u.E)) - complex(BESS_FILTER.rg, BESS_FILTER.lg) * I
    S = V * conj(I)
    return (P = real(S), Q = imag(S), V = abs(V))
end

"""
Solve the figures with the inputs that each `(time, change)` of `events` sets, and give the outputs
at each 0.01 s until `t_end`. A point at the time of an event has the state before it.
"""
function bess_reference(p, start, events, t_end; h = 1e-5)
    u = (
        E = start.E,
        θ = start.θ,
        ω_ref = 1.0,
        P_ref = start.P,
        Q_ref = start.Q,
        V_ref = start.V,
    )
    Ip, Iq = start.P / start.V, start.Q / start.V
    θ = last(bess_voltage(Ip, Iq, u.E)) + u.θ
    s = (
        0.0, 0.0, 0.0, 0.0, 0.0, start.P, start.P, start.V, 0.0,
        Iq, Ip, Iq, start.V, 0.0, 0.0, θ,
    )
    rates(s) = bess_reference_rates(s, p, start, u)
    outputs = [bess_reference_outputs(s, u)]
    for k in 1:round(Int, t_end / 0.01)
        for _ in 1:round(Int, 0.01 / h)
            k1 = rates(s)
            k2 = rates(s .+ h / 2 .* k1)
            k3 = rates(s .+ h / 2 .* k2)
            k4 = rates(s .+ h .* k3)
            s = s .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        end
        push!(outputs, bess_reference_outputs(s, u))
        for (time, change) in events
            if round(Int, time / 0.01) == k
                u = merge(u, change)
            end
        end
    end
    return outputs
end

# Outputs of the battery in per unit on its base, at the bus
function bess_series(res)
    ts, P = get_activepower_series(res, BESS)
    Q = last(get_reactivepower_series(res, BESS))
    V = last(get_voltage_magnitude_series(res, 102))
    ratio = 100.0 / BESS_BASE
    return (; ts, P = P .* ratio, Q = Q .* ratio, V)
end

# `steps` has `(time, signal, change)` with the change from the start value
function run_bess(
    p,
    steps;
    t_end = 2.0,
    model = MassMatrixModel,
    solver = Rodas5P(),
    P = 0.4,
)
    sys = bess_case(p; P)
    start = bess_start(bess_simulation(sys))
    inverter, source = get_component(PSY.DynamicInverter, sys, BESS),
    get_component(Source, sys, "InfBus")
    from = (
        ω_ref = 1.0,
        P_ref = start.P,
        Q_ref = start.Q,
        V_ref = start.V,
        E = start.E,
        θ = start.θ,
    )
    perturbations = map(steps) do (time, signal, change)
        value = from[signal] + change
        signal == :E && return SourceBusVoltageChange(time, source, :V_ref, value)
        signal == :θ && return SourceBusVoltageChange(time, source, :θ_ref, value)
        return ControlReferenceChange(time, inverter, signal, value)
    end
    sim = bess_simulation(
        sys,
        collect(PSID.Perturbation, perturbations);
        model,
        tspan = (0.0, t_end),
    )
    @test execute!(sim, solver; BESS_TOLERANCES..., saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    events = [
        (time, NamedTuple{(signal,)}((from[signal] + change,))) for
        (time, signal, change) in steps
    ]
    return bess_series(read_results(sim)),
    bess_reference(p, start, events, t_end),
    start,
    read_results(sim)
end

bess_difference(series, outputs) =
    map(s -> maximum(abs, series[s] .- getproperty.(outputs, s)), (P = :P, Q = :Q, V = :V))

######################################### Tests ############################################

const BESS_STATES = (
    active = Dict(
        (0, 500.0) => Symbol[],
        (1, 500.0) => [:Δf_m, :x_w, :x_l, :x_lg],
        (2, 500.0) => [:Δf_m],
        (2, 0.0) => [:Δf_m, :x_i],
        (3, 500.0) => [:Δf_m, :x_w, :x_l, :x_lg],
        (3, 0.0) => [:Δf_m, :x_w, :x_l, :x_lg, :x_i],
    ),
    reactive = Dict(0 => [:V_m], 1 => [:V_m, :P_m], 2 => [:V_m, :x_vr]),
)

@testset "The battery control has only the states that it uses" begin
    for ((FL_P, K_d), expected) in BESS_STATES.active
        active = bess_active(bess_parameters(; FL_P, K_d))
        @test PSY.get_states(active) == expected
        @test PSY.get_n_states(active) == length(expected)
        active = bess_active(bess_parameters(; FL_P, K_d, dP_lim = (min = -0.5, max = 0.5)))
        @test PSY.get_states(active) == [:P_rl; expected]
    end
    for (FL_Q, expected) in BESS_STATES.reactive
        @test PSY.get_states(bess_reactive(bess_parameters(; FL_Q))) == expected
    end
    @test_throws "FL_P" bess_active(bess_parameters(; FL_P = 4))
    @test_throws "FL_Q" bess_reactive(bess_parameters(; FL_Q = 3))
end

@testset "The battery control starts at the power flow: FL_P = $FL_P, K_d = $K_d, FL_Q = $FL_Q" for (
        FL_P,
        K_d,
    ) in (
        (0, 500.0),
        (1, 500.0),
        (2, 500.0),
        (2, 0.0),
        (3, 500.0),
        (3, 0.0),
    ),
    FL_Q in 0:2

    sys = bess_case(bess_parameters(; FL_P, K_d, FL_Q))
    for model in (MassMatrixModel, ResidualModel)
        sim = bess_simulation(sys; model)
        residual = similar(sim.x0_init)
        PSID.ResidualModel(sim.inputs, sim.x0_init, PSID.SimCache)(
            residual,
            zero(residual),
            sim.x0_init,
            nothing,
            0.0,
        )
        @test maximum(abs, residual) < 1e-9
        start = bess_start(sim)
        # The references are those behind the resistance and the reactance of the filter.
        I2 = (start.P^2 + start.Q^2) / start.V^2
        @test start.P ≈ 0.4 + BESS_FILTER.rg * I2 atol = 1e-8
        # An integrator holds its value on an infinite bus, so it adds an eigenvalue of zero.
        eigenvalues = get_eigenvalues(small_signal_analysis(sim))
        integrators = (FL_P >= 2 && iszero(K_d)) + (FL_Q == 2)
        @test count(λ -> abs(λ) < 1e-6, eigenvalues) == integrators
        @test all(λ -> real(λ) < 1e-6, eigenvalues)
    end
end

@testset "The battery control matches a separate solution of the figures: $name" for (
    name,
    options,
    steps,
) in BESS_MODES
    p = bess_parameters(; options...)
    series, outputs, _ = run_bess(p, steps)
    difference = bess_difference(series, outputs)
    maximum(difference) < 1e-6 || @error "$name: $difference"
    @test maximum(difference) < 1e-6
end

@testset "The battery control with a ResidualModel and IDA: $name" for (
    name,
    options,
    steps,
) in
                                                                       BESS_MODES[[14, 20]]
    p = bess_parameters(; options...)
    series, outputs, _ = run_bess(p, steps; model = ResidualModel, solver = IDA())
    @test maximum(bess_difference(series, outputs)) < 1e-6
end

@testset "The frequency response of the damping branch is that of Figure 3, $name" for (
    name,
    options,
) in (
    "Table I" => (;),
    "second lead-lag" => (; T_lg1 = 0.05, T_lg2 = 0.03),
)
    p = bess_parameters(; FL_P = 1, options...)
    sim = bess_simulation(bess_case(p))
    m = linearize(
        sim;
        inputs = [ControlInput(BESS, :ω_ref)],
        outputs = [
            ControlOutput(BESS, :P),
            ControlOutput(BESS, :Q),
            ControlOutput("BUS 2", :Vm),
        ],
    )
    frequencies = exp10.(range(-1, 3; length = 60))
    response = frequency_response(m, frequencies)

    # Changes of the voltage behind the filter, its angle, and the outputs, for Ip and Iq.
    # The powers are on the base of the system.
    start = bess_start(sim)
    Ip, Iq = start.P / start.V, start.Q / start.V
    Z_bus = complex(BESS_FILTER.rg, BESS_FILTER.lg)
    θ = last(bess_voltage(Ip, Iq, start.E))
    Z = Z_bus + im * BESS_X_LINE
    # E exp(-j θ) + Z (Ip - j Iq) = V, so dV + j E exp(-j θ) dθ = Z (dIp - j dIq)
    k = start.E * cis(-θ)
    network = map((1.0, -im)) do dI
        dθ = imag(Z * dI) / real(k)
        dV = real(Z * dI) + imag(k) * dθ
        V_bus, dV_bus = start.V - Z_bus * complex(Ip, -Iq), dV - Z_bus * dI
        dS = BESS_BASE / 100.0 * (dV_bus * complex(Ip, Iq) + V_bus * conj(dI))
        return (; dV, dθ, y = [real(dS), imag(dS), real(conj(V_bus) * dV_bus) / abs(V_bus)])
    end
    lag(T, s) = 1 / (1 + s * T)
    expected = map(frequencies) do ω
        s = im * ω
        damping =
            p.K_osc * p.K_w * s * p.T_w * lag(p.T_w, s) *
            (1 + s * p.T_l1) * lag(p.T_l2, s) * (1 + s * p.T_lg1) * lag(p.T_lg2, s)
        G = (p.pll.kp_pll + p.pll.ki_pll / s) * lag(1 / (2 * π * p.pll.frequency_lp), s)
        pll = G / (1 + G * BESS_W0 / s)
        measured = damping * lag(p.T_rf, s) / start.V * lag(BESS_T_CONVERTER, s)
        # dIp = measured * (dω_ref - pll dθ) - a dV and dIq = - b dV
        a = start.P / start.V^2 * lag(p.T_rv, s) * lag(BESS_T_CONVERTER, s)
        b = start.Q / start.V^2 * lag(p.T_rv, s) * lag(BESS_T_CONVERTER, s)^2
        feedback = [
            measured * pll * network[1].dθ+a * network[1].dV measured * pll * network[2].dθ+a * network[2].dV
            b*network[1].dV b*network[2].dV
        ]
        dI = (LinearAlgebra.I + feedback) \ [measured, 0.0]
        return dI[1] * network[1].y + dI[2] * network[2].y
    end
    for (k, H) in enumerate(expected)
        @test all(isapprox.(response[:, 1, k], H; rtol = 1e-7, atol = 1e-7))
    end
end

# Active power, reactive power and voltage behind the filter, which the control sees
function bess_control_values(series, k)
    V, S = series.V[k], complex(series.P[k], series.Q[k])
    I = conj(S / V)
    V_control = V + complex(BESS_FILTER.rg, BESS_FILTER.lg) * I
    S_control = V_control * conj(I)
    return (P = real(S_control), Q = imag(S_control), V = abs(V_control))
end

const NARROW_P = (min = -0.3, max = 0.7)
const NARROW_Q = (min = -0.3, max = 0.3)

@testset "The battery control holds a limit and releases it: $name" for (
    name,
    options,
    signal,
    change,
    held,
    value,
) in (
    ("P_max", (; P_lim = NARROW_P), :P_ref, 0.5, :P, start -> 0.7),
    ("P_min", (; P_lim = (min = 0.0, max = 0.7)), :P_ref, -0.6, :P, start -> 0.0),
    ("droop, P_max", (; FL_P = 2, P_lim = NARROW_P), :ω_ref, 4e-3, :P, start -> 0.7),
    (
        "droop, P_min",
        (; FL_P = 2, P_lim = NARROW_P),
        :ω_ref,
        -4e-3,
        :P,
        start -> start.P - 0.3,
    ),
    ("Q_max", (; Q_lim = NARROW_Q), :Q_ref, 0.5, :Q, start -> 0.3),
    ("Q_min", (; Q_lim = NARROW_Q), :Q_ref, -0.9, :Q, start -> -0.3),
)
    p = bess_parameters(; options...)
    series, outputs, start, _ =
        run_bess(p, [(0.1, signal, change), (1.0, signal, 0.0)]; t_end = 3.0)
    @test maximum(bess_difference(series, outputs)) < 1e-6
    hold = bess_control_values(series, findfirst(≈(1.0), series.ts))
    @test hold[held] ≈ value(start) atol = 1e-6
    for s in (:P, :Q, :V)
        @test last(series[s]) ≈ first(series[s]) atol = 1e-6
    end
end

@testset "The integrators of the battery control at a limit" begin
    # Anti-windup of the PI control: at rest, K_wd (y - P_min) = K_if Δf
    p = bess_parameters(; FL_P = 2, K_d = 0.0, P_lim = NARROW_P)
    steps = [(0.1, :ω_ref, -2e-4), (6.0, :ω_ref, 0.0)]
    series, outputs, start, res = run_bess(p, steps; t_end = 7.0)
    @test maximum(bess_difference(series, outputs)) < 1e-6
    k = findfirst(≈(6.0), series.ts)
    @test bess_control_values(series, k).P ≈ start.P - 0.3 atol = 1e-6
    x_i = last(get_state_series(res, (BESS, :x_i)))[k]
    Δf, y = 2e-4, -0.3 - p.K_if * 2e-4 / p.K_wd
    @test x_i ≈ y + p.K_pf * Δf atol = 1e-2
    # The power leaves its limit in less than 0.1 s, without a wait for the integrator.
    @test series.P[k + 10] - series.P[k] > 0.01

    # The figure has no anti-windup for the voltage, so the limit holds longer than the step.
    p = bess_parameters(; FL_Q = 2, Q_lim = NARROW_Q)
    for (change, value) in ((0.03, 0.3), (-0.06, -0.3))
        steps = [(0.1, :V_ref, change), (1.0, :V_ref, 0.0)]
        series, outputs, start, _ = run_bess(p, steps; t_end = 15.0)
        @test maximum(bess_difference(series, outputs)) < 1e-6
        for t in (1.0, 1.1)
            @test bess_control_values(series, findfirst(≈(t), series.ts)).Q ≈ value atol =
                1e-6
        end
        @test abs(bess_control_values(series, lastindex(series.ts)).V - start.V) <
              p.db_q + 1e-5
    end
end

@testset "The limit of the damping branch" begin
    # On a ramp of the frequency reference, the washout has the constant output K_osc K_w T_w rate.
    p = bess_parameters(; FL_P = 1, P_lim = (min = -0.3, max = 0.9))
    for (rate, change) in ((2e-3, 2e-3 * 2552.0 * 0.031), (1e-2, 0.3))
        sys = bess_case(p)
        ramp = InputSignal(
            ControlInput(BESS, :ω_ref),
            t -> rate * clamp(t - 0.1, 0.0, 9.9),
            [0.1, 10.0],
        )
        sim = bess_simulation(sys, ramp; tspan = (0.0, 20.0))
        start = bess_start(sim)
        @test execute!(sim, Rodas5P(); BESS_TOLERANCES..., saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        series = bess_series(read_results(sim))
        hold = bess_control_values(series, findfirst(≈(10.0), series.ts))
        @test hold.P ≈ start.P + change atol = 1e-4
        @test last(series.P) ≈ first(series.P) atol = 1e-4
    end
end

# At rest, with the power or a part of it equal to its limit
@testset "The derivatives of the active power at a limit do not depend on the chunks: $name" for (
    name,
    P_lim,
) in (
    ("PI, P_ref at P_max", (min = -1.0, max = 0.5)),
    ("PI at P_min", (min = 0.0, max = 1.0)),
)
    active = bess_active(bess_parameters(; FL_P = 2, K_d = 0.0, P_lim))
    x = zeros(PSY.get_n_states(active))
    function power_and_rates(x)
        rates = similar(x)
        power = _bess_active_power!(rates, x, active, 0.0, 0.5)
        return [power; rates]
    end
    in_chunks(N) = PSID.ForwardDiff.jacobian(
        power_and_rates,
        x,
        PSID.ForwardDiff.JacobianConfig(power_and_rates, x, PSID.ForwardDiff.Chunk(N)),
    )
    @test in_chunks(1) == in_chunks(length(x))
end

@testset "The ramp limit of the battery control" begin
    p = bess_parameters(; dP_lim = (min = -0.2, max = 0.5))
    series, outputs, start, _ =
        run_bess(p, [(0.1, :P_ref, 0.3), (1.1, :P_ref, 0.0)]; t_end = 3.0)
    @test maximum(bess_difference(series, outputs)) < 1e-6
    power(t) = bess_control_values(series, findfirst(≈(t), series.ts)).P
    @test (power(0.6) - power(0.4)) / 0.2 ≈ 0.5 atol = 1e-3
    @test power(1.1) ≈ start.P + 0.3 atol = 1e-6
    @test (power(2.0) - power(1.6)) / 0.4 ≈ -0.2 atol = 1e-3
    @test power(3.0) ≈ start.P atol = 1e-6
    # The ramp limit does not act on the damping branch.
    fast, slow = map((99.0, 0.01)) do rate
        p = bess_parameters(; FL_P = 1, dP_lim = (min = -rate, max = rate))
        return first(run_bess(p, [(0.1, :ω_ref, 2e-4)]))
    end
    @test maximum(abs, fast.P .- slow.P) < 1e-6
end

@testset "The division by the voltage has a lower limit" begin
    sim = bess_simulation(bess_case(bess_parameters()))
    wrapper = PSID.get_dynamic_wrapper(sim.inputs, BESS)
    ix = PSID.get_global_index(wrapper)[:V_m]
    rates = map((0.0, 0.005, 0.01)) do V_m
        x = copy(sim.x0_init)
        x[ix] = V_m
        ode = PSID._evaluate_device(wrapper, sim.inputs, x).ode
        return [ode[k] for k in eachindex(ode) if PSY.get_states(wrapper)[k] != :V_m]
    end
    @test all(isfinite, rates[1])
    @test rates[1] == rates[2] == rates[3]
end

######################################## Errors ############################################

bess_inputs(sys) = PSID.SimulationInputs(MassMatrixModel, sys, ConstantFrequency())

@testset "The battery control rejects parts that do not fit" begin
    for FL_P in 1:3
        p = bess_parameters(; FL_P, pll = FixedFrequency())
        @test_throws "a FixedFrequency does not measure it" bess_inputs(bess_case(p))
    end
    # Constant power does not use the frequency.
    sim = bess_simulation(bess_case(bess_parameters(; pll = FixedFrequency())))
    @test is_stable(small_signal_analysis(sim))

    inner = CurrentModeControl(; kpc = 1.27, kic = 14.3, kffv = 0.0)
    @test_throws "does not take the commands of the inner control CurrentModeControl" bess_inputs(
        bess_case(bess_parameters(); inner),
    )
    converter = AverageConverter(; rated_voltage = 138.0, rated_current = 100.0)
    @test_throws "takes other signals" bess_inputs(
        bess_case(bess_parameters(); inner, converter),
    )
    inner = bess_inner(; Q_Flag = true)
    @test_throws "needs Q_Flag = false" bess_inputs(bess_case(bess_parameters(); inner))
    for (name, limits) in (
        (:P_lim, (min = 0.1, max = 1.0)),
        (:dP_lim, (min = 0.1, max = 0.5)),
        (:dP_lim, (min = -0.5, max = -0.1)),
    )
        p = bess_parameters(; name => limits)
        @test_throws Regex("limits $name = .* must contain zero") bess_inputs(bess_case(p))
    end
end

function start_bess(sys)
    inputs = bess_inputs(sys)
    wrapper = only(PSID.get_dynamic_injectors(inputs))
    static = get_component(ThermalStandard, sys, BESS)
    inner_vars = zeros(PSID.get_inner_vars_count(PSID.get_device(wrapper)))
    op = PSID.get_operating_point(inputs)
    return PSID.initialize_dynamic_device!(wrapper, static, op, inner_vars)
end

@testset "The battery control rejects a start that it cannot hold" begin
    for (text, options) in (
        ("active power", (; P_lim = (min = -1.0, max = 0.3))),
        ("reactive power", (; Q_lim = (min = -0.1, max = 0.1))),
    )
        @test_throws "is outside a limit: $text" start_bess(
            bess_case(bess_parameters(; options...)),
        )
    end
    # With Ke = 0, RECurrentControlB cannot take a negative active current.
    @test_throws "is outside a limit: active current Ip" start_bess(
        bess_case(bess_parameters(); P = -0.2),
    )
    # The power of an idle battery at its filter is the loss in `rg`, and not zero.
    p = bess_parameters(; FL_Q = 1)
    for V in (0.99, 1.003)
        @test_throws "no power factor to hold" start_bess(bess_case(p; P = 0.0, V))
    end
    # With a larger resistance, the loss of an idle battery is above 0.01 pu.
    p = bess_parameters(; FL_Q = 1, Q_lim = (min = -3.0, max = 3.0), I_max = 3.0)
    for (rg, V) in ((0.02, 1.02), (0.01, 0.975))
        idle = bess_case(p; P = 0.0, V, filter = bess_filter(; rg))
        @test_throws "no power factor to hold" start_bess(idle)
    end
    # A small power is a start that it can hold.
    sim = bess_simulation(bess_case(p; P = 0.05))
    start = bess_start(sim)
    @test get_QP_ratio(
        PSY.get_reactive_power_control(
            PSID.get_device(PSID.get_dynamic_wrapper(sim.inputs, BESS)),
        ),
    ) ≈ start.Q / start.P
end

@testset "A battery starts with the reactive injection of its current control, FL_Q = $FL_Q" for FL_Q in
                                                                                                 0:2
    p = bess_parameters(; FL_Q)
    plain = bess_simulation(bess_case(p; P = 0.4))
    sys = bess_case(p; P = 0.4, inner = bess_inner(; K_qv = 2.0, V_ref0 = 1.05))
    sim = bess_simulation(sys)
    start(sim, state) = read_initial_conditions(sim)[BESS][state]
    # The current control gives a part of the same current.
    @test start(sim, :Iq) ≈ start(plain, :Iq) atol = 1e-6
    @test start(plain, :I_icv) - start(sim, :I_icv) > 0.05
    @test execute!(sim, Rodas5P(); BESS_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    _, Iq = get_state_series(read_results(sim), (BESS, :Iq))
    @test maximum(abs, Iq .- first(Iq)) < 1e-6
end

@testset "The two parts of the battery control work only together" begin
    other = outer_control_TypeAB()
    for part in (
        (; active = other.active_power_control),
        (; reactive = other.reactive_power_control),
    )
        sys = bess_case(bess_parameters(); part...)
        @test_throws "does not work with the reactive power control" bess_inputs(sys)
    end
end

@testset "A battery charges down to -Ke I_max of its RECurrentControlB" begin
    I_max, Ke = 1.2, 0.5
    inner = bess_inner(; I_max, Ke)
    sys = bess_case(bess_parameters(); P = -0.2, inner)
    unit = get_component(PSY.DynamicInverter, sys, BESS)
    step = ControlReferenceChange(0.1, unit, :P_ref, -1.0)
    sim = bess_simulation(sys, [step])
    # The start takes the charging current, about P / V.
    @test read_initial_conditions(sim)[BESS][:Ip] ≈ -0.2 atol = 0.01
    @test execute!(sim, Rodas5P(); BESS_TOLERANCES...) == PSID.SIMULATION_FINALIZED
    # The command of -1.0 pu of power stops at -Ke I_max of active current.
    _, Ip = get_state_series(read_results(sim), (BESS, :Ip))
    @test last(Ip) ≈ -Ke * I_max atol = 1e-6
    wrong = bess_case(bess_parameters(); inner = bess_inner(; Ke = 1.5))
    @test_throws "Ke = 1.5 of its RECurrentControlB must be between 0 and 1" start_bess(
        wrong,
    )
end

@testset "The linear model names the dead band of the voltage control" begin
    sim = bess_simulation(bess_case(bess_parameters(; FL_Q = 2)))
    @test_logs (:warn, r":V_ref .* inside its dead band \(-0.0001, 0.0001\)") min_level =
        Logging.Warn linearize(
        sim;
        inputs = [ControlInput(BESS, :V_ref)],
        outputs = [ControlOutput(BESS, :Q)],
    )
end

############################### Two machines and the battery ###############################

const BESS_BUS_3 = "generator-3-1"

# Two machines of 150 MVA behind a long line, and the battery next to the second. Own data.
function two_machine_case(p)
    sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests", "TwoMachinesBattery.raw"))
    foreach(
        transform_load_to_constant_impedance,
        collect(get_components(StandardLoad, sys)),
    )
    # Without grid side elements, the PLL measures the voltage of the bus.
    filter = bess_filter(; lg = 0.0, rg = 0.0)
    for generator in collect(get_components(ThermalStandard, sys))
        device = if get_name(generator) == BESS_BUS_3
            bess_for(generator, p; filter)
        else
            PSY.DynamicGenerator(;
                name = get_name(generator),
                frequency_ref = 60.0,
                synchronous_machine_dynamics = BaseMachine(0.0, 0.25, 1.05),
                shaft = SingleMass(4.0, 0.0),
                excitation_system_dynamics = avr_none(),
                turbine_governor_dynamics = tg_type2(),
                power_system_stabilizer_dynamics = pss_none(),
                base_power = get_base_power(generator),
            )
        end
        add_component!(sys, device, generator)
    end
    return sys
end

# Damping ratio of the mode where the two machines swing against each other
function swing_damping(p, frequency_reference)
    sim = Simulation(
        MassMatrixModel,
        two_machine_case(p),
        mktempdir(),
        (0.0, 1.0);
        frequency_reference,
    )
    eigenvalues = get_eigenvalues(small_signal_analysis(sim))
    @test all(λ -> real(λ) < 1e-6, eigenvalues)
    λ = argmin(λ -> abs(imag(λ) - 8.0), eigenvalues)
    return -real(λ) / abs(λ)
end

@testset "The battery control damps the swing of two machines" begin
    # The expected values are regression values of this model, not values of the paper.
    # K_wd = 1 and limits of 1 pu are our values. They do not act on these eigenvalues.
    for (options, expected) in (
        (; FL_P = 0) => 0.0667,
        (; FL_P = 1) => 0.0941,
        (; FL_P = 3, db_p = 0.0) => 0.1406,
    )
        p = bess_parameters(; options...)
        by_frame =
            [swing_damping(p, frame) for frame in (ConstantFrequency(), ReferenceBus())]
        @test by_frame[1] ≈ by_frame[2] atol = 1e-6
        @test by_frame[1] ≈ expected atol = 1e-4
    end
end

@testset "The battery control does not depend on the frame of the network" begin
    series = map((ConstantFrequency(), ReferenceBus())) do frequency_reference
        sys = two_machine_case(bess_parameters(; FL_P = 3))
        load = only(
            l for l in get_components(StandardLoad, sys) if get_number(get_bus(l)) == 2
        )
        step = LoadChange(0.1, load, :P_ref_impedance, 1.0)
        sim = @test_logs min_level = Logging.Warn Simulation(
            MassMatrixModel,
            sys,
            mktempdir(),
            (0.0, 3.0),
            step;
            frequency_reference,
        )
        @test execute!(sim, Rodas5P(); BESS_TOLERANCES..., saveat = 0.01) ==
              PSID.SIMULATION_FINALIZED
        return last(get_activepower_series(read_results(sim), BESS_BUS_3))
    end
    @test maximum(abs, series[1] .- first(series[1])) > 1e-2
    @test maximum(abs, series[1] .- series[2]) < 1e-6
end

@testset "The battery control has no weight in the frequency of the buses" begin
    battery = only(get_components(DynamicInverter, two_machine_case(bess_parameters())))
    impedance = PSID._internal_impedance(battery)
    @test isnothing(@test_logs PSID._check_impedance(impedance, battery))
end
