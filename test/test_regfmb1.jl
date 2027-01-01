"""
Test REGFM_B1, the grid-forming inverter with virtual synchronous machine control.

The expected values come from the specification UNIFI-2024-6-1: closed forms, its transfer
functions written by hand, and a separate solution of its equations against an infinite bus.
"""

using PowerSimulationsDynamics:
    _current_limits, _limited_pi, _max_angle, _steady_current_limit

include(joinpath(TEST_FILES_DIR, "utils", "regfma1_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "regfmb1_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "network_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "gfm_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "jacobian_cases.jl"))

add_b1!(sys, generator; kwargs...) =
    add_component!(sys, b1_for(generator; kwargs...), generator)

b1_case(; base_power = 100.0, parallel = false, start = GFM_START, kwargs...) =
    infinite_bus_case(
        (sys, generator) -> add_b1!(sys, generator; kwargs...);
        base_power,
        parallel,
        start,
    )

# `ω` is the virtual speed. The frequency of the unit is that of its internal voltage.
b1_series(res, name = GFM; kwargs...) =
    merge(gfm_series(res, name; kwargs...), (; ω = gfm_state(res, :ω_oc, name)))

# Current in the frame of the PLL, after the filter
b1_current(res, k, name = GFM) =
    complex(gfm_state(res, :Id_filt, name)[k], gfm_state(res, :Iq_filt, name)[k])

function test_b1_back_at_start(res, name = GFM; kwargs...)
    series = b1_series(res, name; kwargs...)
    for s in (:P, :Q, :V, :E, :I, :ω)
        @test last(series[s]) ≈ first(series[s]) atol = 1e-7
    end
    return
end

# Angle of the swing equation ahead of the PLL
b1_angle(res, name = GFM) = gfm_state(res, :θ_oc, name) .- gfm_state(res, :θ_pll, name)

######################### Separate solution of the specification ###########################

b1_ImaxSS(p) = p.ImaxSS <= 0.0 ? 1 / p.XL : p.ImaxSS
b1_kf(p) = iszero(p.kf) ? 1.0 : p.kf

# Equations (10) and (11)
b1_voltage_limits(x, p, Iq_max) =
    map(Iq -> hypot(x[5] + Iq * p.XL, x[2] * p.XL), (-Iq_max, Iq_max))

# Figure 5 and equation (12)
function b1_limits(x, p)
    Idinv, Iqinv = x[2], x[3]
    I_max = b1_ImaxSS(p)
    first_limit = b1_kf(p) * I_max
    rest = I_max^2 - (p.PQFlag ? Idinv : Iqinv)^2
    second_limit = rest > 0.0 ? sqrt(rest) : zero(rest)
    Id_max, Iq_max = p.PQFlag ? (first_limit, second_limit) : (second_limit, first_limit)
    E_min, E_max = b1_voltage_limits(x, p, Iq_max)
    return (;
        Id_max,
        Iq_max,
        E_min,
        E_max,
        δ_max = asin(p.XL * I_max),
    )
end

function b1_outputs(x, p, u)
    Pinv, Idinv, Iqinv, Qinv, Vinv, ΔP, Δω, z, δ_IT, x_E, x_PLL, δ_PLL, δ_ITmax, δ_ITmin = x
    limits = b1_limits(x, p)
    V_cmd = u.V_ref + p.mq * (p.VdrpFlag ? Iqinv : u.Q_ref - Qinv)
    # Figure 3 has the limits on the integrator and on the sum.
    x_E = clamp(x_E, limits.E_min, limits.E_max)
    E = clamp(p.kpv * (V_cmd - Vinv) + x_E, limits.E_min, limits.E_max)
    δ = δ_PLL + clamp(δ_IT, p.ESFlag ? δ_ITmin : 0.0, δ_ITmax)
    I = reference_current(p, E * cis(δ) - u.Vg, u.Xg)
    V = u.Vg + im * u.Xg * I
    S = V * conj(I)
    outputs = (
        P = real(S),
        Q = imag(S),
        V = abs(V),
        E = abs(V + complex(p.Re, p.XL) * I),
        I = abs(I),
        ω = 1.0 + Δω,
    )
    return outputs, V, I, V_cmd, limits
end

function b1_derivative(x, p, u)
    Pinv, Idinv, Iqinv, Qinv, Vinv, ΔP, Δω, z, δ_IT, x_E, x_PLL, δ_PLL, δ_ITmax, δ_ITmin = x
    y, V, I, V_cmd, limits = b1_outputs(x, p, u)
    is_frozen = abs(V) < p.VPLLfrz
    Vq = is_frozen ? 0.0 : imag(V * cis(-δ_PLL))
    I_dq = I * cis(-δ_PLL)
    Δω_PLL = clamp(p.kpPLL * Vq + x_PLL, p.dwPLL_lim.min, p.dwPLL_lim.max)
    droop = -(p.wFlag ? Δω_PLL : Δω) / p.mp
    iszero(p.Tp) && (ΔP = droop)
    P_cmd = u.P_ref + p.FFlag * ΔP
    return [
        (y.P - Pinv) / p.TPf,
        (real(I_dq) - Idinv) / p.TIf,
        (imag(I_dq) - Iqinv) / p.TIf,
        (y.Q - Qinv) / p.TQf,
        (y.V - Vinv) / p.TVf,
        iszero(p.Tp) ? 0.0 : (droop - ΔP) / p.Tp,
        (P_cmd - Pinv - p.D1 * Δω - p.D2 * (Δω - z)) / (2 * p.H),
        p.wD * (Δω - z),
        GFM_W0 * (Δω - Δω_PLL),
        p.kiv * (V_cmd - Vinv),
        p.kiPLL * Vq,
        is_frozen ? 0.0 : GFM_W0 * Δω_PLL,
        p.kI * (limits.Id_max - Idinv),
        p.kI * (-p.Ke * limits.Id_max - Idinv),
    ]
end

# Limits of the integrators, with the number of the state
function b1_fixed_limits(x, p)
    δ_max = b1_limits(x, p).δ_max
    return (
        (7, p.dw_lim.min, p.dw_lim.max),
        (13, 0.0, δ_max),
        (14, -δ_max, 0.0),
        (11, p.dwPLL_lim.min, p.dwPLL_lim.max),
    )
end
function b1_moving_limits(x, p, Iq_max = b1_limits(x, p).Iq_max)
    δ_max = b1_limits(x, p).δ_max
    δ_IT_min = p.ESFlag ? clamp(x[14], -δ_max, 0.0) : 0.0
    return (
        (9, δ_IT_min, clamp(x[13], 0.0, δ_max)),
        (10, b1_voltage_limits(x, p, Iq_max)...),
    )
end

# With `T_limit`, an integrator goes to its limit with this time constant and the speed of the
# limit, as in the model. At zero it stops at the limit at once, and jumps with a limit that moves.
function b1_step(x, p, u, h, T_limit)
    x_new = runge_kutta_step(x, h) do x
        dx = b1_derivative(x, p, u)
        T_limit > 0.0 || return dx
        for (k, lower, upper) in b1_fixed_limits(x, p)
            dx[k] = clamp(dx[k], (lower - x[k]) / T_limit, (upper - x[k]) / T_limit)
        end
        # The speed of `Iq_max` has no bound where `Iq_max` reaches zero, so the model has one.
        speed(f) = PSID.ForwardDiff.derivative(h -> f(x .+ h .* dx, h), 0.0)
        top_speed = b1_ImaxSS(p) / T_limit
        dIq_max = clamp(speed((x, _) -> b1_limits(x, p).Iq_max), -top_speed, top_speed)
        Iq_max = b1_limits(x, p).Iq_max
        speeds = speed() do x, h
            limits = b1_moving_limits(x, p, Iq_max + h * dIq_max)
            return [y for (_, pair...) in limits for y in pair]
        end
        for (n, (k, lower, upper)) in enumerate(b1_moving_limits(x, p))
            dx[k] = clamp(
                dx[k],
                speeds[2n - 1] + (lower - x[k]) / T_limit,
                speeds[2n] + (upper - x[k]) / T_limit,
            )
        end
        return dx
    end
    T_limit > 0.0 && return x_new
    # The moving limits depend on the states with fixed limits.
    for get_limits in (b1_fixed_limits, b1_moving_limits)
        for (k, lower, upper) in get_limits(x_new, p)
            x_new[k] = clamp(x_new[k], lower, upper)
        end
    end
    return x_new
end

function b1_start(p, start = GFM_START)
    E0 = start.V + complex(p.Re, p.XL) * start.I
    δ_PLL = angle(start.V)
    I_dq = start.I * cis(-δ_PLL)
    Vm = abs(start.V)
    Q_ref, V_ref = if p.VdrpFlag
        0.0, Vm - p.mq * imag(I_dq)
    elseif p.QVFlag
        0.0, Vm + p.mq * start.Q
    else
        start.Q, Vm
    end
    u = (P_ref = start.P, V_ref = V_ref, Q_ref = Q_ref, Vg = complex(1.0), Xg = GFM_XG)
    δ_max = asin(p.XL * b1_ImaxSS(p))
    measurements = [start.P, real(I_dq), imag(I_dq), start.Q, Vm]
    angles = [angle(E0) - δ_PLL, abs(E0), 0.0, δ_PLL, δ_max, -δ_max]
    return [measurements; zeros(3); angles], u
end

# The slope of `Iq_max` has no bound where `Iq_max` reaches zero, so the steps are shorter there.
function b1_steps(x, p, u, h, T_limit)
    n = b1_limits(x, p).Iq_max < 0.1 ? 20 : 1
    for _ in 1:n
        x = b1_step(x, p, u, h / n, T_limit)
    end
    return x
end

b1_reference(p, events, t_end; start = GFM_START, T_limit = 1e-3) = separate_solution(
    (x, u, h) -> b1_steps(x, p, u, h, T_limit),
    (x, u) -> first(b1_outputs(x, p, u)),
    b1_start(p, start)...,
    events,
    t_end;
    # The limits make kinks, which need a shorter step.
    h = 5e-6,
)

b1_event(kind, sys, p; start = GFM_START) =
    input_event(kind, sys, last(b1_start(p, start)); start)

################################### Start and small signals ################################

@testset "REGFM_B1 starts at the closed form, (VdrpFlag, QVFlag) = $flags" for flags in (
    (false, true),
    (false, false),
    (true, true),
)
    VdrpFlag, QVFlag = flags
    sys = b1_case(; VdrpFlag, QVFlag)
    for model in (MassMatrixModel, ResidualModel)
        sim = gfm_simulation(sys; model)
        @test gfm_start_residual(sim) < 1e-9
        start = read_initial_conditions(sim)[GFM]
        @test length(start) == 14
        θ = -angle(1.0 + im * GFM_XG / 2 * GFM_START.I)
        for (state, value) in (
            (:p_oc, 0.6),
            (:q_oc, 0.13741710),
            (:Vt_filt, 1.02),
            (:Id_filt, 0.58823529),
            (:Iq_filt, -0.13472264),
            (:ω_oc, 1.0),
            (:x_E, 1.03514498),
            (:θ_pll, 0.11792015 + θ),
            (:θ_oc, 0.17477715 + θ),
            (:δ_max, 0.10016742),
            (:δ_min, -0.10016742),
        )
            @test start[state] ≈ value atol = 1e-8
        end
        @test all(iszero(start[s]) for s in (:ΔP, :x_D2, :ε_pll))

        references = PSID.get_setpoints(sim)[GFM]
        V_ref = VdrpFlag ? 1.02673613 : (QVFlag ? 1.02687085 : 1.02)
        @test references["P_ref"] ≈ 0.6 atol = 1e-8
        @test references["Q_ref"] ≈ (VdrpFlag || QVFlag ? 0.0 : 0.13741710) atol = 1e-8
        @test references["V_ref"] ≈ V_ref atol = 1e-8
    end
end

@testset "REGFM_B1 eigenvalues" begin
    eigenvalues = small_signal_analysis(gfm_simulation(b1_case()))
    @test eigenvalues.stable
    # Those of the separate equations. The two angle limits rest, and return to rest in 1 ms.
    p = b1_parameters()
    x, u = b1_start(p)
    J = PSID.ForwardDiff.jacobian(x -> b1_derivative(x, p, u), x)
    free = setdiff(1:12, 6)
    expected = [LinearAlgebra.eigvals(J[free, free]); -1000.0; -1000.0]
    @test length(eigenvalues.eigenvalues) == length(expected)
    for value in expected
        @test minimum(abs, eigenvalues.eigenvalues .- value) < 1e-3
    end
end

# Changes of [P, Q, V] for a change of [P_ref, V_ref] at the complex frequency `s`
function b1_transfer(s, p, start = GFM_START)
    lag(T) = 1 / (1 + s * T)
    V0, I0 = start.V, start.I
    E0 = V0 + complex(p.Re, p.XL) * I0
    loop = GFM_W0 * abs(V0) * (p.kpPLL * s + p.kiPLL) / s^2
    pll = loop / (1 + loop)
    # Real and imaginary parts are separate signals here, so a phasor is a pair of them.
    network = map((im * E0, E0 / abs(E0))) do dE
        dI = dE / (complex(p.Re, p.XL) + im * GFM_XG)
        dV = im * GFM_XG * dI
        dS = dV * conj(I0) + V0 * conj(dI)
        dθ = imag(dV / V0)
        dIq = imag(dI * cis(-angle(V0))) - real(I0 * cis(-angle(V0))) * pll * dθ
        return [real(dS), imag(dS), real(dV / V0) * abs(V0), dIq, dθ]
    end
    K = reduce(hcat, network)
    droop = p.FFlag / p.mp * lag(p.Tp)
    swing = 2 * p.H * s + p.D1 + p.D2 * s / (s + p.wD) + (p.wFlag ? 0.0 : droop)
    angle_loop = GFM_W0 / (s * swing)
    voltage_loop = p.kpv + p.kiv / s
    forward = [angle_loop 0.0; 0.0 voltage_loop]
    feedback = zeros(ComplexF64, 2, 5)
    feedback[1, 1] = angle_loop * lag(p.TPf)
    feedback[1, 5] = p.wFlag ? angle_loop * droop * s / GFM_W0 * pll : 0.0
    feedback[2, 2] = p.VdrpFlag ? 0.0 : voltage_loop * p.mq * lag(p.TQf)
    feedback[2, 3] = voltage_loop * lag(p.TVf)
    feedback[2, 4] = p.VdrpFlag ? -voltage_loop * p.mq * lag(p.TIf) : 0.0
    return K[1:3, :] * ((LinearAlgebra.I + feedback * K) \ forward)
end

@testset "REGFM_B1 frequency response is that of Figures 2 to 4, $options" for options in (
    (;),
    (; VdrpFlag = true),
    (; wFlag = true, Tp = 0.05),
    (; FFlag = false, D1 = 20.0),
    (; wFlag = true, VdrpFlag = true, kpv = 0.1, Re = 0.02),
)
    p = b1_parameters(; options...)
    m = linearize(
        gfm_simulation(b1_case(; options...));
        inputs = [ControlInput(GFM, :P_ref), ControlInput(GFM, :V_ref)],
        outputs = [
            ControlOutput(GFM, :P),
            ControlOutput(GFM, :Q),
            ControlOutput("BUS 2", :Vm),
        ],
    )
    frequencies = exp10.(range(-2, 3; length = 60))
    response = frequency_response(m, frequencies)
    for (k, ω) in enumerate(frequencies)
        @test response[:, :, k] ≈ b1_transfer(im * ω, p) atol = 1e-6
    end
end

################################### Separate solution ######################################

const B1_VARIANTS = (
    "example" => (; options = (;)),
    "Q priority and droop with the current" =>
        (; options = (; PQFlag = false, VdrpFlag = true)),
    "droop with the PLL" => (; options = (; wFlag = true, Tp = 0.05, D1 = 5.0)),
    "other base, Re, kpv and QVFlag = 0" =>
        (; options = (; QVFlag = false, kpv = 0.05, Re = 0.02), base_power = 50.0),
    "without droop" => (; options = (; FFlag = false, D1 = 5.0)),
    "charging" => (; options = (; Ke = 0.8), start = gfm_start(-0.6)),
    "not a battery" => (; options = (; ESFlag = false)),
    "PLL freeze in the fault" => (; options = (; VPLLfrz = 0.55)),
)
const B1_KINDS = (
    :pref_up,
    :pref_over,
    :pref_under,
    :vref_up,
    :qref_up,
    :angle_jump,
    :line_trip,
    :fault,
)

@testset "REGFM_B1 matches a separate solution of its equations: $name" for (
    name,
    variant,
) in B1_VARIANTS
    p = b1_parameters(; variant.options...)
    start = get(variant, :start, GFM_START)
    base_power = get(variant, :base_power, 100.0)
    # The example has all the events, and each variant has those that show its flags.
    kinds = name == "example" ? B1_KINDS : (:pref_under, :qref_up, :fault)
    for kind in kinds
        sys = b1_case(;
            base_power,
            parallel = kind == :line_trip,
            start,
            variant.options...,
        )
        perturbations, events = b1_event(kind, sys, p; start)
        if kind == :qref_up
            sim = gfm_simulation(sys, perturbations)
            log =
                read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)
            text = "Device $GFM: the ControlReferenceChange at 0.1 s sets :Q_ref, which has no effect at the start of the simulation."
            # The droop with the current does not use Q_ref.
            @test occursin(text, log) == p.VdrpFlag
        end
        tolerances = (abstol = 1e-11, reltol = 1e-11)
        series = b1_series(run_gfm(sys, perturbations; tspan = (0.0, 1.0), tolerances))
        difference, signal =
            largest_difference(series, b1_reference(p, events, 1.0; start))
        @info "$name, $kind: $signal differs by $difference"
        @test difference < 1e-6
    end
end

# The specification gives no rule for a limit that moves. An immediate stop is the other reading.
# This test looks each 10 ms. It does not see the pulse of 1 to 2 ms where a state meets its limit,
# which is up to 0.004 pu.
@testset "REGFM_B1 is close to a solution with immediate limits: $kind" for kind in (
    :pref_over,
    :angle_jump,
    :fault,
)
    sys, p = b1_case(), b1_parameters()
    perturbations, events = b1_event(kind, sys, p)
    series = b1_series(run_gfm(sys, perturbations; tspan = (0.0, 1.0)))
    outputs = b1_reference(p, events, 1.0; T_limit = 0.0)
    @test first(largest_difference(series, outputs)) < 3e-4
end

# The specification does not say how the PLL behaves with a voltage near `VPLLfrz`, only below it.
@testset "REGFM_B1 holds the angle of the PLL below VPLLfrz, $model" for (model, solver) in
                                                                         GFM_SOLVERS
    # A bus fault of 0.001 pu leaves 0.0015 pu at the current limit.
    fault = BusFault(0.1, 0.25, 102; r = 1e-3)
    angle_change(VPLLfrz) = begin
        res = run_gfm(b1_case(; VPLLfrz), fault; model, solver, tspan = (0.0, 10.0))
        ts, δ_PLL = get_state_series(res, (GFM, :θ_pll))
        test_b1_back_at_start(res)
        in_fault = δ_PLL[0.11 .< ts .< 0.24]
        maximum(in_fault) - minimum(in_fault)
    end
    @test angle_change(0.05) < 1e-9
    @test angle_change(0.0) > 1e-3
end

@testset "The PLL of REGFM_B1 stops and turns where its voltage passes VPLLfrz, $model" for (
    model,
    solver,
) in GFM_SOLVERS
    # The dip takes the voltage to 0.987, and the control then brings it back to 1.
    sys = b1_case(; VPLLfrz = 0.99)
    source = only(get_components(Source, sys))
    dip = SourceBusVoltageChange(0.1, source, :V_ref, 0.9)
    sim = gfm_simulation(sys, dip; model)
    @test execute!(sim, solver; GFM_TOLERANCES..., saveat = 0.001) ==
          PSID.SIMULATION_FINALIZED
    block = only(PSID._get_switched_blocks(sim.inputs))
    @test isnothing(PSID._get_sides(block...))
    changes = PSID._get_side_changes(block...)
    @test last.(changes) == [(false,), (true,), (false,)]
    stop, release = first.(changes[2:3])
    @test stop == 0.1
    ts, V = get_voltage_magnitude_series(read_results(sim), 102)
    k = findfirst(>=(release), ts)
    @test V[k] ≈ 0.99 atol = 1e-5
    θ = gfm_state(read_results(sim), :θ_pll)
    held = θ[stop .< ts .< release]
    @test length(held) > 10
    @test maximum(held) - minimum(held) < 1e-9
end

######################################### Limits ###########################################

# Step a reference by `step` at 0.1 s and back at 20 s. Give the results and the index of the
# release.
function run_b1_limit(signal, step; start = GFM_START, kwargs...)
    sys = b1_case(; start, kwargs...)
    unit = gfm_unit(sys)
    _, u = b1_start(b1_parameters(; kwargs...), start)
    changes = [
        ControlReferenceChange(0.1, unit, signal, u[signal] + step),
        ControlReferenceChange(20.0, unit, signal, u[signal]),
    ]
    res = run_gfm(sys, changes; tspan = (0.0, 40.0))
    return res, findfirst(≈(20.0), first(get_state_series(res, (GFM, :ω_oc))))
end

@testset "REGFM_B1 holds the active current and releases it, PQFlag = $PQFlag, P = $P" for PQFlag in
                                                                                           (
        true,
        false,
    ),
    P in (0.6, -0.6)

    start, Ke = gfm_start(P), 0.8
    res, k = run_b1_limit(:P_ref, sign(P) * 0.5; start, PQFlag, Ke)
    I = b1_current(res, k)
    limit = (PQFlag ? 0.9 : sqrt(1 - imag(I)^2)) * (P > 0 ? 1.0 : Ke)
    @test real(I) ≈ sign(P) * limit atol = 1e-7
    # The droop takes the rest of the power, so the virtual speed is not 1 at rest.
    series = b1_series(res)
    P_ref = sign(P) * 1.1
    @test series.ω[k] - 1.0 ≈ 0.02 * (P_ref - series.P[k]) atol = 1e-7
    if PQFlag && P > 0
        @test series.V[k] ≈ 1.018105 atol = 1e-6
        @test series.P[k] ≈ 0.916295 atol = 1e-6
        @test series.ω[k] ≈ 1.003674 atol = 1e-6
    end
    PQFlag || P < 0 || @test series.I[k] ≈ 1.0 atol = 1e-7
    # The internal voltage turns with the network, not with the virtual speed.
    @test last(get_frequency_series(res, GFM))[k] ≈ 1.0 atol = 1e-8
    @test last(get_frequency_series(res, 102))[k] ≈ 1.0 atol = 1e-8
    test_b1_back_at_start(res)
end

@testset "REGFM_B1 holds the reactive current and releases it, PQFlag = $PQFlag, $step" for PQFlag in
                                                                                            (
        true,
        false,
    ),
    step in (0.4, -0.4)

    res, k = run_b1_limit(:V_ref, step; PQFlag)
    I = b1_current(res, k)
    limit = PQFlag ? sqrt(1 - real(I)^2) : 0.9
    # A negative reactive current is reactive power into the network.
    @test imag(I) ≈ -sign(step) * limit atol = 1e-7
    # With reactive priority, the active current gets the rest.
    series = b1_series(res)
    @test (PQFlag ? series.P[k] : series.I[k]) ≈ (PQFlag ? 0.6 : 1.0) atol = 1e-7
    test_b1_back_at_start(res)
end

@testset "REGFM_B1 without storage does not take power" begin
    res, k = run_b1_limit(:P_ref, -1.0; ESFlag = false)
    @test b1_series(res).P[k] ≈ 0.0 atol = 1e-8
    @test minimum(b1_angle(res)) > -1e-2
    test_b1_back_at_start(res)
end

@testset "REGFM_B1 holds the virtual speed at its limit" begin
    # Without droop and damping, a power that the current limit cuts drives the speed up.
    res, k = run_b1_limit(:P_ref, 0.5; FFlag = false)
    ω = b1_series(res).ω
    @test ω[k] ≈ 1.05 atol = 1e-8
    @test maximum(ω) < 1.05 + 1e-8
end

@testset "REGFM_B1 takes the special values of its limits" begin
    p = b1_parameters(; ImaxSS = 0.0, kf = 0.0, ImaxF = 0.0)
    sys = b1_case(; ImaxSS = 0.0, kf = 0.0, ImaxF = 0.0)
    unit = gfm_unit(sys)
    @test_logs (:warn, r"DynamicInverter generator-102-1 has `kf = 0`") PSID.is_valid(unit)
    # The limit is 1 / XL = 10, so nothing holds the power.
    control = PSY.get_inner_control(unit)
    @test _steady_current_limit(control, 0.1) == 10.0
    @test _current_limits(control, 0.1, 6.0, 0.0) == (10.0, 8.0)
    @test _max_angle(control, 0.1) ≈ π / 2
    perturbations, _ = b1_event(:pref_over, sys, p)
    series = b1_series(run_gfm(sys, perturbations; tspan = (0.0, 20.0)))
    @test last(series.P) ≈ 1.1 atol = 1e-7
    @test last(series.ω) ≈ 1.0 atol = 1e-8
end

@testset "REGFM_B1 limits the current in a fault, PQFlag = $PQFlag, P = $P" for PQFlag in
                                                                                (
        true,
        false,
    ),
    P in (0.6, -0.6)

    start = gfm_start(P)
    unlimited = abs(start.V + 0.1im * start.I - 0.2) / (0.1 + GFM_XG)
    @test unlimited > 2.5
    for (ImaxF, ImaxSS, peak) in ((1.5, 1.0, 1.5), (0.0, 0.0, unlimited))
        options = (; PQFlag, ImaxF, ImaxSS)
        sys = b1_case(; start, options...)
        fault, _ = b1_event(:fault, sys, b1_parameters(; options...); start)
        res = run_gfm(sys, fault; tspan = (0.0, 20.0))
        ts, I_R = get_real_current_series(res, GFM; unique_timestamps = false)
        I_I = last(get_imaginary_current_series(res, GFM; unique_timestamps = false))
        # The second point at 0.1 s is the start of the fault.
        I = hypot.(I_R, I_I)
        @test I[findlast(≈(0.1), ts)] ≈ peak atol = 1e-6
        iszero(ImaxF) || @test maximum(I) ≈ ImaxF atol = 1e-9
        test_b1_back_at_start(res)
    end
end

@testset "REGFM_B1 holds the current in a long fault, PQFlag = $PQFlag" for PQFlag in (
    true,
    false,
)
    sys = b1_case(; PQFlag)
    source = get_component(Source, sys, "InfBus")
    fault = [
        SourceBusVoltageChange(0.1, source, :V_ref, 0.5),
        SourceBusVoltageChange(20.0, source, :V_ref, 1.0),
    ]
    res = run_gfm(sys, fault; tspan = (0.0, 40.0))
    k = findfirst(≈(20.0), first(get_state_series(res, (GFM, :ω_oc))))
    I, series = b1_current(res, k), b1_series(res)
    @test abs(I) ≈ 1.0 atol = 1e-7
    # At low voltage, the largest angle of equation (12) limits the active current to
    # `E * ImaxSS`, which is less than `kf * ImaxSS`.
    @test (PQFlag ? real(I) : -imag(I)) ≈ (PQFlag ? series.E[k] : 0.9) atol = 1e-7
    PQFlag && @test b1_angle(res)[k] ≈ asin(0.1) atol = 1e-7
    test_b1_back_at_start(res)
end

@testset "The current limit of REGFM_B1 is smooth" begin
    test_smooth_current_limit(gfm_unit(b1_case()))
    test_jacobians_in_the_band(b1_case())
    test_start_at_the_smooth_limit(ImaxF -> b1_case(; ImaxSS = 0.0, ImaxF))
    cases = ((1.2, 1.4), (1.2, 1.6), (1.2, 1.8), (1.5, 1.6), (1.5, 1.8))
    test_current_leaves_the_limit(add_b1!, cases)
end

######################################### Battery ##########################################

@testset "A battery with REGFM_B1 starts at P = $P" for P in (-0.6, 0.0, 0.6)
    start = gfm_start(P)
    sys = b1_case(; start)
    x, _ = b1_start(b1_parameters(), start)
    θ = -angle(1.0 + im * GFM_XG / 2 * start.I)
    for (model, solver) in GFM_SOLVERS
        sim = gfm_simulation(sys; model)
        states = read_initial_conditions(sim)[GFM]
        @test states[:Id_filt] ≈ x[2] atol = 1e-8
        @test states[:θ_oc] - states[:θ_pll] ≈ x[9] atol = 1e-8
        @test states[:θ_pll] ≈ x[12] + θ atol = 1e-8
        @test is_stable(small_signal_analysis(sim))
        series = b1_series(run_gfm(sys; model, solver, tspan = (0.0, 1.0)))
        @test maximum(abs, series.P .- P) < 1e-8
    end
end

@testset "REGFM_B1 rejects a start outside its limits: $text" for (text, P, options) in (
    ("active current", 0.6, (; ImaxSS = 0.65)),
    ("active current", -0.6, (; Ke = 0.5)),
    ("angle ahead of the PLL", -0.6, (; ESFlag = false)),
    ("internal voltage", 0.6, (; PQFlag = false, ImaxSS = 0.7, kf = 0.15)),
    ("current", 0.6, (; ImaxSS = 0.0, ImaxF = 0.6)),
)
    sys = b1_case(; start = gfm_start(P), options...)
    @test_throws "DynamicInverter generator-102-1 starts with $text" gfm_device_start(sys)
end

@testset "REGFM_B1 starts on its limit" begin
    # Id = 0.9 at P = 0.9 * 1.02, and all the reactive current that the limit allows
    Q = 0.13741710
    for options in (
        (; kf = 0.6 / 1.02),
        (; ImaxF = 0.0),
        (; PQFlag = false, ImaxSS = abs(GFM_START.I)),
    )
        sys = b1_case(; options...)
        @test length(gfm_device_start(sys)) == 14
        series = b1_series(run_gfm(sys; tspan = (0.0, 5.0)))
        @test maximum(abs, series.P .- 0.6) < 1e-6
        @test maximum(abs, series.Q .- Q) < 1e-6
    end
end

@testset "REGFM_B1 rejects parameters without a meaning" for (text, options) in (
    ("needs a source impedance above zero", (; XL = 0.0)),
    ("`lf` above zero", (; Re = 0.1, XL = 0.0)),
    ("`H` above zero", (; H = 0.0)),
    ("`mp` above zero", (; mp = 0.0)),
    ("up to `1 / lf`", (; XL = 0.4, ImaxSS = 3.0, ImaxF = 4.0)),
    ("up to `ImaxF`", (; ImaxSS = 1.6)),
    ("`kf` between 0 and 1", (; kf = -0.1)),
    ("`kf` between 0 and 1", (; kf = 1.5)),
    ("`Ke` between", (; Ke = -1.0)),
    ("`kiv` above zero", (; kiv = 0.0)),
    ("`kp_pll` above zero", (; kpPLL = 0.0)),
    ("`kI` above zero", (; kI = 0.0)),
    ("`wD` of zero or more", (; wD = -1.0)),
    ("`dw_lim` below and above zero", (; dw_lim = (min = 0.0, max = 0.05))),
    ("`dw_lim` below and above zero", (; dwPLL_lim = (min = -0.05, max = 0.0))),
)
    # PowerSystems rejects some of these values when the unit goes into the System.
    generator = only(get_components(ThermalStandard, b1_case()))
    @test_throws text PSID.is_valid(b1_for(generator; options...))
end

# The other unit is the infinite source.
@testset "The angle limit uses the internal voltage of REGFM_B1, $model" for (
    model,
    solver,
) in
                                                                             GFM_SOLVERS
    function run(; kwargs...)
        sys = b1_case()
        step = ControlReferenceChange(0.5, gfm_unit(sys), :P_ref, 0.8)
        sim = gfm_simulation(sys, step; model)
        @test execute!(sim, solver; GFM_TOLERANCES..., kwargs...) ==
              PSID.SIMULATION_FINALIZED
        return read_results(sim)
    end
    res = run()
    V, θ = last(get_voltage_magnitude_series(res, 102)),
    last(get_voltage_angle_series(res, 102))
    I =
        complex.(
            last(get_real_current_series(res, GFM)),
            last(get_imaginary_current_series(res, GFM)),
        )
    source = get_component(Source, PSID.get_system(res), "InfBus")
    # The unit has a reactance of 0.1 pu and no resistance.
    angles = angle.(V .* cis.(θ) .+ 0.1im .* I) .- PSY.get_internal_angle(source)
    @test maximum(angles) > 1.2 * first(angles)
    lost = get_loss_of_synchronism(run(; angle_limit = 0.99 * maximum(angles)))
    @test GFM in lost.units
    @test isnothing(
        get_loss_of_synchronism(run(; angle_limit = 1.01 * maximum(angles))),
    )
end

function has_b1_warning(unit, text)
    logger = Test.TestLogger()
    Logging.with_logger(() -> PSID.is_valid(unit), logger)
    message = "DynamicInverter generator-102-1 has $text"
    return any(startswith(log.message, message) for log in logger.logs)
end

@testset "REGFM_B1 uses a delay of at least 1 ms in its limits" begin
    for name in (:TIf, :TVf), (T, is_changed) in ((0.0, true), (5e-4, true), (1e-3, false))
        unit = gfm_unit(b1_case(; name => T))
        text = "`$name = $T`, and the simulation uses 0.001 s"
        @test has_b1_warning(unit, text) == is_changed
        @test getproperty(PSY.get_inner_control(unit), name) == T
    end
    for (model, solver) in GFM_SOLVERS
        a, b = map((0.0, 1e-3)) do T
            fault = BusFault(0.1, 0.6, 102; r = 0.3)
            sys = b1_case(; TIf = T, TVf = T)
            return b1_series(run_gfm(sys, fault; model, solver, tspan = (0.0, 20.0)))
        end
        @test all(a[s] == b[s] for s in (:P, :Q, :V, :E, :I, :ω))
        @test last(a.P) ≈ 0.6 atol = 1e-7
    end
end

################################ Island and other systems ##################################

function b1_island_step(sys, active_power; kwargs...)
    load = only(get_components(StandardLoad, sys))
    step = LoadChange(0.1, load, :P_ref_impedance, active_power)
    return run_gfm(sys, step; tspan = (0.0, 30.0), kwargs...)
end

b1_island_series(res) = b1_series(res, GFM_1; bus = 101), b1_series(res, GFM; bus = 102)

@testset "REGFM_B1 warns about a permanent damping" begin
    for (D2, wD, is_permanent) in
        ((100.0, 0.0, true), (0.0, 0.0, false), (100.0, 1.0, false))
        @test has_b1_warning(gfm_unit(b1_case(; D2, wD)), "`wD = 0`") == is_permanent
    end
    # In steady state, the droop and the damping act together: ΔP = -(1 / mp + D2) Δω.
    unit!(sys, generator; kwargs...) = add_b1!(sys, generator; kwargs..., wD = 0.0)
    res = b1_island_step(island_case(unit!), 2.1)
    for unit in b1_island_series(res)
        ΔP, Δω = last(unit.P) - first(unit.P), last(unit.ω) - 1.0
        @test ΔP > 0.05
        @test Δω / ΔP ≈ -1 / (1 / 0.02 + 100.0) atol = 1e-6
    end
end

@testset "REGFM_B1 starts at rest without initialization, QVFlag = $QVFlag" for QVFlag in
                                                                                (
    true,
    false,
)
    test_rest_without_initialization(b1_case(; QVFlag))
end

# The state and its limit move together, so their derivatives add up to one. With one derivative
# at a time, each is alone in its chunk.
@testset "A controller at its limit keeps the derivatives of its state and of its limit" begin
    derivative(f) = PSID.ForwardDiff.derivative(f, 1.0)
    pi_block(x, y_min, y_max) = first(_limited_pi(zero(x), x, 0.0, 5.0, y_min, y_max))
    by_state =
        derivative(x -> pi_block(x, 0.0, 1.0)), derivative(x -> pi_block(x, 1.0, 2.0))
    by_limit =
        derivative(y -> pi_block(one(y), 0.0, y)), derivative(y -> pi_block(one(y), y, 2.0))
    @test all(by_state .+ by_limit .== 1.0)
end

@testset "REGFM_B1 stays at the power flow" begin
    for res in (run_gfm(b1_case()), run_gfm(island_case(add_b1!)))
        solution = PSID.get_solution(res)
        @test maximum(maximum(abs, u .- first(solution.u)) for u in solution.u) < 1e-8
    end
end

@testset "Two REGFM_B1 share a load step by their droops, $model" for (model, solver) in
                                                                      GFM_SOLVERS
    res = b1_island_step(island_case(add_b1!), 2.1; model, solver)
    one, two = b1_island_series(res)
    ΔP_1, ΔP_2 = last(one.P) - first(one.P), last(two.P) - first(two.P)
    Δω = last(one.ω) - 1.0
    @test ΔP_2 > 0.05
    @test last(two.ω) ≈ last(one.ω) atol = 1e-8
    @test last(last(get_frequency_series(res, 103))) ≈ last(one.ω) atol = 1e-8
    @test Δω / ΔP_1 ≈ -0.02 atol = 1e-6
    @test Δω / ΔP_2 ≈ -0.02 atol = 1e-6
    for (unit, mq) in ((one, 0.05), (two, 0.1))
        slope = (last(unit.V) - first(unit.V)) / (last(unit.Q) - first(unit.Q))
        @test slope ≈ -mq atol = 1e-6
    end

    # Without a limit, the center of inertia has the virtual speeds, with 200 MVA and 100 MVA.
    @test last(get_coi_frequency_series(res)) ≈ (2 * one.ω + two.ω) / 3 atol =
        1e-10
end

# At its limit, the virtual speed of the reference unit is not that of the network.
@testset "REGFM_B1 at its limit gives the same results in each frame, wFlag = $wFlag" for wFlag in
                                                                                          (
    false,
    true,
)

    # The active current of the reference unit starts at 0.499 pu.
    add_unit!(sys, generator; kwargs...) = add_b1!(
        sys,
        generator;
        kwargs...,
        wFlag,
        kf = get_name(generator) == GFM_1 ? 0.52 : 0.9,
    )
    references = (ReferenceBus(), ConstantFrequency(), CenterOfInertia())
    frames = map(references) do frequency_reference
        b1_island_step(island_case(add_unit!), 1.9; frequency_reference)
    end
    res = first(frames)
    @test last(gfm_state(res, :Id_filt, GFM_1)) ≈ 0.52 atol = 1e-7
    ω = last(get_frequency_series(res, GFM_1))
    @test last(gfm_state(res, :ω_oc, GFM_1)) - last(ω) > 1e-4
    runs = map(b1_island_series, frames)
    for other in runs[2:end], (a, b) in zip(first(runs), other),
        s in (:P, :Q, :V, :E, :I, :ω)

        @test maximum(abs, a[s] .- b[s]) < 1e-6
    end
    # The frame has the speed of the integrators of the PLLs, which is that of the network at rest.
    x_1, x_2 = map(name -> gfm_state(last(frames), :ε_pll, name), (GFM_1, GFM))
    ω_sys = last(get_state_series(last(frames), ("CenterOfInertia", :ω)))
    @test ω_sys ≈ 1.0 .+ (2 * x_1 + x_2) / 3 atol = 1e-10
    @test last(ω_sys) ≈ last(ω) atol = 1e-7
    # The center of inertia has the speeds of the internal voltages, with 200 MVA and 100 MVA.
    for res in frames
        ω_1, ω_2 = map(name -> last(get_frequency_series(res, name)), (GFM_1, GFM))
        ω_coi = last(get_coi_frequency_series(res))
        @test ω_coi ≈ (2 * ω_1 + ω_2) / 3 atol = 1e-10
        @test last(ω_coi) ≈ last(last(get_frequency_series(res, 103))) atol = 1e-7
    end
    for name in (GFM_1, GFM, 103)
        a, others... = map(res -> last(get_frequency_series(res, name)), frames)
        @test all(b -> maximum(abs, a .- b) < 1e-6, others)
    end
end

@testset "The sparse Jacobian of two REGFM_B1 with the center of inertia, $model" for (
    model,
    _,
) in GFM_SOLVERS
    sim = Simulation(
        model,
        island_case(add_b1!),
        mktempdir(),
        (0.0, 1.0);
        console_level = Logging.Error,
        sparse_jacobian = true,
        frequency_reference = CenterOfInertia(),
    )
    @test length(PSID.get_inertia_center(sim.inputs).speeds) == 2
    test_jacobians(sim)
end

@testset "A fault takes two REGFM_B1 to their current limit" begin
    sys = island_case(add_b1!)
    fault = BusFault(0.1, 0.25, 103; r = 1e-3)
    units = ((GFM_1, 101), (GFM, 102))
    runs = map(GFM_SOLVERS) do (model, solver)
        res = run_gfm(sys, fault; model, solver, tspan = (0.0, 20.0))
        for (name, bus) in units
            I_R = last(get_real_current_series(res, name; unique_timestamps = false))
            I_I =
                last(get_imaginary_current_series(res, name; unique_timestamps = false))
            ratio = 100.0 / get_base_power(gfm_unit(sys, name))
            @test maximum(hypot.(I_R, I_I)) * ratio ≈ 1.5 atol = 1e-6
            test_b1_back_at_start(res, name; bus)
        end
        return b1_island_series(res)
    end
    for (a, b) in zip(runs...), s in (:P, :Q, :V, :E, :I, :ω)
        @test maximum(abs, a[s] .- b[s]) < 1e-6
    end
end

@testset "REGFM_B1 runs a fault with the default options of $solver" for (model, solver) in
                                                                         GFM_SOLVERS
    one = b1_case()
    fault, _ = b1_event(:fault, one, b1_parameters())
    for (sys, event) in
        ((one, fault), (island_case(add_b1!), BusFault(0.1, 0.25, 103; r = 1e-3)))
        res = run_gfm(sys, event; model, solver, tolerances = (;))
        P = last(get_activepower_series(res, GFM))
        @test last(P) ≈ first(P) atol = 1e-2
    end
end

@testset "REGFM_B1 with a ResidualModel and IDA, $linear_solver: $kind" for linear_solver in
                                                                            (
        :Dense,
        :KLU,
    ),
    kind in (:pref_over, :angle_jump, :fault)

    sys = b1_case()
    p = b1_parameters()
    perturbations, events = b1_event(kind, sys, p)
    solver = IDA(; linear_solver)
    options = (; model = ResidualModel, solver, tspan = (0.0, 2.0))
    series = b1_series(run_gfm(sys, perturbations; options...))
    @test first(largest_difference(series, b1_reference(p, events, 2.0))) < 1e-6
end

# A unit at its lower limit has entries in the Jacobian that it does not have at the start.
@testset "IDA with KLU runs two REGFM_B1, the second at its lower limit" begin
    runs = map((:Dense, :KLU)) do linear_solver
        sys = island_case(add_b1!)
        load = only(get_components(StandardLoad, sys))
        events = [
            LoadChange(0.1, load, :P_ref_impedance, 0.05),
            ControlReferenceChange(0.5, gfm_unit(sys), :P_ref, -2.5),
        ]
        solver = IDA(; linear_solver)
        return run_gfm(sys, events; model = ResidualModel, solver, tspan = (0.0, 2.0))
    end
    lower = gfm_state(first(runs), :δ_min, GFM)
    @test last(lower) > -asin(0.1) + 1e-3
    @test last(b1_angle(first(runs))) ≈ last(lower) atol = 1e-8
    for (a, b) in zip(map(b1_island_series, runs)...), s in (:P, :Q, :V, :E, :I, :ω)
        @test maximum(abs, a[s] .- b[s]) < 1e-6
    end
end

@testset "REGFM_B1 sets the frequency of its bus, $name" for (name, build, step, from) in (
    ("next to a source", b1_case, 0.1, 0.0),
    # The formula has no term for the change of the internal voltage at the start of the limit.
    ("at the current limit", b1_case, 0.5, 0.5),
    ("in an island", () -> island_case(add_b1!), 0.1, 0.0),
)
    sys = build()
    change = ControlReferenceChange(0.1, gfm_unit(sys), :P_ref, 0.6 + step)
    # In this frame, an angle at constant speed is that of the rated frequency.
    frequency_reference = ConstantFrequency()
    sim = gfm_simulation(sys, change; tspan = (0.0, 2.0), frequency_reference)
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    res = read_results(sim)
    ts, h = collect(0.11:0.01:1.99), 1e-5
    slope(θ) = 1.0 .+ (θ(ts .+ h) .- θ(ts .- h)) ./ (2h * GFM_W0)
    state(s, t) = last(get_state_series(res, (GFM, s); dt = t))
    δ(t) = state(:θ_oc, t) .- state(:θ_pll, t)
    limited(t) = clamp.(δ(t), state(:δ_min, t), state(:δ_max, t))
    ω_unit = slope(t -> state(:θ_pll, t) .+ limited(t))
    @test maximum(abs, last(get_frequency_series(res, GFM; dt = ts)) .- ω_unit) < 1e-5
    ω_angle = slope(t -> last(get_voltage_angle_series(res, 102; dt = t)))
    ω = last(get_frequency_series(res, 102; dt = ts))
    @test maximum(abs, ω_angle .- 1.0) > 1e-4
    @test maximum(abs, (ω .- ω_angle)[ts .> from]) < 0.1 * maximum(abs, ω_angle .- 1.0)
end

@testset "REGFM_B1 output series after a trip and with an InputSignal" begin
    sys = b1_case()
    series = gfm_series(run_gfm(sys, GeneratorTrip(0.1, gfm_unit(sys)); tspan = (0.0, 0.5)))
    k = findfirst(≈(0.1), series.ts)
    @test all(iszero, series.I[(k + 1):end])
    @test all(series.I[1:k] .> 0.6)
    @test last(series.V) ≈ 1.0 atol = 1e-6

    for signal in (:V_ref, :P_ref, :Q_ref, :ω_ref)
        sys = b1_case()
        value = signal == :ω_ref ? 1.0 : last(b1_start(b1_parameters()))[signal]
        step = ControlReferenceChange(0.1, gfm_unit(sys), signal, value + 1e-3)
        input = InputSignal(ControlInput(GFM, signal), t -> t < 0.1 ? 0.0 : 1e-3, [0.1])
        a, b = map(x -> b1_series(run_gfm(sys, x; tspan = (0.0, 0.5))), (step, input))
        @test maximum(abs, a.P .- a.P[1]) + maximum(abs, a.V .- a.V[1]) > 1e-5
        for s in (:P, :Q, :V, :E, :I, :ω)
            @test maximum(abs, a[s] .- b[s]) < 1e-8
        end
    end
end

########################## Its swing equation with a detailed inverter ##########################

function detailed_swing(; kwargs...)
    controls = b1_controls(b1_parameters(; QVFlag = false, kwargs...))
    return NamedTuple{(:active_power_control, :reactive_power_control)}(controls)
end

# The swing equation of `VirtualInertia` measures the power without a filter.
function detailed_inertia()
    inertia = outer_control_nopll()
    active, reactive = inertia.active_power_control, inertia.reactive_power_control
    return detailed_swing(;
        FFlag = false,
        H = PSY.get_Ta(active) / 2,
        D1 = PSY.get_k_frequency(active),
        D2 = 0.0,
        TPf = 0.0,
        TQf = 1 / (2π * PSY.get_reactive_power_filter_frequency(reactive)),
        mq = PSY.get_kq(reactive),
        dw_lim = (min = -1.0, max = 1.0),
    )
end

@testset "The swing equation of REGFM_B1 without its droop is VirtualInertia, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in GFM_SOLVERS
    outers = (outer_control_nopll(), detailed_inertia())
    sims = map(outer -> gfm_simulation(detailed_case(outer); model), outers)
    eigenvalues = map(sim -> get_eigenvalues(small_signal_analysis(sim)), sims)
    for value in eigenvalues[1]
        @test minimum(abs, eigenvalues[2] .- value) < 1e-6 * max(1.0, abs(value))
    end
    for signal in (:P_ref, :V_ref, :Q_ref)
        a, b = map(outers) do outer
            sys = detailed_case(outer)
            value = PSID.get_setpoints(gfm_simulation(sys))[GFM][string(signal)]
            step = ControlReferenceChange(0.1, gfm_unit(sys), signal, value + 0.05)
            return detailed_series(run_gfm(sys, step; model, solver, tspan = (0.0, 1.0)))
        end
        for s in keys(a)
            @test maximum(abs, a[s] .- b[s]) < 1e-6
        end
        @test maximum(abs, a.V .- first(a.V)) > 1e-4
    end
end

@testset "The droop of REGFM_B1 in a detailed inverter, wFlag = $wFlag, $(nameof(typeof(estimator)))" for (
    wFlag,
    estimator,
) in (
    (false, no_pll()),
    (true, pll()),
    (true, b1_pll(b1_parameters())),
)
    mp = b1_parameters().mp
    sys = detailed_case(detailed_swing(; wFlag); estimator)
    sim = gfm_simulation(sys)
    @test gfm_start_residual(sim) < 1e-8
    @test is_stable(small_signal_analysis(sim))
    P0 = PSID.get_setpoints(sim)[GFM]["P_ref"]
    # At rest the droop gives (ω_ref - 1) / mp.
    change = ControlReferenceChange(0.1, gfm_unit(sys), :ω_ref, 1.0 + 0.1 * mp)
    res = run_gfm(sys, change; tspan = (0.0, 20.0))
    @test last(gfm_state(res, :p_oc)) ≈ P0 + 0.1 atol = 1e-6
    @test last(detailed_series(res).ω) ≈ 1.0 atol = 1e-8
end

@testset "REGFM_B1 limits the virtual speed of a detailed inverter" begin
    limit = 0.002
    outer = detailed_swing(; dw_lim = (min = -limit, max = limit))
    sys = detailed_case(outer)
    P0 = PSID.get_setpoints(gfm_simulation(sys))[GFM]["P_ref"]
    for (step, bound) in ((0.4, maximum), (-0.4, minimum))
        change = ControlReferenceChange(0.1, gfm_unit(sys), :P_ref, P0 + step)
        ω = gfm_state(run_gfm(sys, change; tspan = (0.0, 20.0)), :ω_oc)
        @test bound(ω) ≈ 1.0 + sign(step) * limit atol = 1e-6
        @test last(ω) ≈ 1.0 atol = 1e-8
    end
end

@testset "The parts of REGFM_B1 reject other parts" begin
    p = b1_parameters()
    parts = b1_controls(p)
    build(; kwargs...) = PSID.is_valid(
        DynamicInverter(;
            name = GFM,
            frequency_ref = 60.0,
            parts...,
            converter = GridFormingConverter(; ImaxF = 1.5),
            dc_source = dc_source_lv(),
            reference_frame_rotation = b1_pll(p),
            filter = RLFilter(; rf = 0.0, lf = 0.1),
            kwargs...,
        ),
    )
    @test isnothing(build())
    droop = outer_control_droop()
    a1 = gfm_controls(gfm_parameters())
    detailed = (;
        inner_control = inner_control(),
        converter = converter_high_power(),
        filter = filt(),
    )
    @test isnothing(build(; detailed...))
    for (text, options) in (
        ("does not work with", (; active_power_control = first(droop))),
        ("does not work with", (; reactive_power_control = last(droop))),
        ("does not work with", (; active_power_control = a1.active_power_control)),
        ("does not give the references", droop),
        ("does not give the references", (; inner_control = a1.inner_control)),
        ("does not give the references", (; inner_control = current_mode_inner())),
        ("does not take the commands", (; inner_control = inner_control())),
        ("does not take the commands", (; converter = converter_high_power())),
        ("needs an RLFilter", (; filter = filt())),
        ("needs a LimitedPLL", (; reference_frame_rotation = pll())),
        (
            "a phase-locked loop with `wFlag = true`",
            (;
                detailed...,
                detailed_swing(; wFlag = true)...,
                reference_frame_rotation = no_pll(),
            ),
        ),
        (
            "with `VdrpFlag = true`",
            (; detailed..., detailed_swing(; VdrpFlag = true)...),
        ),
    )
        @test_throws text build(; options...)
    end
end
