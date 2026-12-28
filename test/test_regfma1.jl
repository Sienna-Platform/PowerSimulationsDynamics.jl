"""
Test REGFM_A1, the grid-forming inverter with droop control.

The expected values come from the specification PNNL-35110: closed forms, its transfer
functions written by hand, and a separate solution of its equations against an infinite bus.
"""

include(joinpath(TEST_FILES_DIR, "utils", "regfma1_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "network_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "gfm_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils", "jacobian_cases.jl"))

add_gfm!(sys, generator; kwargs...) =
    add_component!(sys, gfm_for(generator; kwargs...), generator)

function infinite_bus_case(;
    base_power = 100.0,
    parallel = false,
    start = GFM_START,
    kwargs...,
)
    add_unit!(sys, generator) = add_gfm!(sys, generator; kwargs...)
    return infinite_bus_case(add_unit!; base_power, parallel, start)
end

######################### Separate solution of the specification ###########################

function reference_outputs(x, p, u)
    Pinv, Qinv, Vinv, δ, xPmax, xPmin, xQmax, xQmin, xE = x
    ω =
        1.0 +
        p.mp * (u.P_ref - Pinv) +
        min(p.kppmax * (p.P_lim.max - Pinv) + xPmax, 0.0) +
        max(p.kppmax * (p.P_lim.min - Pinv) + xPmin, 0.0)
    V_cmd =
        u.V_ref +
        p.mq * (u.Q_ref - Qinv) +
        min(p.kpqmax * (p.Q_lim.max - Qinv) + xQmax, 0.0) +
        max(p.kpqmax * (p.Q_lim.min - Qinv) + xQmin, 0.0)
    E = clamp(p.VFlag ? p.kpv * (V_cmd - Vinv) + xE : V_cmd, p.E_lim.min, p.E_lim.max)
    I = reference_current(p, E * cis(δ) - u.Vg, u.Xg)
    V = u.Vg + im * u.Xg * I
    S = V * conj(I)
    outputs = (
        P = real(S),
        Q = imag(S),
        V = abs(V),
        E = abs(V + complex(p.Re, p.XL) * I),
        I = abs(I),
        ω = ω,
    )
    return outputs, V_cmd
end

function reference_derivative(x, p, u)
    y, V_cmd = reference_outputs(x, p, u)
    return [
        (y.P - x[1]) / p.TPf,
        (y.Q - x[2]) / p.TQf,
        (y.V - x[3]) / p.TVf,
        GFM_W0 * (y.ω - 1.0),
        p.kipmax * (p.P_lim.max - x[1]),
        p.kipmax * (p.P_lim.min - x[1]),
        p.kiqmax * (p.Q_lim.max - x[2]),
        p.kiqmax * (p.Q_lim.min - x[2]),
        p.VFlag ? p.kiv * (V_cmd - x[3]) : 0.0,
    ]
end

# Each integrator stops at its limit after a step.
function reference_step(x, p, u, h)
    x_new = runge_kutta_step(x -> reference_derivative(x, p, u), x, h)
    x_new[5] = min(x_new[5], 0.0)
    x_new[6] = max(x_new[6], 0.0)
    x_new[7] = min(x_new[7], 0.0)
    x_new[8] = max(x_new[8], 0.0)
    x_new[9] = clamp(x_new[9], p.E_lim.min, p.E_lim.max)
    return x_new
end

function reference_start(p, start = GFM_START)
    E0 = start.V + complex(p.Re, p.XL) * start.I
    V_control = p.VFlag ? abs(start.V) : abs(E0)
    Q_ref = p.QVFlag ? 0.0 : start.Q
    u = (
        P_ref = start.P,
        V_ref = V_control + p.mq * (start.Q - Q_ref),
        Q_ref = Q_ref,
        Vg = complex(1.0),
        Xg = GFM_XG,
    )
    x = [start.P, start.Q, abs(start.V), angle(E0), 0.0, 0.0, 0.0, 0.0, abs(E0)]
    return x, u
end

reference_series(p, events, t_end; start = GFM_START) = separate_solution(
    (x, u, h) -> reference_step(x, p, u, h),
    (x, u) -> first(reference_outputs(x, p, u)),
    reference_start(p, start)...,
    events,
    t_end,
)

gfm_event(kind, sys, p; start = GFM_START) =
    input_event(kind, sys, last(reference_start(p, start)); start)

######################################### Tests ############################################

@testset "REGFM_A1 starts at the closed form, (VFlag, QVFlag) = $flags" for flags in (
    (true, true),
    (true, false),
    (false, true),
    (false, false),
)
    VFlag, QVFlag = flags
    sys = infinite_bus_case(; VFlag, QVFlag)
    for model in (MassMatrixModel, ResidualModel)
        sim = gfm_simulation(sys; model)
        @test gfm_start_residual(sim) < 1e-9
        start = read_initial_conditions(sim)[GFM]
        @test length(start) == (VFlag ? 9 : 8)
        @test start[:p_oc] ≈ 0.6 atol = 1e-8
        @test start[:q_oc] ≈ 0.13741710 atol = 1e-8
        @test all(iszero(start[s]) for s in (:x_Pmax, :x_Pmin, :x_Qmax, :x_Qmin))
        θ = -angle(1.0 + im * GFM_XG / 2 * GFM_START.I)
        @test start[:θ_oc] - θ ≈ 0.20254221 atol = 1e-8
        VFlag && @test start[:x_E] ≈ 1.04394395 atol = 1e-8

        references = PSID.get_setpoints(sim)[GFM]
        V_ref = VFlag ? 1.02687085 : 1.05081481
        @test references["P_ref"] ≈ 0.6 atol = 1e-8
        @test references["Q_ref"] ≈ (QVFlag ? 0.0 : 0.13741710) atol = 1e-8
        @test references["V_ref"] ≈ (QVFlag ? V_ref : V_ref - 0.05 * 0.13741710) atol = 1e-8

        # The four limit controllers rest at zero, and -1000 is their approach to it.
        eigenvalues = small_signal_analysis(sim)
        @test eigenvalues.stable
        expected = if VFlag
            [-100.0, -95.49118, -87.51359, -12.48641, -4.50882]
        else
            [-115.01205, -100.0, -87.44199, -12.59084]
        end
        @test sort(real.(eigenvalues.eigenvalues)) ≈ [fill(-1000.0, 4); expected] atol =
            2e-4
    end
end

@testset "REGFM_A1 eigenvalues are the roots of the droop loop" begin
    # Without the Q-V droop, E is constant: TPf s^2 + s + w0 mp Ks = 0
    E0 = abs(GFM_START.V + 0.15im * GFM_START.I)
    δ = angle(GFM_START.V + 0.15im * GFM_START.I)
    k = GFM_W0 * 0.01 * E0 * cos(δ) / (0.15 + GFM_XG)
    for (TPf, expected) in (
        (0.01, [(-1 - sqrt(1 - 0.04 * k)) / 0.02, (-1 + sqrt(1 - 0.04 * k)) / 0.02]),
        (0.0, [-k]),
    )
        sim = gfm_simulation(infinite_bus_case(; VFlag = false, mq = 0.0, TPf))
        eigenvalues = get_eigenvalues(small_signal_analysis(sim))
        for value in expected
            @test minimum(abs, eigenvalues .- value) < 1e-5
        end
    end
end

@testset "REGFM_A1 frequency response is the one of Figure 3, VFlag = $VFlag" for VFlag in (
    true,
    false,
)
    p = gfm_parameters(; VFlag, kpv = 0.005)
    sys = infinite_bus_case(; VFlag, kpv = 0.005)
    m = linearize(
        gfm_simulation(sys);
        inputs = [ControlInput(GFM, :P_ref), ControlInput(GFM, :V_ref)],
        outputs = [
            ControlOutput(GFM, :P),
            ControlOutput(GFM, :Q),
            ControlOutput("BUS 2", :Vm),
        ],
    )
    frequencies = exp10.(range(-2, 3; length = 60))
    response = frequency_response(m, frequencies)

    # Changes of P, Q and V for a change of the angle and the magnitude of the source
    E = GFM_START.V + im * p.XL * GFM_START.I
    network = map((im * E, E / abs(E))) do dE
        dI = dE / (im * (p.XL + GFM_XG))
        dV = im * GFM_XG * dI
        dS = dV * conj(GFM_START.I) + GFM_START.V * conj(dI)
        return [real(dS), imag(dS), real(conj(GFM_START.V) * dV) / abs(GFM_START.V)]
    end
    K = reduce(hcat, network)
    expected = map(frequencies) do ω
        s = im * ω
        angle_loop = GFM_W0 * p.mp / s
        voltage_loop = VFlag ? p.kpv + p.kiv / s : 1.0
        # [δ, E] = forward * references - feedback * [P, Q, V]
        forward = [angle_loop 0.0; 0.0 voltage_loop]
        feedback = [
            angle_loop/(1 + s * p.TPf) 0.0 0.0
            0.0 voltage_loop * p.mq/(1 + s * p.TQf) VFlag * voltage_loop/(1 + s * p.TVf)
        ]
        return K * ((LinearAlgebra.I + feedback * K) \ forward)
    end
    for (k, H) in enumerate(expected)
        @test response[:, :, k] ≈ H atol = 1e-6
    end
end

@testset "REGFM_A1 matches a separate solution of its equations: $name" for (
    name,
    options,
) in (
    "VFlag = 1" => (; VFlag = true),
    "VFlag = 0" => (; VFlag = false),
    "other base, Re, kpv and QVFlag = 0" =>
        (; VFlag = true, QVFlag = false, kpv = 0.01, Re = 0.02, mp = 0.02),
)
    p = gfm_parameters(; options...)
    base_power = haskey(options, :Re) ? 50.0 : 100.0
    for kind in (:pref_up, :pref_over, :vref_up, :qref_up, :angle_jump, :line_trip, :fault)
        sys = infinite_bus_case(; base_power, parallel = kind == :line_trip, options...)
        perturbations, events = gfm_event(kind, sys, p)
        series = gfm_series(run_gfm(sys, perturbations; tspan = (0.0, 2.0)))
        outputs = reference_series(p, events, 2.0)
        difference, signal = largest_difference(series, outputs)
        difference < 1e-6 || @error "$name, $kind: $signal differs by $difference"
        @test difference < 1e-6
    end
end

# Step a reference by `step` at 0.1 s and back at 10 s. Give the series, their values before the
# release and at the end, and the index of the release.
function run_limit(signal, step; start = GFM_START, kwargs...)
    sys = infinite_bus_case(; start, kwargs...)
    unit = gfm_unit(sys)
    _, u = reference_start(gfm_parameters(; kwargs...), start)
    changes = [
        ControlReferenceChange(0.1, unit, signal, u[signal] + step),
        ControlReferenceChange(10.0, unit, signal, u[signal]),
    ]
    res = run_gfm(sys, changes; tspan = (0.0, 20.0))
    series = gfm_series(res)
    k = findfirst(≈(10.0), series.ts)
    # At rest, the filters show the current of the simulation, not that of the post-processing.
    @test gfm_state(res, :p_oc)[k] ≈ series.P[k] atol = 1e-7
    @test gfm_state(res, :q_oc)[k] ≈ series.Q[k] atol = 1e-7
    return res, series, map(x -> x[k], series), k, u[signal] + step
end

function test_back_at_start(res, series, name = GFM)
    for s in (:P, :Q, :V, :E, :I, :ω)
        @test last(getproperty(series, s)) ≈ first(getproperty(series, s)) atol = 1e-7
    end
    for state in (:x_Pmax, :x_Pmin, :x_Qmax, :x_Qmin)
        @test last(gfm_state(res, state, name)) ≈ 0.0 atol = 1e-7
    end
    return
end

@testset "REGFM_A1 holds the active power at $limit and releases it" for (
    limit,
    step,
    state,
) in (
    (0.9, 0.5, :x_Pmax),
    (0.0, -0.8, :x_Pmin),
)
    res, series, held, k, P_ref = run_limit(:P_ref, step)
    @test held.P ≈ limit atol = 1e-7
    @test held.ω ≈ 1.0 atol = 1e-9
    # The limit controller cancels the droop.
    @test gfm_state(res, state)[k] ≈ -0.01 * (P_ref - limit) atol = 1e-7
    test_back_at_start(res, series)
end

@testset "REGFM_A1 holds the reactive power at $limit and releases it, VFlag = $VFlag" for (
        limit,
        step,
        state,
    ) in (
        (0.44, 0.2, :x_Qmax),
        (-0.44, -0.3, :x_Qmin),
    ),
    VFlag in (true, false)

    res, series, held, k, V_ref =
        run_limit(:V_ref, step; VFlag, E_lim = (min = 0.0, max = 1.5))
    @test held.Q ≈ limit atol = 1e-7
    x = gfm_state(res, state)[k]
    @test sign(x) == -sign(limit)
    @test (VFlag ? held.V : held.E) ≈ V_ref - 0.05 * limit + x atol = 1e-7
    test_back_at_start(res, series)
end

@testset "REGFM_A1 holds the internal voltage at $limit and releases it, VFlag = $VFlag" for (
        limit,
        step,
    ) in (
        (1.15, 0.3),
        (0.95, -0.3),
    ),
    VFlag in (true, false)

    E_lim = (min = 0.95, max = 1.15)
    res, series, held, k, _ =
        run_limit(:V_ref, step; VFlag, E_lim, Q_lim = (min = -2.0, max = 2.0))
    @test held.E ≈ limit atol = 1e-9
    @test all(E_lim.min - 1e-9 .<= series.E .<= E_lim.max + 1e-9)
    # Without windup, the voltage leaves the limit at once.
    @test abs(series.E[k + 5] - limit) > 1e-3
    test_back_at_start(res, series)
end

@testset "REGFM_A1 limits the current in a fault, VFlag = $VFlag" for VFlag in (true, false)
    E = GFM_START.V + 0.15im * GFM_START.I
    unlimited = abs(E - 0.2) / (0.15 + GFM_XG)
    @test unlimited ≈ 2.43 atol = 0.01
    for (ImaxF, peak) in ((2.0, 2.0), (0.0, unlimited))
        sys = infinite_bus_case(; VFlag, ImaxF)
        fault, _ = gfm_event(:fault, sys, gfm_parameters(; VFlag, ImaxF))
        # Without `unique_timestamps`, the second point at 0.1 s is the start of the fault.
        res = run_gfm(sys, fault; tspan = (0.0, 10.0))
        I_R = last(get_real_current_series(res, GFM; unique_timestamps = false))
        I_I = last(get_imaginary_current_series(res, GFM; unique_timestamps = false))
        @test maximum(hypot.(I_R, I_I)) ≈ peak atol = 1e-6
        series = gfm_series(res)
        @test series.I[findfirst(≈(0.2), series.ts)] < peak - 0.1
        test_back_at_start(res, series)
    end
end

@testset "The current limit of REGFM_A1 is smooth" begin
    test_smooth_current_limit(gfm_unit(infinite_bus_case()))
    test_jacobians_in_the_band(infinite_bus_case())
    test_start_at_the_smooth_limit(ImaxF -> infinite_bus_case(; ImaxF))
    # With the voltage control, the current stays at the limit.
    cases = ((1.4, 1.5), (1.5, 1.6))
    test_current_leaves_the_limit(add_gfm!, cases; VFlag = false)
end

@testset "REGFM_A1 loses synchronism at a low voltage of the network" begin
    sys = infinite_bus_case()
    source = get_component(Source, sys, "InfBus")
    change = SourceBusVoltageChange(0.1, source, :V_ref, 0.05)
    for (model, solver) in GFM_SOLVERS
        sim = gfm_simulation(sys, change; model, tspan = (0.0, 20.0))
        @test execute!(sim, solver; angle_limit = π) == PSID.SIMULATION_FINALIZED
        loss = get_loss_of_synchronism(read_results(sim))
        @test loss.units == (GFM, "InfBus")
        @test 0.1 < loss.time < 20.0
    end
end

@testset "REGFM_A1 Q-V droop slope is mq, VFlag = $VFlag" for VFlag in (true, false)
    sys = infinite_bus_case(; VFlag)
    source = get_component(Source, sys, "InfBus")
    points = map((0.98, 1.0, 1.01)) do voltage
        change = SourceBusVoltageChange(0.1, source, :V_ref, voltage)
        return final(gfm_series(run_gfm(sys, change; tspan = (0.0, 10.0))))
    end
    controlled = VFlag ? :V : :E
    for (a, b) in ((points[1], points[2]), (points[2], points[3]))
        slope = (b[controlled] - a[controlled]) / (b.Q - a.Q)
        @test slope ≈ -0.05 atol = 1e-6
    end
end

######################################## Battery ###########################################

const GFM_BATTERY = (min = -0.9, max = 0.9)

@testset "A battery with REGFM_A1 starts at P = $P, VFlag = $VFlag" for P in (-0.6, 0.6),
    VFlag in (true, false)

    start = gfm_start(P)
    sys = infinite_bus_case(; start, VFlag, P_lim = GFM_BATTERY)
    for (model, solver) in GFM_SOLVERS
        sim = gfm_simulation(sys; model)
        states = read_initial_conditions(sim)[GFM]
        E = start.V + 0.15im * start.I
        θ = -angle(1.0 + im * GFM_XG / 2 * start.I)
        @test states[:p_oc] ≈ P atol = 1e-8
        @test states[:θ_oc] - θ ≈ angle(E) atol = 1e-8
        @test all(iszero(states[s]) for s in (:x_Pmax, :x_Pmin, :x_Qmax, :x_Qmin))
        @test is_stable(small_signal_analysis(sim))
        series = gfm_series(run_gfm(sys; model, solver, tspan = (0.0, 1.0)))
        @test maximum(abs, series.P .- P) < 1e-8
    end
    # A generator has P_min = 0, so it cannot start while charging.
    P < 0.0 || continue
    @test_throws "starts with active power" gfm_device_start(
        infinite_bus_case(; start, VFlag),
    )
end

@testset "A charging battery with REGFM_A1 matches a separate solution, VFlag = $VFlag" for VFlag in
                                                                                            (
    true,
    false,
)
    start = gfm_start(-0.6)
    options = (; VFlag, P_lim = GFM_BATTERY)
    p = gfm_parameters(; options...)
    for kind in (:pref_up, :pref_under, :vref_up, :angle_jump, :fault)
        sys = infinite_bus_case(; start, options...)
        perturbations, events = gfm_event(kind, sys, p; start)
        series = gfm_series(run_gfm(sys, perturbations; tspan = (0.0, 2.0)))
        difference, signal =
            largest_difference(series, reference_series(p, events, 2.0; start))
        difference < 1e-6 || @error "$kind: $signal differs by $difference"
        @test difference < 1e-6
    end
end

@testset "A battery with REGFM_A1 holds P = $limit from P = $P and releases it" for (
    P,
    limit,
    step,
    state,
) in (
    (-0.6, -0.9, -0.5, :x_Pmin),
    (-0.6, 0.9, 2.0, :x_Pmax),
    (0.6, -0.9, -2.0, :x_Pmin),
    (0.6, 0.9, 0.5, :x_Pmax),
)
    res, series, held, k, P_ref =
        run_limit(:P_ref, step; start = gfm_start(P), P_lim = GFM_BATTERY)
    @test held.P ≈ limit atol = 1e-7
    @test held.ω ≈ 1.0 atol = 1e-9
    @test gfm_state(res, state)[k] ≈ -0.01 * (P_ref - limit) atol = 1e-7
    test_back_at_start(res, series)
end

@testset "REGFM_A1 limits the current in a fault while charging, VFlag = $VFlag" for VFlag in
                                                                                     (
    true,
    false,
)
    start = gfm_start(-0.6)
    options = (; VFlag, P_lim = GFM_BATTERY)
    unlimited = abs(start.V + 0.15im * start.I - 0.2) / (0.15 + GFM_XG)
    @test unlimited > 2.0
    sys = infinite_bus_case(; start, options...)
    fault, _ = gfm_event(:fault, sys, gfm_parameters(; options...); start)
    res = run_gfm(sys, fault; tspan = (0.0, 10.0))
    I_R = last(get_real_current_series(res, GFM; unique_timestamps = false))
    I_I = last(get_imaginary_current_series(res, GFM; unique_timestamps = false))
    @test maximum(hypot.(I_R, I_I)) ≈ 2.0 atol = 1e-6
    series = gfm_series(res)
    @test last(series.P) ≈ -0.6 atol = 1e-7
    test_back_at_start(res, series)
end

################################ Island and other systems ##################################

function island_step(sys, active_power)
    load = only(get_components(StandardLoad, sys))
    step = LoadChange(0.1, load, :P_ref_impedance, active_power)
    res = run_gfm(sys, step; tspan = (0.0, 20.0))
    return gfm_series(res, GFM_1; bus = 101), gfm_series(res, GFM; bus = 102)
end

@testset "REGFM_A1 starts at rest without initialization, QVFlag = $QVFlag" for QVFlag in
                                                                                (
    true,
    false,
)
    sys = infinite_bus_case(; QVFlag)
    test_rest_without_initialization(sys)
end

@testset "REGFM_A1 stays at the power flow" begin
    for res in (run_gfm(infinite_bus_case()), run_gfm(island_case(add_gfm!)))
        solution = PSID.get_solution(res)
        @test maximum(maximum(abs, u .- first(solution.u)) for u in solution.u) < 1e-8
    end
end

@testset "Two REGFM_A1 share a load step by their droops" begin
    one, two = island_step(island_case(add_gfm!), 2.1)
    ΔP_1, ΔP_2 = last(one.P) - first(one.P), last(two.P) - first(two.P)
    Δω = last(one.ω) - 1.0
    @test ΔP_2 > 0.05
    @test last(two.ω) ≈ last(one.ω) atol = 1e-9
    @test Δω / ΔP_1 ≈ -0.01 atol = 1e-8
    @test Δω / ΔP_2 ≈ -0.02 atol = 1e-8
    for (unit, mq) in ((one, 0.05), (two, 0.1))
        slope = (last(unit.V) - first(unit.V)) / (last(unit.Q) - first(unit.Q))
        @test slope ≈ -mq atol = 1e-6
    end
end

@testset "A REGFM_A1 at its power limit leaves the load to the other unit" begin
    one, two = island_step(island_case(add_gfm!), 2.6)
    @test last(two.P) ≈ 0.9 atol = 1e-7
    @test last(one.P) < 0.9
    @test last(two.ω) ≈ last(one.ω) atol = 1e-9
    @test last(one.ω) - 1.0 ≈ -0.01 * (last(one.P) - first(one.P)) atol = 1e-9
end

@testset "REGFM_A1 does not depend on the frame of the network" begin
    series = map((ConstantFrequency(), ReferenceBus())) do frequency_reference
        sys = build_three_bus_case(gfm_for)
        load = only(get_components(StandardLoad, sys))
        step = LoadChange(0.1, load, :P_ref_impedance, 1.7)
        return gfm_series(run_gfm(sys, step; frequency_reference))
    end
    @test maximum(abs, series[1].ω .- 1.0) > 1e-4
    for s in (:P, :Q, :V, :ω)
        @test maximum(abs, series[1][s] .- series[2][s]) < 1e-6
    end
end

@testset "The message for a REGFM_A1 as the reference" begin
    frame(sys) = begin
        logs, inputs = Test.collect_test_logs() do
            PSID.SimulationInputs(MassMatrixModel, sys, ReferenceBus())
        end
        messages = filter(log -> occursin("has no frequency state", log.message), logs)
        return length(messages), PSID.get_global_vars_update_pointers(inputs)[1]
    end
    sys = island_case(add_gfm!)
    messages, state = frame(sys)
    @test (messages, state) == (1, 0)

    # A larger machine at the same bus sets the frame
    first_unit = get_component(ThermalStandard, sys, GFM_1)
    machine = ThermalStandard(;
        name = "machine",
        available = true,
        status = PSY.OperationalStates.ONLINE,
        bus = get_bus(first_unit),
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        rating = 1.0,
        active_power_limits = (min = 0.0, max = 1.0),
        reactive_power_limits = nothing,
        ramp_limits = nothing,
        operation_cost = get_operation_cost(first_unit),
        base_power = 300.0,
        input_basis = u"CU",
    )
    add_component!(sys, machine)
    add_component!(sys, dyn_gen_second_order(machine), machine)
    messages, state = frame(sys)
    @test iszero(messages)
    @test state > 0
end

@testset "REGFM_A1 with a ResidualModel and IDA: $kind" for kind in (:pref_over, :fault)
    sys = infinite_bus_case()
    p = gfm_parameters()
    perturbations, events = gfm_event(kind, sys, p)
    options = (model = ResidualModel, solver = IDA(), tspan = (0.0, 2.0))
    series = gfm_series(run_gfm(sys, perturbations; options...))
    @test first(largest_difference(series, reference_series(p, events, 2.0))) < 1e-6
end

# The step after a fault is so small that KLU takes new pivots, here an entry of the current limit.
# The entry is zero when the current leaves the limit.
@testset "REGFM_A1 leaves its current limit with KLU, source at $V, VFlag = $VFlag" for V in
                                                                                        (
        0.1,
        0.3,
    ),
    VFlag in (true, false)

    sys = infinite_bus_case(; VFlag)
    source = only(get_components(Source, sys))
    fault = [
        SourceBusVoltageChange(0.1, source, :V_ref, V),
        SourceBusVoltageChange(0.25, source, :V_ref, 1.0),
    ]
    dense, sparse = map((IDA(), IDA(; linear_solver = :KLU))) do solver
        options = (; model = ResidualModel, solver, tspan = (0.0, 1.0))
        res = run_gfm(sys, fault; options...)
        I_R = last(get_real_current_series(res, GFM; unique_timestamps = false))
        I_I = last(get_imaginary_current_series(res, GFM; unique_timestamps = false))
        @test maximum(hypot.(I_R, I_I)) ≈ 2.0 atol = 1e-6
        return gfm_series(res)
    end
    for s in (:P, :Q, :V, :E, :I, :ω)
        @test maximum(abs, dense[s] .- sparse[s]) < 1e-6
    end
end

@testset "A fault takes two REGFM_A1 to their current limit" begin
    sys = island_case(add_gfm!)
    fault = BusFault(0.1, 0.25, 103; r = 1e-3)
    units = ((GFM_1, 101), (GFM, 102))
    runs = map(GFM_SOLVERS) do (model, solver)
        res = run_gfm(sys, fault; model, solver, tspan = (0.0, 20.0))
        for (name, bus) in units
            I_R = last(get_real_current_series(res, name; unique_timestamps = false))
            I_I =
                last(get_imaginary_current_series(res, name; unique_timestamps = false))
            ratio = 100.0 / get_base_power(gfm_unit(sys, name))
            @test maximum(hypot.(I_R, I_I)) * ratio ≈ 2.0 atol = 1e-6
            test_back_at_start(res, gfm_series(res, name; bus), name)
        end
        return map(((name, bus),) -> gfm_series(res, name; bus), units)
    end
    for (a, b) in zip(runs...), s in (:P, :Q, :V, :E, :I, :ω)
        @test maximum(abs, a[s] .- b[s]) < 1e-6
    end
end

# A fault that reaches the current limit needs a new solution of the algebraic states at its start.
@testset "REGFM_A1 runs a fault with the default options of $solver" for (model, solver) in
                                                                         GFM_SOLVERS
    one = infinite_bus_case()
    fault, _ = gfm_event(:fault, one, gfm_parameters())
    for (sys, event) in
        ((one, fault), (island_case(add_gfm!), BusFault(0.1, 0.25, 103; r = 1e-3)))
        res = run_gfm(sys, event; model, solver, tolerances = (;))
        @test last(last(get_activepower_series(res, GFM))) ≈
              first(last(get_activepower_series(res, GFM))) atol = 1e-2
    end
end

@testset "REGFM_A1 sets the frequency of its bus, $name" for (name, build) in (
    ("next to a source", infinite_bus_case),
    ("in an island", () -> island_case(add_gfm!)),
)
    sys = build()
    step = ControlReferenceChange(0.1, gfm_unit(sys), :P_ref, 0.7)
    sim = gfm_simulation(sys, step; tspan = (0.0, 1.0))
    @test execute!(sim, Rodas5P(); abstol = 1e-10, reltol = 1e-10) ==
          PSID.SIMULATION_FINALIZED
    res = read_results(sim)
    ts, h = collect(0.2:0.01:0.99), 1e-5
    θ(t) = last(get_voltage_angle_series(res, 102; dt = t))
    ω_angle = 1.0 .+ (θ(ts .+ h) .- θ(ts .- h)) ./ (2h * GFM_W0)
    ω = last(get_frequency_series(res, 102; dt = ts))
    @test maximum(abs, ω_angle .- 1.0) > 1e-4
    @test maximum(abs, ω .- ω_angle) < 0.1 * maximum(abs, ω_angle .- 1.0)
end

@testset "REGFM_A1 output series after a trip and with an InputSignal" begin
    sys = infinite_bus_case()
    series = gfm_series(run_gfm(sys, GeneratorTrip(0.1, gfm_unit(sys)); tspan = (0.0, 0.5)))
    k = findfirst(≈(0.1), series.ts)
    @test all(iszero, series.I[(k + 1):end])
    @test all(series.I[1:k] .> 0.6)
    @test last(series.V) ≈ 1.0 atol = 1e-6

    # A filter without a time constant has an algebraic state.
    sys = infinite_bus_case(; TPf = 0.0)
    series = gfm_series(run_gfm(sys, GeneratorTrip(0.1, gfm_unit(sys)); tspan = (0.0, 0.5)))
    @test last(series.V) ≈ 1.0 atol = 1e-6

    for signal in (:V_ref, :P_ref, :Q_ref, :ω_ref)
        sys = infinite_bus_case(; VFlag = false)
        value = if signal == :ω_ref
            1.0
        else
            reference_start(gfm_parameters(; VFlag = false))[2][signal]
        end
        step = ControlReferenceChange(0.1, gfm_unit(sys), signal, value + 1e-3)
        input = InputSignal(ControlInput(GFM, signal), t -> t < 0.1 ? 0.0 : 1e-3, [0.1])
        a, b = map(x -> gfm_series(run_gfm(sys, x; tspan = (0.0, 0.5))), (step, input))
        for s in (:P, :Q, :V, :E, :I, :ω)
            @test maximum(abs, a[s] .- b[s]) < 1e-8
        end
    end
end

@testset "REGFM_A1 output series after a state event" begin
    # Without the voltage control, a step of V_ref acts on the current at once.
    sys = infinite_bus_case(; VFlag = false)
    unit = gfm_unit(sys)
    step = ControlReferenceChange(0.1, unit, :P_ref, GFM_START.P + 0.1)
    start = first(gfm_state(run_gfm(sys, step; tspan = (0.0, 0.5)), :θ_oc))
    for (model, solver) in GFM_SOLVERS,
        action in (
            t -> GeneratorTrip(t, unit),
            t -> ControlReferenceChange(t, unit, :V_ref, PSY.get_V_ref(unit) + 0.02),
        )

        event = StateEvent(ControlOutput(GFM, :θ_oc), action; above = start + 0.02)
        run(event) = run_gfm(sys, [step, event]; model, solver, tspan = (0.0, 0.5))
        res = run(event)
        time = last(only(get_state_event_times(res)))
        @test 0.1 < time < 0.5
        a, b = gfm_series(res), gfm_series(run(action(time)))
        @test a.ts == b.ts
        for s in (:P, :Q, :V, :E, :I, :ω)
            @test maximum(abs, a[s] .- b[s]) < 1e-6
        end
    end
end

@testset "REGFM_A1 rejects a start outside its limits" begin
    for (text, option) in (
        ("active power", (; P_lim = (min = 0.0, max = 0.5))),
        ("reactive power", (; Q_lim = (min = -0.1, max = 0.1))),
        ("internal voltage", (; E_lim = (min = 0.0, max = 1.0))),
        ("current", (; ImaxF = 0.6)),
    )
        sys = infinite_bus_case(; option...)
        @test_throws "starts with $text" gfm_device_start(sys)
    end
    @test_throws "above zero" PSID.SimulationInputs(
        MassMatrixModel,
        infinite_bus_case(; XL = 0.0),
        ConstantFrequency(),
    )
end

############################ Its droop with a detailed inverter ############################

# The droop of REGFM_A1, or `outer`, with VoltageModeControl and an LCLFilter
function detailed_case(outer; kwargs...)
    function add_inverter!(sys, generator)
        inverter = DynamicInverter(;
            name = get_name(generator),
            frequency_ref = 60.0,
            base_power = get_base_power(generator),
            converter = converter_high_power(),
            outer...,
            inner_control = inner_control(),
            dc_source = dc_source_lv(),
            reference_frame_rotation = no_pll(),
            filter = filt(),
        )
        return add_component!(sys, inverter, generator)
    end
    return infinite_bus_case(add_inverter!; kwargs...)
end

# The limits are far away without other values for them.
function detailed_droop(; kwargs...)
    droop = outer_control_droop()
    active, reactive = droop.active_power_control, droop.reactive_power_control
    far = (min = -10.0, max = 10.0)
    controls = gfm_controls(
        gfm_parameters(;
            TPf = 1 / (2π * PSY.get_active_power_filter_frequency(active)),
            TQf = 1 / (2π * PSY.get_reactive_power_filter_frequency(reactive)),
            mp = PSY.get_Rp(active),
            mq = PSY.get_kq(reactive),
            P_lim = far,
            Q_lim = far,
            QVFlag = false,
            kwargs...,
        ),
    )
    return NamedTuple{(:active_power_control, :reactive_power_control)}(controls)
end

function detailed_series(res)
    return (
        P = last(get_activepower_series(res, GFM)),
        Q = last(get_reactivepower_series(res, GFM)),
        V = last(get_voltage_magnitude_series(res, 102)),
        ω = last(get_frequency_series(res, GFM)),
    )
end

@testset "The droop of REGFM_A1 inside its limits is ActivePowerDroop, $(nameof(typeof(solver)))" for (
    model,
    solver,
) in GFM_SOLVERS
    outers = (outer_control_droop(), detailed_droop())
    sims = map(outer -> gfm_simulation(detailed_case(outer); model), outers)
    eigenvalues = map(sim -> small_signal_analysis(sim).eigenvalues, sims)
    # The four limit controllers add modes at -1000.
    @test length(eigenvalues[2]) == length(eigenvalues[1]) + 4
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

@testset "The droop of REGFM_A1 limits the $name of a detailed inverter" for (
    name,
    limits,
    signal,
    step,
) in (
    ("active power", (; P_lim = (min = 0.0, max = 0.7)), :P_ref, 1.0),
    ("reactive power", (; Q_lim = (min = -0.3, max = 0.3)), :V_ref, 0.2),
)
    for QVFlag in (true, false)
        sys = detailed_case(detailed_droop(; QVFlag, limits...))
        sim = gfm_simulation(sys)
        @test gfm_start_residual(sim) < 1e-8
        @test small_signal_analysis(sim).stable
        value = PSID.get_setpoints(sim)[GFM][string(signal)]
        change = ControlReferenceChange(0.1, gfm_unit(sys), signal, value + step)
        res = run_gfm(sys, change; tspan = (0.0, 20.0))
        # The control measures the power at the capacitor of the filter.
        state = signal == :P_ref ? :p_oc : :q_oc
        @test last(gfm_state(res, state)) ≈ last(only(limits)) atol = 1e-6
        @test last(detailed_series(res).ω) ≈ 1.0 atol = 1e-8
    end
end

@testset "The parts of REGFM_A1 reject other parts" begin
    parts = gfm_controls(gfm_parameters())
    build(; kwargs...) = PSID.is_valid(
        DynamicInverter(;
            name = GFM,
            frequency_ref = 60.0,
            parts...,
            converter = GridFormingConverter(; ImaxF = 2.0),
            dc_source = dc_source_lv(),
            reference_frame_rotation = no_pll(),
            filter = RLFilter(; rf = 0.0, lf = 0.15),
            kwargs...,
        ),
    )
    @test isnothing(build())
    droop = outer_control_droop()
    for (text, options) in (
        ("does not work with", (; active_power_control = first(droop))),
        ("does not work with", (; reactive_power_control = last(droop))),
        ("does not give the references", droop),
        ("does not give the references", (; inner_control = current_mode_inner())),
        ("does not give the references", (; inner_control = inner_ctrl_typeB())),
        ("does not take the commands", (; inner_control = inner_control())),
        ("does not take the commands", (; converter = converter_high_power())),
        ("needs an RLFilter", (; filter = filt())),
        ("reactance `lf` above zero", (; filter = RLFilter(; rf = 0.1, lf = 0.0))),
    )
        @test_throws text build(; options...)
    end
end
